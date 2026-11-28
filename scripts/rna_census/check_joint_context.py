#!/usr/bin/env python3
"""Post-freeze, read-only joint evidence audit. Verify each positive witness, not just matching labels.
Check the previously resolved three-piece control separately; never change a frozen tier or add it
as a positive from a different rule. No patients' read data leave the host and no WGS reads are scanned.
"""
from collections import Counter, defaultdict
import csv
import gzip
import os
from pathlib import Path
from urllib.parse import unquote
from heldout_inputs import H,O,R,REF,FAI,GFF,sha,j,unit,put,verify
from census_refine import Genome,rc
from compare_dna import CTRL,SUPPORTED,DLED,PUBLIC_TX,jl
from collect_rna import jsonl


def table(p):
    with (gzip.open if p.suffix=='.gz' else open)(p,'rt') as f:yield from csv.DictReader(f,delimiter='\t')


def table_tx(requested,control_paths):
    keep=set(); index=PUBLIC_TX/'paths.tsv'
    assert sha(index)==j(PUBLIC_TX/'complete.json')['file_sha256'][index.name]
    for row in table(index):
        key=(row['reference_path'],row['strand'],row['source_transcript'])
        if row['path'].startswith('RefSeqCHM13#') and (key[0] in control_paths or key in requested):keep.add(key)
    assert requested<=keep
    ex=defaultdict(set);requested_contigs={k[0] for k in requested}
    with gzip.open(GFF,'rt') as f:
        for line in f:
            if line.startswith('#') or '\texon\t' not in line:continue
            c,_,typ,a,b,_,s,_,attr=line.rstrip('\n').split('\t');c=unquote(c)
            if c not in control_paths and c not in requested_contigs:continue
            parents=next((v[7:] for v in attr.split(';') if v.startswith('Parent=')),'')
            for p in parents.split(','):
                key=(c,s,unquote(p))
                if key in keep:ex[key].add((int(a)-1,int(b)))
    assert keep==ex.keys();return {k:sorted(v) for k,v in ex.items()}


def oriented(t,rev):
    c,s,p,d,r,q,i=t
    if rev:c,d,s,r,p,q,i=d,c,{'-':'+','+':'-'}[r],{'-':'+','+':'-'}[s],q,p,rc(i)
    return (c,p,'L' if s=='+' else 'R',s),(d,q,'R' if r=='+' else 'L',r),i


def spell(ref,l,r,ins):
    def segment(a):
        c,p,side=a;return ref.get(c,p-31,p) if side=='L' else ref.get(c,p,p+31)
    x=segment(l);y=segment(r);w=(x if l[2]=='L' else rc(x))+ins+(y if r[2]=='R' else rc(y));return min(w,rc(w))


def checks(rna,dna,exons):
    c,p,side,_=rna;d,x,ds=dna;assert c==d and side==ds
    rb=p-int(side=='L');db=x-int(side=='L');retained=rb<=db if side=='L' else rb>=db
    span=exons[0][0]<=min(rb,db) and max(rb,db)<exons[-1][1];exonic=any(a<=rb<b for a,b in exons)
    boundary=any((b if side=='L' else a)==p for a,b in exons)
    return retained,span,exonic,boundary


def context(d):
    joint=j(O/'post-RNA-DNA-context.json');tr=H/'post-RNA-DNA-reference-transfer-v1';link=H/'post-RNA-DNA-comparison-v1';series=H/'full-short-RNA-series-v1';cat=H/'full-RNA-catalogue-v1';panel=H/'full-postfreeze-assays-v2';c=j(O/'post-RNA-DNA-configuration.json');assert sha(O/'post-RNA-DNA-configuration.json')==joint['binding'] and sha(tr/'seal.json')==joint['transfer_seal_sha256'] and sha(link/'seal.json')==joint['RNA_DNA_link_seal_sha256'];verify(tr,joint['binding']);verify(link,joint['transfer_seal_sha256']);sr=j(O/'full-short-RNA-series.json');assert sha(series/'seal.json')==sr['seal'];matrix=series/'model-by-library.tsv.gz';assert sha(matrix)==sr['matrix_hashes'][matrix.name]
    au=j(O/'full-RNA-freeze.json');assert sha(cat/'seal.json')==au['result_seal'] and sha(panel/'seal.json')==j(O/'full-RNA-recount.json')['assay_sha256'];old_inputs=j(O/'heldout-inputs.json')['input_sha256'];assert all(sha(p)==old_inputs[str(p.relative_to(R))] for p in (REF,FAI,GFF));assert sha(DLED)==c['DNA_source_sha256'];full={m['id']:m for m in jl(DLED)};assert len(full)==1423;tiers={r['DNA']:r['original_tier'] for r in table(link/'DNA-match-status.tsv')};assert full.keys()==tiers.keys() and sum(t in SUPPORTED for t in tiers.values())==741
    ref=Genome(REF,FAI);transfer={};dist=Counter();op={}
    for r in table(tr/'placed.tsv'):
        dist[r['status']]+=1
        if r['status']!='uniquely_transferred':continue
        c0,p,c1,q,w=r['from_path'],int(r['from_cut']),r['to_path'],int(r['to_cut']),int(r['width_per_arm']);assert w in (40,96) and r['orientation'] in ('+','-');x=ref.get(c0,p-w,p+w);y=ref.get(c1,q-w,q+w);flip=r['orientation']=='-';assert len(x)==len(y)==2*w and x!=rc(x) and y==(rc(x) if flip else x);assert (c0,p) not in transfer;transfer[c0,p]=(c1,q,flip)
    assert dict(dist)==joint['transfer_checks']['transfer_status'];variants={}
    for eid,m in full.items():
        ok=0
        for i,pair in enumerate(m['coupled']):
            a,b=[(m[k][0],v,m[k][2]) for k,v in zip(('end1','end2'),pair,strict=True)];new=[]
            for ch,pos,side in (a,b):
                hit=transfer.get((ch,pos))
                if hit is None:break
                cc,p,rev=hit;new.append((cc,p,({'L':'R','R':'L'}[side] if rev else side)))
            if len(new)==2:variants[eid,i]=(*new,m['insert'],a,b);ok+=1
        op[eid]=(ok,len(m['coupled']))
    for row in table(link/'DNA-match-status.tsv'):assert op[row['DNA']]==(int(row['projectable_coupled_cuts']),int(row['all_coupled_cuts']))
    links=list(jsonl(link/'links.jsonl.gz'));cm,=j(panel/'seal.json')['checks']['control_base_model_ids'];keep={r['RNA'] for r in links}|{cm};alts={};observed=defaultdict(set)
    for name in ('models.jsonl.gz','provisional.jsonl.gz'):assert sha(cat/name)==j(cat/'seal.json')['files'][name]
    for m in jsonl(cat/'models.jsonl.gz'):
        if m['id'] in keep:alts[m['id']]=m['equivalent_cuts']
    for mid,_,w,*_other in jsonl(cat/'provisional.jsonl.gz'):
        if mid in keep:observed[mid].add(w)
    assert alts.keys()==keep;meta={};allcount=0
    for r in table(matrix):
        allcount+=1
        if r['id'] in keep:meta[r['id']]=r
    assert allcount==joint['all_frozen_RNA_models'] and meta.keys()==keep
    requested=set();ctrlch={a[0] for t in alts[cm] for a in oriented(t,False)[:2]}
    for row in links:
        for name,vector in row['witnesses'].items():
            if name not in ('transcript_span','both_RNA_exon_boundaries'):continue
            i,_,rev,_,t1,t2=vector;a,b,_=oriented(alts[row['RNA']][i],rev)
            requested.update([(a[0],a[3],t1),(b[0],b[3],t2)])
    ex=table_tx(requested,ctrlch);sets=defaultdict(lambda:defaultdict(set));pairs=set();perrna=defaultdict(Counter);perdna=defaultdict(Counter)
    with gzip.open(d/'links-with-long-and-short-evidence.tsv.gz','wt',compresslevel=1) as out:
        w=csv.writer(out,delimiter='\t',lineterminator='\n');w.writerow(['RNA','DNA','original_tier','RNA_disposition','geometry','exonic_orientation_labels','any_model_specific_short_libraries','diverse_model_specific_short_libraries','fragment_evidence_in_April','same_cuts_and_insert','matched_DNA_word','transcript_span','both_exon_boundaries','same_cuts_other_insert'])
        for row in links:
            mid,eid=row['RNA'],row['DNA'];e=meta[mid];st=row['RNA_disposition'];tier=tiers[eid];assert (mid,eid) not in pairs and e['RNA_evidence']==st and tier==row['original_DNA_tier'];pairs.add((mid,eid));roles=set(row['witnesses']);assert roles and roles<={'same_coupled_cuts_and_insert','same_observed_RNA_genomic_bridge','same_cuts_different_insert','transcript_span','both_RNA_exon_boundaries'}
            for name,vector in row['witnesses'].items():
                i,k,rev,arm,*tx=vector;assert arm in (0,1) and rev in (0,1);a,b,rin=oriented(alts[mid][i],rev);l,r,ins,src1,src2=variants[eid,k];v1,v2,di=(l,r,ins) if not arm else (r,l,rc(ins));
                if name in ('transcript_span','both_RNA_exon_boundaries'):
                    assert len(tx)==2
                    for re,de,parent in zip((a,b),(v1,v2),tx,strict=True):
                        ok,span,exonic,boundary=checks(re,de,ex[re[0],re[3],parent]);assert ok and span and exonic and (name!='both_RNA_exon_boundaries' or boundary)
                else:
                    assert not tx and a[:3]==v1 and b[:3]==v2 and (rin==di)==(name!='same_cuts_different_insert')
                    if name=='same_observed_RNA_genomic_bridge':assert spell(ref,src1,src2,ins)==spell(ref,l,r,ins) and spell(ref,l,r,ins) in observed[mid]
            direct='same_coupled_cuts_and_insert' in roles;literal='same_observed_RNA_genomic_bridge' in roles;span='transcript_span' in roles;boundary='both_RNA_exon_boundaries' in roles;assert (not literal or direct) and (not boundary or span);w.writerow([mid,eid,tier,st,e['geometry'],e['unique_exonic_sense_pair_all_cuts'],e['n_libs_exact'],e['n_libs_diverse'],e['BG_F4_Q20_fragments'],int(direct),int(literal),int(span),int(boundary),int('same_cuts_different_insert' in roles)]);supported=tier in SUPPORTED
            if not direct and not span:perrna[mid]['n_cuts_only_insert_diff']+=1;continue
            t='supported' if supported else 'other';perrna[mid]['n_'+t+'_DNA_compatible']+=1;perdna[eid][st]+=1
            if supported:perrna[mid].update(n_supported_exact_cuts_and_insert=int(direct),n_supported_same_genomic_bridge=int(literal),n_supported_transcript_span=int(span))
            groups=[t+'_any_RNA_disposition',t+'_'+st]
            if st=='recurrent_physical_split':
                n,nd,f4=map(int,(e['n_libs_exact'],e['n_libs_diverse'],e['BG_F4_Q20_fragments']))
                for k,ok in (('any_specific_short',n>=1),('multiple_specific_short',n>=2),('diverse_short_in_multiple_libraries',nd>=2),('matched_April_specific_short',f4>0),('no_specific_short',n==0)):
                    if ok:groups.append(t+'_recurrent_physical_'+k)
            for group in groups:
                for flag,yes in (('any',True),('direct',direct),('same_observed_word',literal),('transcript_span',span),('both_exon_edges',boundary),('span_without_direct',span and not direct)):
                    if yes:sets[group][flag].add((mid,eid))
    statuscols=['n_supported_DNA_compatible','n_other_DNA_compatible','n_cuts_only_insert_diff','n_supported_exact_cuts_and_insert','n_supported_same_genomic_bridge','n_supported_transcript_span'];nn=0
    for row in table(link/'RNA-match-status.tsv.gz'):
        nn+=1;assert all(int(row[k])==perrna.get(row['model'],{}).get(k,0) for k in statuscols)
    assert nn==allcount
    for row in table(link/'DNA-match-status.tsv'):
        assert all(int(row[k])==perdna[row['DNA']][k] for k in au['model_disposition'])
    def summarize(s):return {'links':len(s),'RNA_models':len({m for m,_ in s}),'DNA_models':len({n for _,n in s})}
    stats={g:{k:summarize(s) for k,s in role.items()} for g,role in sets.items()};assert stats['supported_recurrent_physical_split']['any']['RNA_models']==joint['RNA_match_counts_by_RNA_disposition']['recurrent_physical_split']['with_any_supported_DNA'];ctrl=diagnose_control(ref,alts[cm],full[CTRL],variants,ex);assert (cm,CTRL) not in pairs and joint['control_links_to_frozen_DNA']==[] and ctrl['both_arms_same_transcript_exonic_and_retained']==0 and ctrl['direct_same_insert']==0
    ref.close();return {'source_neighborhoods_reextracted_both_axes':len(transfer),'local_RNA_model_rows':allcount,'all_positive_and_insert_different_links_checked':len(pairs),'distinct_DNA_nominees':len(full),'groups_with_nonexclusive_witness_classes':stats,'known_control_diagnostic':ctrl,'scope':'Geometric witness checks and same-sample sequence comparisons, not molecular phasing, independent DNA events or evidence in other lesions. Short-read model counts refer only to specific bridges; a shared family is reported separately.'}


def diagnose_control(ref,alts,model,variants,ex):
    historical=R/'results/longitudinal-v1/D-dna-v1/derivative-audit.json';res=j(historical)['sequence_resolution'];p,q=res['representative_cut0'];f,t,e=[res[k] for k in ('RNA_prefix_from_F','RNA_bp_from_intronic_T_before_donor','RNA_bp_after_splice')];acc=res['acceptor_interbase0'];c='GRCh38#0#chr4';assert p>q and q+t==res['donor_interbase0'] and acc-(q+t)==res['intron_excised_bp'];known=R/'results/syng-flnc-v1/junction/junction.json';seq=j(known)['modal_nt'];assert ref.get(c,p-f,p)+ref.get(c,q,q+t)+ref.get(c,acc,acc+e)==seq and len(seq)==f+t+e==112
    assert any(set([(c,p,'L'),(c,q,'R')])==set(v[3:]) and not v[2] for (eid,i),v in variants.items() if eid==CTRL)
    cnt=Counter(direct_same_insert=0,both_arms_same_transcript_exonic_and_retained=0,same_contigs_and_retained_sides=0);passes=defaultdict(Counter);byaxis=defaultdict(list)
    for (ch,st,_),chain in ex.items():byaxis[ch,st].append(chain)
    for alt in alts:
        for rev in (0,1):
            a,b,rins=oriented(alt,rev)
            for jx,_ in enumerate(model['coupled']):
                l,r,ins,sa,sb=variants[CTRL,jx]
                for d1,d2,di,s1,s2 in [(l,r,ins,sa,sb),(r,l,rc(ins),sb,sa)]:
                    if any((re[0],re[2])!=(de[0],de[2]) for re,de in ((a,d1),(b,d2))):continue
                    cnt['same_contigs_and_retained_sides']+=1;cnt['direct_same_insert']+=int(a[:3]==d1 and b[:3]==d2 and rins==di);armed=[]
                    for re,de,src in ((a,d1,s1),(b,d2,s2)):
                        ident='FGFR3_arm' if src[2]=='L' else 'TACC3_arm';rb=re[1]-int(re[2]=='L');db=de[1]-int(de[2]=='L');ok=rb<=db if de[2]=='L' else rb>=db
                        fits=[x for chain in byaxis[re[0],re[3]] if (x:=checks(re,de,chain))[1]];sp=bool(fits);inside=any(x[2] for x in fits);z=passes[ident];z['same_sides']+=1;z['retained_side_ok']+=ok;z['common_native_transcript_span']+=sp;z['RNA_base_in_exon_of_spanning_transcript']+=inside;z['all']+=ok and inside;armed.append((ok,sp,inside))
                    cnt['both_arms_same_transcript_exonic_and_retained']+=all(o and s and i for o,s,i in armed)
    return {**cnt,'per_arm_combinations_not_molecules':dict(passes),'tested_equivalent_RNA_cuts':len(alts),'all_DNA_coupled_positions':len(model['coupled']),'prior_targeted_derivative_audit_sha256':sha(historical),'prior_RNA_control_sha256':sha(known),'prior_GRCh38_three_piece_spelling_rechecked':True,'targeted_portions_bp':[f,t,e],'excised_bp':acc-q-t,'interpretation':'Reconstruction of the previously resolved control only, after freeze. Not added to the strict two-arm match counts.'}


def main():
    assert __debug__ and os.environ['TMPDIR']==str(H);os.umask(0o077);cfg={'method':sha(__file__),'joint':sha(O/'post-RNA-DNA-context.json'),'series':sha(O/'full-short-RNA-series.json')};tag='RNA-DNA-joint-witness-audit-v1';u=unit(tag,cfg,context);put(O/'RNA-DNA-joint-witness-audit.json',{'configuration':cfg,'private_seal':sha(H/tag/'seal.json'),**u['checks']},0o644);print('RNA AND DNA WITNESSES AND EARLIER THREE-PIECE CONTROL CHECKED',flush=True)


if __name__=='__main__': main()
