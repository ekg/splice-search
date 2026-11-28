#!/usr/bin/env python3
"""Post-RNA-freeze context only. Register each original DNA cut to CHM13 with a LOCAL ORDINARY
(non-rearranged) reference neighborhood via impg junction-query. Compare coupled cuts and actual inserts;
compare spliced parental-transcript traversal separately. A coordinate transfer is not a variant or genotype.
No raw WGS, sample genotyping, caller-based RNA selection, or subtraction of ambiguous RNA sequence groups.
"""
import argparse
from bisect import bisect_left,bisect_right
from collections import Counter, defaultdict
import csv
import fcntl
from functools import lru_cache
import gzip
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
from urllib.parse import unquote
from heldout_inputs import H,O,R,S,REF,FAI,GFF,put,sha,j,unit,verify
from census_refine import Genome,canonical,compact,rc
from annotated_competitors import D as PUBLIC_TX

DNA=R/'results/dna-syng-genome-v1';PANEL=R/'results/junction-query-v1';DLED=H.parent/'dna-syng-v1/whole-genome-v1/assembly-panel-query-v1/models.jsonl';IDX=R/'indexes/syng/hprc-r2-four-k31-v1/graph/pan';AGC=R/'indexes/syng/HPRC_r2_assemblies_0.6.1.agc';IMPG=Path.home()/'.cargo/bin/impg';SET1='GRCh38#0';SET2='CHM13#0';CTRL='Dfce94d15576e40af1d33dc';SUPPORTED={'paired_DNA_supported','split_supported_pair_geometry_not_testable'};FLIP={'+':'-','-':'+'};OPP={'L':'R','R':'L'}

def jl(p):
    with (gzip.open if p.suffix=='.gz' else open)(p,'rt') as f:
        for l in f:yield json.loads(l)

def table(p):
    with p.open() as f:yield from csv.DictReader(f,delimiter='\t')

def dna_inputs():
    launch=j(PANEL/'launch.json');assert sha(DNA/'audited-genome.json')==launch['audited_genome_sha256']=='66889db04685d3bfb94080b560b2ef9caf7956d4cf93faf59e92216101a6ec38';assert sha(DLED)==launch['models_sha256'];m=list(jl(DLED));context=PANEL/'panel-context.tsv';assert sha(context)==j(PANEL/'acceptance.json')['context_table_sha256']=='2152c7c34dc32a2fe4af7787908a40d971d24a653677f7673994a014be0acf7f';tiers={x['id']:x['original_DNA_stratum'] for x in table(context)};assert len(m)==len(tiers)==1423 and [x['id'] for x in m]==list(tiers) and sum(v in SUPPORTED for v in tiers.values())==741;return m,tiers

def cutbook(models):
    cuts=set()
    for m in models:
        a,b=m['end1'],m['end2'];assert a[2] in OPP and b[2] in OPP and type(m['insert']) is str and set(m['insert'])<=set('ACGT') and [a[1],b[1]] in m['coupled']
        for x,y in m['coupled']:cuts.update([(a[0],x),(b[0],y)])
    return {f'P{i:07d}':k for i,k in enumerate(sorted(cuts))}

def transform(end,hit):
    c,pos,rev=hit;return c,pos,OPP[end[2]] if rev else end[2]

def unique_widths(summary,source,target):
    words=summary['literal'];ok=[]
    for width in (96,40):
        if words[f'joined{width}']['by_set'].get(target,0)>0 and all(words[f'flank{a}_{width}']['by_set'].get(g,0)==1 for a in (1,2) for g in (source,target)):ok.append(width)
    assert bool(ok)==(target in summary['unique_anchor_sets']);return ok

def check_witness(w,source_path,p,width,ref,target):
    assert w['unique_flanks_in_reporting_and_target_set'] and w['verified_arm_bases']==width and p>=width;dest=w['path'];(pos,q),=w['coupled_target_cuts0'];assert pos==q and dest.rsplit('#',1)[0]==target;sg=w['strand'];assert sg in ('+','-','+/-');src=ref.get(source_path,p-width,p+width);dst=ref.get(dest,pos-width,pos+width);assert (dst==src if sg!='-' else dst==rc(src));assert sorted(w['arm1']+w['arm2'])==[pos-width,pos,pos,pos+width] and (src==rc(src))==(sg=='+/-');return dest,pos,sg

def placements(d,models):
    cuts=cutbook(models);ledger=d/'native-reference-cuts.jsonl'
    with ledger.open('w') as f:
        for id,(c,p) in cuts.items():print(compact({'id':id,'end1':[c,p,'L'],'end2':[c,p,'R'],'insert':'','coupled':[[p,p]]}),file=f)
    dest=d/'native';env=dict(os.environ,RAYON_NUM_THREADS='2',IMPG_AGC_DECOMPRESSOR_SLOTS='2');
    with (d/'native.log').open('wb') as log:subprocess.run([IMPG,'junction-query','--index',IDX,'--assemblies',AGC,'--models',ledger,'--out',dest,'--sets',SET2+','+SET1,'--examples','2','-t','2','-v','0'],check=True,env=env,stdout=log,stderr=log)
    cfg=j(dest/'config.json');r=j(dest/'complete.json');pins=j(PANEL/'four-set-run.json');assert set(cfg['sets'])=={SET1,SET2} and cfg['sha256']['agc']==pins['source_archive_sha256'] and cfg['sha256']['executable']==sha(IMPG) and cfg['sha256']['models']==sha(ledger) and cfg['models']==r['models']==len(cuts);assert r['config_sha256']==sha(dest/'config.json') and r['summary_sha256']==sha(dest/'summary.jsonl') and r['hits_sha256']==sha(dest/'hits.jsonl') and r['paths_assessed']==220 and r['bases_assessed']==6217214611
    old=j(H.parent/'dna-syng-v1/whole-genome-v1/assembly-panel-query-v1/four/config.json');assert all(cfg['sha256'][k]==old['sha256'][k] for k in ('agc','meta','names','pstep','spos','1gbwt','1khash'))
    for i,group in enumerate(cfg['sets']):
        p=dest/'units'/f'set-{i:04}.json';assert sha(p)==p.with_suffix('.sha256').read_text()==r['set_sha256_in_config_order'][i];u=j(p);assert u['group']==group and u['bind']==r['config_sha256'] and (u['paths'],u['bases'])==((25,3117292070) if group==SET2 else (195,3099922541))
    hit={};got=defaultdict(list);stats=Counter();ref=Genome(REF,FAI);called=set()
    for w in jl(dest/'hits.jsonl'):
        if w['set']==SET2 and w['unique_flanks_in_reporting_and_target_set']:got[w['id']].append(w)
    with (d/'placed.tsv').open('w') as f:
        print('from_path\tfrom_cut\tstatus\tto_path\tto_cut\torientation\twidth_per_arm',file=f)
        for i,(k,z) in enumerate(zip(cuts,jl(dest/'summary.jsonl'),strict=True)):
            assert k==z['id'];c,p=cuts[k];words=z['literal'];
            eligible=unique_widths(z,SET1,SET2);row=['.','.','.','.']
            if eligible:
                # Only target sorts first, but check the witness exists instead of assuming a display cap proves absence.
                w,=got[k];called.add(k);width=eligible[0];destpath,pos,sg=check_witness(w,c,p,width,ref,SET2);pal=sg=='+/-';state='palindromic_orientation_unresolved' if pal else 'uniquely_transferred';row=[destpath,pos,sg,width]
                if not pal:hit[c,p]=(destpath,pos,sg=='-')
            elif words['joined40']['status']=='not_assessed':state='unassessable_reference_edge_or_unknown'
            elif words['joined40']['by_set'].get(SET2,0):state='nonunique_reference_neighborhood'
            else:state='no_intact_exact_reference_neighborhood'
            stats[state]+=1;print(c,p,state,*row,sep='\t',file=f)
    ref.close();assert called==got.keys() and sum(stats.values())==len(cuts);return {'impg_config_sha256':r['config_sha256'],'impg_completion_sha256':sha(dest/'complete.json'),'distinct_source_interbase_positions':len(cuts),'transfer_status':dict(stats),'scope':'Two ordinary reference intervals around ONE DNA end at a time, not a tumour join queried on CHM13. No unknown/ambiguous/strand-undetermined coordinate is guessed.'}

def placed_variants(models,transfers):
    variants={};opportunity={}
    for m in models:
        eid=m['id'];a,b=m['end1'],m['end2'];eligible=[];ins=m['insert']
        for i,(p,q) in enumerate(m['coupled']):
            x,y=transfers.get((a[0],p)),transfers.get((b[0],q));
            if x is None or y is None:continue
            key=eid,i;variants[key]=(transform(a,x),transform(b,y),ins);eligible.append(i)
        opportunity[eid]=len(eligible),len(m['coupled'])
    return variants,opportunity

def raw_ends(t):
    c,s,p,d,r,q,ins=t;return (c,p,'L' if s=='+' else 'R'),(d,q,'R' if r=='+' else 'L'),ins

def reverse(t):return (t[3],FLIP[t[4]],t[5],t[0],FLIP[t[1]],t[2],rc(t[6]))
def base(end):return end[1]-int(end[2]=='L')

def transcripts(gff,valid):
    # Parent on one exact native contig+strand, not the envelope of every isoform of a gene.
    tx=defaultdict(set)
    with gzip.open(gff,'rt') as f:
        for row in f:
            if row.startswith('#') or '\texon\t' not in row:continue
            c,_,typ,a,b,_,strand,_,s=row.rstrip('\n').split('\t');assert typ=='exon';pa=next((v[7:] for v in s.split(';') if v.startswith('Parent=')),'');c=unquote(c)
            for t in pa.split(','):
                key=(c,strand,unquote(t));
                if key in valid:tx[key].add((int(a)-1,int(b)))
    assert tx.keys()==valid;return ((c,sg,n,sorted(v)) for (c,sg,n),v in tx.items())

class MatchIndex:
    """Index spanned DNA retained bases onto individual transcripts, then RNA retained bases onto their exons."""
    def __init__(self,variants,tx):
        self.direct=defaultdict(dict);self.bins=defaultdict(list);self.tx=[];bypos=defaultdict(lambda:defaultdict(set));self.variants=variants
        for key,(a,b,ins) in variants.items():
            for i,(l,r,insert) in enumerate(((a,b,ins),(b,a,rc(ins)))):
                self.direct[l,r][key,i]=insert;bypos[l[0]][base(l)].add((*key,i))
        pos={c:sorted(v) for c,v in bypos.items()}
        for c,s,n,exons in tx:
            assert exons and all(0<=a<b for a,b in exons) and all(l[1]<=r[0] for l,r in zip(exons,exons[1:]));xs=pos.get(c,());lo=bisect_left(xs,exons[0][0]);hi=bisect_left(xs,exons[-1][1]);
            if lo>=hi:continue
            ends={k for x in xs[lo:hi] for k in bypos[c][x]};i=len(self.tx);qq=tuple(a for a,b in exons);self.tx.append((n,qq,exons,ends));bins={v for a,b in exons for v in range(a>>13,((b-1)>>13)+1)}
            for v in bins:self.bins[c,s,v].append(i)
    @lru_cache(maxsize=65536)
    def eligible(self,end,sg):
        c,p,side=end;point=base(end);eligible={}
        for i in self.bins.get((c,sg,point>>13),()):
            name,starts,ex,ends=self.tx[i];k=bisect_right(starts,point)-1
            if k<0 or not ex[k][0]<=point<ex[k][1]:continue
            boundary=p==ex[k][1 if side=='L' else 0]
            for tok in ends:
                eid,j,arm=tok;ch,x,ret=self.variants[eid,j][arm];assert ch==c
                if ret!=side or (point<x)!=(side=='L'):continue
                # Pick a deterministic named witness; prefer an annotated boundary. Never combine
                # a DNA cut from isoform 1 and an RNA exon from isoform 2 on this arm.
                prev=eligible.get(tok);w=(boundary,name)
                if prev is None or w>prev:eligible[tok]=w
        return eligible
    def find(self,alts):
        hits=defaultdict(dict)
        for ri,t in enumerate(alts):
            for rev,x in enumerate((t,reverse(t))):
                a,b,ins=raw_ends(x)
                for ((eid,j),arm),dna_ins in self.direct.get((a,b),{}).items():
                    role='same_coupled_cuts_and_insert' if ins==dna_ins else 'same_cuts_different_insert';hits[eid].setdefault(role,(ri,j,rev,arm))
                lhs=self.eligible(a,x[1]);rhs=self.eligible(b,x[4]);
                for (eid,j,arm),(boundary,tx) in lhs.items():
                    other=rhs.get((eid,j,1-arm));
                    if other is None:continue
                    wit=(ri,j,rev,arm,tx,other[1]);hits[eid].setdefault('transcript_span',wit)
                    if boundary and other[0]:hits[eid].setdefault('both_RNA_exon_boundaries',wit)
        return hits

def bridge(ref,a,b,ins,width=31):
    def arm(e):
        c,p,s=e;lo,hi=(p-width,p) if s=='L' else (p,p+width);return ref.get(c,lo,hi) if 0<=lo<hi<=ref.ix[c][0] else None
    l,r=arm(a),arm(b)
    if not l or not r or (set(l+r+ins)-set('ACGT')):return None
    v=(l if a[2]=='L' else rc(l))+ins+(r if b[2]=='R' else rc(r));return min(v,rc(v))

def run_comparison(d,mdls,tiers,aligned):
    trans={(r['from_path'],int(r['from_cut'])):(r['to_path'],int(r['to_cut']),r['orientation']=='-') for r in table(aligned/'placed.tsv') if r['status']=='uniquely_transferred'};vs,opp=placed_variants(mdls,trans);valid={(r['reference_path'],r['strand'],r['source_transcript']) for r in table(PUBLIC_TX/'paths.tsv') if r['path'].startswith('RefSeqCHM13#')};pc=j(PUBLIC_TX/'complete.json');assert len(valid)==pc['transcript_entries_by_disposition']['RefSeqCHM13']['emitted'];idx=MatchIndex(vs,transcripts(GFF,valid));ref=Genome(REF,FAI);proj=defaultdict(dict)
    for k,(a,b,ins) in vs.items():
        w=bridge(ref,a,b,ins)
        if w:proj[k[0]][k[1]]=w
    cat=H/'full-RNA-catalogue-v1';freeze=j(O/'full-RNA-freeze.json');assert sha(cat/'seal.json')==freeze['result_seal'];seal=j(cat/'seal.json');assert all(sha(cat/n)==seal['files'][n] for n in ('models.jsonl.gz','provisional.jsonl.gz'));ev=defaultdict(set)
    for mid,z,w,ext,route,cl in jl(cat/'provisional.jsonl.gz'):ev[mid].add(w)
    pd=H/'full-postfreeze-assays-v2';s=j(O/'full-RNA-recount.json');assert sha(pd/'seal.json')==s['assay_sha256'];sp=j(pd/'seal.json');assert sha(pd/'sequence-families.jsonl.gz')==sp['files']['sequence-families.jsonl.gz'];shared=set()
    for f in jl(pd/'sequence-families.jsonl.gz'):
        if len(f['observed_context_models'])>1:shared.update(f['proposing_models'])
    count=Counter();dna=defaultdict(lambda:defaultdict(set));rnaby=defaultdict(Counter);rids=set();control=sp['checks']['control_base_model_ids'];cs={}
    with gzip.open(d/'links.jsonl.gz','wt',compresslevel=1) as f,gzip.open(d/'RNA-match-status.tsv.gz','wt',compresslevel=1) as tab:
        print('model\tRNA_disposition\thas_shared_bridge_family\tn_supported_DNA_compatible\tn_other_DNA_compatible\tn_cuts_only_insert_diff\tn_supported_exact_cuts_and_insert\tn_supported_same_genomic_bridge\tn_supported_transcript_span',file=tab)
        for m in jl(cat/'models.jsonl.gz'):
            mid=m['id'];assert mid not in rids;rids.add(mid);st=m['disposition'];have=idx.find(m['equivalent_cuts']);cx=Counter();hits=set();
            for eid,r in have.items():
                tier=tiers[eid];matched_word=False
                if 'same_coupled_cuts_and_insert' in r:
                    # Require one identical actual crossing word AND the same direct pair/insert, not merely some other shift.
                    for i,t in enumerate(m['equivalent_cuts']):
                        a,b,ins=raw_ends(t)
                        for ((other,vi),side),s0 in idx.direct.get((a,b),{}).items():
                            if (other==eid and s0==ins and proj[eid].get(vi) in ev.get(mid,())):r['same_observed_RNA_genomic_bridge']=(i,vi,0,side);matched_word=True;break
                        if matched_word:break
                relevant=bool(set(r)&{'same_coupled_cuts_and_insert','transcript_span'});record={'RNA':mid,'DNA':eid,'original_DNA_tier':tier,'RNA_disposition':st,'RNA_also_proposed_shared_sequence':mid in shared,'witnesses':r};print(compact(record),file=f);count['rows_including_cuts_only_insert_diff']+=1
                if not relevant:cx['cuts_only_diff']+=1;continue
                hits.add(eid);type_='supported' if tier in SUPPORTED else 'other';cx[type_]+=1;cx[type_+'_direct']+=int('same_coupled_cuts_and_insert' in r);cx[type_+'_word']+=int(matched_word);cx[type_+'_transcript']+=int('transcript_span' in r);by=dna[eid];by[st].add(mid)
                if mid in control and eid==CTRL:cs[mid]={'direct_cuts_and_insert':'same_coupled_cuts_and_insert' in r,'same_bridge':matched_word,'compatible_parental_transcript_spans':'transcript_span'in r,'both_at_annotated_exon_edges':'both_RNA_exon_boundaries'in r,'provisional':m['N_provisional'],'disposition':st,'shared_word':mid in shared}
            print(mid,st,int(mid in shared),cx['supported'],cx['other'],cx['cuts_only_diff'],cx['supported_direct'],cx['supported_word'],cx['supported_transcript'],sep='\t',file=tab);rnaby[st].update({'models':1,'with_any_supported_DNA':int(cx['supported']>0),'with_any_other_DNA':int(cx['other']>0),'with_multiple_DNA':int(len(hits)>1),'no_eligible_match_in_frozen_set':int(not hits)})
    ref.close();assert len(rids)==freeze['all_local_models'] and set(control)<=rids;dna_summary=defaultdict(Counter)
    with (d/'DNA-match-status.tsv').open('w') as f:
        classes=sorted(rnaby);print('DNA','original_tier','projectable_coupled_cuts','all_coupled_cuts',*classes,sep='\t',file=f)
        for eid,tier in tiers.items():
            found,total=opp[eid];g=dna[eid];print(eid,tier,found,total,*[len(g.get(st,())) for st in classes],sep='\t',file=f);v=dna_summary[tier];v['DNA_models']+=1;v['at_least_one_pair_uniquely_transferred']+=int(found>0);v['all_coupled_pairs_uniquely_transferred']+=int(found==total);v['compatible_with_any_local_RNA_model_including_unqualified']+=int(bool(g));v['compatible_with_model_specific_recurrent_physical_RNA']+=int(bool(g.get('recurrent_physical_split')));v['compatible_with_model_specific_singleton_physical_RNA']+=int(bool(g.get('one_physical_split')))
    return {'all_frozen_RNA_models':len(rids),'all_original_DNA_nominees':len(tiers),'RNA_match_counts_by_RNA_disposition':{k:dict(v) for k,v in rnaby.items()},'DNA_match_counts_by_original_stratum':{k:dict(v) for k,v in dna_summary.items()},'control_expected_RNA_models':len(control),'control_links_to_frozen_DNA':list(cs.values()),'control_DNA_coupled_coordinate_transfer':opp[CTRL],'scope':'Geometric/sequence context on the same April material only. Non-unique reference transfers, divergent sequences and missing isoforms limit assessment; no match to 1,423 nominations is not absence in DNA. Exon/parental transcript span, direct cut+insert equality, directly shared sequence and raw short RNA counts are distinct. No DNA retiering/normal inference.'}

def main():
    assert __debug__ and os.environ['TMPDIR']==str(H);os.umask(0o077);owner=(H/'RNA-DNA-comparison.lock').open('a');fcntl.flock(owner,fcntl.LOCK_EX|fcntl.LOCK_NB);closed=j(O/'full-RNA-surveys-closed.json');assert all(sha(O/(k+'.json'))==v for k,v in closed['receipts'].items());assert j(O/'short-unfiltered-summary.json')['input_pairs']==809746951;assert not os.environ.get('IMPG_PANEL_LEGACY_V1_OK');assert sha(IMPG)=='f05f1e4aa1f4345bb1b51d1703c2258876d97e5f245be9af134b9fe1dc1fdf61';inputs=j(O/'heldout-inputs.json')['input_sha256'];assert all(sha(p)==inputs[str(p.relative_to(R))] for p in (REF,FAI,GFF));assert sha(PUBLIC_TX/'paths.tsv')==j(PUBLIC_TX/'complete.json')['file_sha256']['paths.tsv'];models,tiers=dna_inputs();gate=j(O/'RNA-DNA-context-fixture.json');assert gate['method_sha256']==sha(__file__) and gate['passed'];cfg={'synthetic_fixture':sha(O/'RNA-DNA-context-fixture.json'),'code_sha256':sha(__file__),'surveys_closed': sha(O/'full-RNA-surveys-closed.json'),'DNA_source_sha256':sha(DLED),'frozen_tiers_sha256':sha(PANEL/'panel-context.tsv'),'DNA_original_release_sha256':sha(DNA/'release.json'),'native_reference_transfer_binary_sha256':sha(IMPG),'method':'Independent two-sided ordinary reference bridges (96+96 or 40+40); each flank unique in GRCh38 and CHM13, intact oriented sequence exactly confirmed on named RNA reference paths. Never use an RNA or DNA junction as the other assay’s recruitment seed.'};put(O/'post-RNA-DNA-configuration.json',cfg,0o644);c=sha(O/'post-RNA-DNA-configuration.json');k='post-RNA-DNA-reference-transfer-v1';x=unit(k,c,lambda d:placements(d,models));bind=sha(H/k/'seal.json');res=unit('post-RNA-DNA-comparison-v1',bind,lambda d:run_comparison(d,models,tiers,H/k));put(O/'post-RNA-DNA-context.json',{'binding':c,'transfer_seal_sha256':bind,'RNA_DNA_link_seal_sha256':sha(H/'post-RNA-DNA-comparison-v1/seal.json'),'transfer_checks':x['checks'],**res['checks']},0o644);print('POST-FREEZE RNA/DNA COMPARISON COMPLETE',len(tiers),flush=True)

if __name__=='__main__':main()
