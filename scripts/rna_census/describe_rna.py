#!/usr/bin/env python3
"""After RNA discovery and recount: stranded native exon context, molecule diversity and two distinct rankings.
Never orient a transcript by lexicographic order or merge models by gene pair. Store raw evidence privately.
"""
import argparse
from bisect import bisect_left
from collections import Counter, defaultdict
import csv
import fcntl
import gzip
import hashlib
from itertools import zip_longest
import json
import os
from pathlib import Path
from urllib.parse import unquote
from heldout_inputs import GFF,H,O,R,fasta,j,put,sha,stat,unit,zmw
from census_refine import rc
from collect_rna import jsonl
from freeze_rna import word_label
from recount_rna import cohort,positions

NA='NA';FLIP={'+':'-','-':'+'}

def ends(t):
    c,s,p,d,ss,q,_=t
    return (c,p-int(s=='+'),s),(d,q-int(ss=='-'),ss)

def kind(t):
    c,s,p,d,ss,q,_=t
    if c!=d:return 'trans'
    if s!=ss:return 'strand_switch_cis'
    delta=(q-p)*(1 if s=='+' else -1)
    if delta<0:return 'reverse_order_cis'
    if delta>500000:return 'distant_forward_cis'
    return 'forward_cis'

def annotate_points(path,points):
    xs={c:sorted(v) for c,v in points.items()};out={'gene':defaultdict(set),'exon':defaultdict(set)};already=set()
    with (gzip.open if path.suffix=='.gz' else open)(path,'rt') as f:
        for row in f:
            if row.startswith('#') or ('\texon\t' not in row and '\tgene\t' not in row):continue
            c,_,typ,a,b,_,st,_,attr=row.rstrip('\n').split('\t');c=unquote(c)
            if c not in xs or typ not in out or st not in ('+','-'):continue
            lo,hi=int(a)-1,int(b);coords=xs[c];i=bisect_left(coords,lo);jj=bisect_left(coords,hi);assert lo<hi
            if i==jj:continue
            g=next((unquote(v[5:]) for v in attr.split(';') if v.startswith('gene=')),None)
            if not g:continue
            k=(c,lo,hi,typ,st,g)
            if k in already:continue
            already.add(k)
            for n in coords[i:jj]:out[typ][c,n].add((g,st))
    return out

def labels(alts,db):
    allpairs=set();spairs=set();stable=None;all_one=True;geos=set();ex=set();sp=set()
    for t in alts:
        l,r=ends(t);geos.add(kind(t));lp=db['exon'].get(l[:2],());rp=db['exon'].get(r[:2],());ls=db['gene'].get(l[:2],());rs=db['gene'].get(r[:2],());ex.update(g for g,_ in (*lp,*rp));sp.update(g for g,_ in (*ls,*rs))
        def oriented(left,right):
            return {(g,h) for g,a in left for h,b in right if a==l[2] and b==r[2]}|{(h,g) for g,a in left for h,b in right if a==FLIP[l[2]] and b==FLIP[r[2]]}
        pairs=oriented(lp,rp);spairs|=oriented(ls,rs);allpairs|=pairs
        if len(pairs)!=1:all_one=False
        elif stable is None:stable=next(iter(pairs))
        elif stable not in pairs:all_one=False
    ps=lambda pairs:';'.join(g+'->'+h for g,h in sorted(pairs)) or '.'
    return {'geometry':','.join(sorted(geos)),'unique_exonic_sense_pair_all_cuts':('|'.join(stable) if all_one and stable else '.'),'possible_exonic_sense_pairs':ps(allpairs),'possible_gene_span_pairs':ps(spairs),'retained_base_exon_labels':','.join(sorted(ex)) or '.','retained_base_span_labels':','.join(sorted(sp)) or '.'}

def tsv(path,rows):
    with (gzip.open if path.suffix=='.gz' else open)(path,'wt') as f:
        if not rows:return
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)

def diversity(cat,tag,assays):
    # Distinct complete FLNC sequence and end-distance proxies, not a count of cells or independent extractions.
    need=defaultdict(lambda:defaultdict(set));source=cat/'provisional.jsonl.gz';screen=cat/'screened-observations.jsonl.gz';family={r['id']:r for r in jsonl(assays/'sequence-families.jsonl.gz')}
    for a,b in zip_longest(jsonl(source),jsonl(screen)):
        assert a is not None and b is not None;mid,z,w,ext,route,cl=a;m,idn,k,rt,bad=b;assert (mid,z,word_label(w),route)==(m,idn,k,rt);state='model_specific' if not bad else 'shared_sequence' if k in family else 'has_ordinary_reference_word';need[z][mid].add((w,state));
    by=defaultdict(lambda:defaultdict(set));n=Counter();nreads=bases=0
    for lab,path,c,b,h in cohort(tag):
        assert sha(path)==h;stamp=stat(path);nr=nb=0
        for name,seq in fasta(path):
            nr+=1;nb+=len(seq);z=zmw(name);hits=need.pop(z,None)
            if hits is None:continue
            digest=hashlib.sha256(min(seq,rc(seq)).encode()).digest()
            for m,pairs in hits.items():
                groups=defaultdict(set)
                for w,state in pairs:
                    places=list(positions(w,seq));assert places;proxies={tuple(sorted((pos,len(seq)-pos-len(w)))) for pos,_ in places};groups[state].update(proxies);groups['provisional'].update(proxies)
                for group,xy in groups.items():
                    n[m,group]+=1;by[m][group+'_seq'].add(digest)
                    if len(xy)==1:by[m][group+'_ends'].update(xy)
                    else:n[m,group+'_ambiguous_end_proxy']+=1
        assert (nr,nb)==(c,b) and stat(path)==stamp;nreads+=nr;bases+=nb
    assert not need;return by,n,nreads,bases

def describe(tag,d):
    x=j(O/(tag+'-RNA-recount.json'));fr=j(O/(tag+'-RNA-freeze.json'));cat=H/(tag+'-RNA-catalogue-v1');pd=H/(tag+'-postfreeze-assays-v2');root=H/(tag+'-long-recount-v2');q=j(root/'complete.json');assert sha(cat/'seal.json')==fr['result_seal'] and sha(pd/'seal.json')==x['assay_sha256'] and sha(root/'complete.json')==x['complete_sha256'] and sha(root/'model-counts.json')==q['model_counts_sha256'] and sha(root/'family-counts.json')==q['family_counts_sha256'];s=j(cat/'seal.json');assert all(sha(cat/k)==s['files'][k] for k in ('models.jsonl.gz','provisional.jsonl.gz','screened-observations.jsonl.gz')) and sha(pd/'sequence-families.jsonl.gz')==j(pd/'seal.json')['files']['sequence-families.jsonl.gz'];assert sha(GFF)==j(O/'heldout-inputs.json')['input_sha256'][str(GFF.relative_to(R))]
    fams=list(jsonl(pd/'sequence-families.jsonl.gz'));fm=j(root/'family-counts.json');mc=j(root/'model-counts.json');ms={v['id']:v for v in jsonl(cat/'models.jsonl.gz')};assert len(ms)==fr['all_local_models'] and len(mc)==x['models_with_specific_observed_bridge'];points=defaultdict(set)
    for m in ms.values():
        for t in m['equivalent_cuts']:
            for c,pos,_ in ends(t):points[c].add(pos)
    db=annotate_points(GFF,points);by,n,den,bases=diversity(cat,tag,pd);assert (den,bases)==(x['molecules_scanned'],x['bases']);shared=defaultdict(set);seqgroups=[]
    for v in fams:
        k=v['id'];z=fm[k];prop=v['proposing_models'];ct=v['observed_context_models'];multi=len(ct)>1;assert z['N_exact']>=z['N_also_discovery']==v['discovery_ZMW'] and set(prop)<=set(ct)
        if multi:
            for m in prop:shared[m].add(k)
        seqgroups.append({'family_id':k,'model_specific_or_shared':'shared' if multi else 'specific','proposing_models':','.join(prop),'n_context_models_including_proposers':len(ct),'discovery_ZMW':v['discovery_ZMW'],'N_exact_family_ZMW':z['N_exact'],'N_additional_exact_ZMW':z['N_exact']-z['N_also_discovery'],'exact_family_per_million':round(1e6*z['N_exact']/den,5)})
    rows=[];tiers=Counter();geometry=defaultdict(Counter);ctrl=set(j(pd/'seal.json')['checks']['control_base_model_ids']);control=[]
    for mid,m in ms.items():
        al=m['equivalent_cuts'];lab=labels(al,db);q=mc.get(mid,{});words=m['diagnostic_signatures'];assessed=bool(words.get('bridge'));tile=bool(words.get('stored_tile'));ext=bool(words.get('extended'));fullseq=len(by[mid]['model_specific_seq']);provs=len(by[mid]['provisional_seq']);assert n[mid,'provisional']==m['N_provisional'] and n[mid,'model_specific']==m['N_screened_union'] and bool(q)==assessed;st=m['disposition'];flags=set(m['flags']);kshared=sorted(shared[mid]);
        if m['N_screened_union']>=2 and fullseq==1:flags.add('identical_full_length_sequence_across_screened_ZMWs')
        if m['N_provisional']>=2 and provs==1:flags.add('identical_full_length_sequence_across_provisional_ZMWs')
        if lab['unique_exonic_sense_pair_all_cuts']=='.':flags.add('exonic_sense_pair_not_unique')
        if kshared:flags.add('additional_shared_sequence_context' if assessed else 'shared_sequence_not_assignable_to_this_model')
        if len(al)>=8:flags.add('eight_or_more_equivalent_cut_representations')
        item={'id':mid,'RNA_evidence':st,**lab,'nomination_classes':','.join(m['class']),'equivalent_cut_pairs':len(al),'unassigned_nt':len(al[0][-1]),'N_any_local_model_ZMW':m['N_any_local_model'],'N_provisional_ZMW':m['N_provisional'],'N_screened_ZMW':m['N_screened_union'],'N_graph_physical':m['N_graph'],'N_alignment_physical':m['N_rescue'],'N_both_physical':m['N_both_physical_routes'],'N_split_ZMW':m['N_physical_split'],'N_colinear_ZMW':m['N_colinear'],'N_max_same_bridge_discovery_ZMW':m['N_max_same_bridge'],'distinct_provisional_full_length_sequences':provs,'distinct_screened_full_length_sequences':fullseq,'distinct_screened_end_distance_proxies':len(by[mid]['model_specific_ends']),'N_screened_ambiguous_end_proxy':n[mid,'model_specific_ambiguous_end_proxy'],'diagnostic_bridge_words':len(words.get('bridge',[])),'diagnostic_balanced_stored_tiles':len(words.get('stored_tile',[])),'N_exact_ZMW':q.get('N_exact_bridge',0) if assessed else NA,'N_extended_ZMW':q.get('N_extended',0) if ext else NA,'N_walk_ZMW':q.get('N_walk',0) if tile else NA,'N_walk_and_discovery':q.get('N_walk_also_discovery',0) if tile else NA,'N_exact_beyond_screened_discovery':q.get('N_exact_bridge',0)-q.get('N_exact_bridge_also_discovery',0) if assessed else NA,'exact_per_million':round(1e6*q.get('N_exact_bridge',0)/den,5) if assessed else NA,'stored_walk_per_million':round(1e6*q.get('N_walk',0)/den,5) if tile else NA,'shared_sequence_families':','.join(kshared) or '.','max_shared_family_exact_ZMW_not_model_abundance':max((fm[k]['N_exact'] for k in kshared),default=NA),'flags':','.join(sorted(flags)) or '.','within_stratum_walk_rank':NA,'within_stratum_observation_rank':NA};assert item['N_graph_physical']+item['N_alignment_physical']-item['N_both_physical']==item['N_split_ZMW'] and fullseq<=m['N_screened_union']<=m['N_provisional'];rows.append(item);tiers[st]+=1;geometry[st][lab['geometry']]+=1
        if mid in ctrl:control.append(item)
    strata=defaultdict(list)
    for r in rows:strata[r['RNA_evidence'],r['geometry']].append(r)
    for (st,geom),group in strata.items():
        for i,r in enumerate(sorted((r for r in group if r['N_walk_ZMW']!=NA),key=lambda r:(-r['N_walk_ZMW'],-r['N_exact_ZMW'],-r['N_screened_ZMW'],r['id'])),1):r['within_stratum_walk_rank']=i
        for i,r in enumerate(sorted((r for r in group if r['N_screened_ZMW']),key=lambda r:(-r['N_screened_ZMW'],-r['distinct_screened_full_length_sequences'],-r['N_max_same_bridge_discovery_ZMW'],r['id'])),1):r['within_stratum_observation_rank']=i
    assert dict(tiers)==fr['model_disposition'] and len(rows)==len(ms) and len(seqgroups)==len(fm) and len(control)==len(ctrl);rows.sort(key=lambda r:(r['RNA_evidence'],r['geometry'],-r['N_screened_ZMW'],r['id']));seqgroups.sort(key=lambda r:(-r['N_exact_family_ZMW'],r['family_id']));tsv(d/'model-context.tsv.gz',rows);tsv(d/'sequence-family-context.tsv.gz',seqgroups);recurrent=[r for r in rows if r['RNA_evidence']=='recurrent_physical_split'];col=[r for r in rows if r['RNA_evidence']=='recurrent_colinear_chain'];tsv(d/'recurrent-physical.tsv',recurrent);tsv(d/'recurrent-colinear.tsv',col);summary={'model_rows':len(rows),'family_rows':len(seqgroups),'FLNC_molecules':den,'bases':bases,'RNA_disposition':dict(tiers),'geometries_by_disposition':dict(geometry),'recurrent_physical_with_at_least_two_distinct_full_length_sequences':sum(r['distinct_screened_full_length_sequences']>=2 for r in recurrent),'recurrent_physical_with_one_unambiguous_exonic_sense_gene_pair_across_all_cuts':sum(r['unique_exonic_sense_pair_all_cuts']!='.' for r in recurrent),'recurrent_physical_with_an_assessable_balanced_stored_63mer':sum(r['N_walk_ZMW']!=NA for r in recurrent),'scope':'Native exon and gene-span annotations after freeze; labels tied/unknown where appropriate. Counts are per distinct April movie/hole and include discovery molecules. Full-length sequence/end diversity is not independent extraction or proof against cDNA artefacts. Separate rank for actually stored nodes and local split evidence. No RNA fraction interpreted as tumour cell fraction.'};return summary

def main(tag):
    assert __debug__ and os.environ['TMPDIR']==str(H);os.umask(0o077);owner=(H/(tag+'-RNA-describe.lock')).open('a');fcntl.flock(owner,fcntl.LOCK_EX|fcntl.LOCK_NB);cfg={'code':sha(__file__),'recount':sha(O/(tag+'-RNA-recount.json')),'frozen_RNA':sha(O/(tag+'-RNA-freeze.json'))};
    if tag=='full':cfg['engineering_gate']=sha(O/'b01-RNA-description.json')
    tagname=tag+'-RNA-description-v1';u=unit(tagname,cfg,lambda d:describe(tag,d));put(O/(tag+'-RNA-description.json'),{'binding':cfg,'private_unit_sha256':sha(H/tagname/'seal.json'),'tables':u['files'],**u['checks']},0o644);print('RNA MODEL AND SEQUENCE-FAMILY TABLES RECONCILED',tag,u['checks']['model_rows'],flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('mode',choices=['b01','full']);main(p.parse_args().mode)
