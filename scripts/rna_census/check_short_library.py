#!/usr/bin/env python3
"""Post-survey read-only check of a sealed library. Never pool libraries or use RNA to retier DNA.
Recompute fragment unions and paired-sequence diversity; compare archived strict control *IDs* privately.
"""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import os
from pathlib import Path
from heldout_inputs import H,O,R,sha,j,put,digest_tree
from short_recount import D,LIBS,OLD,mask,nucsha,historical_words
from census_refine import rc
from collect_rna import jsonl


def rows(path):
    with (gzip.open if path.suffix == '.gz' else open)(path,'rt') as f:
        yield from csv.DictReader(f,delimiter='\t')


def strict_controls(path,words):
    """Strict historical J alone, with alternate / parental word veto, on a single Q20 mate."""
    ans={}
    with path.open() as f:
        for line in f:
            name,a,qa,b,qb=line.rstrip('\n').split('\t');mates=[mask(a,qa),mask(b,qb)]
            hits={k for k,w in words if any(w in m or rc(w) in m for m in mates)}
            if 'J' not in hits or hits & {'ALT583','ALT648','WT5','WT3'}:continue
            ident=nucsha(name.removesuffix('/1'));assert ident not in ans;ans[ident]=nucsha(a.upper()+'|'+b.upper())
    return ans


def check(lib):
    assert __debug__ and os.environ['TMPDIR']==str(H);os.umask(0o077)
    qdir=H/'short-bridge-words-v1';pd=H/'full-postfreeze-assays-v2';ld=H/'full-RNA-description-v1';x=D/lib;libfile=x/'complete.json';z=j(libfile)
    cfg=O/'short-unfiltered-configuration.json';s=j(cfg);old=OLD/'C-rna-v1'/(lib+'.json');prior=j(old);long=j(O/'full-RNA-recount.json');desc=j(O/'full-RNA-description.json');model_file=ld/'model-context.tsv.gz'
    assert s['long_recount_sha256']==sha(O/'full-RNA-recount.json')==desc['binding']['recount'] and s['prior_library_receipts'][lib]==sha(old) and z['configuration']==sha(qdir/'seal.json') and j(qdir/'seal.json')['binding']==sha(cfg)
    assert lib==z['library']==prior['library'] and long['assay_sha256']==sha(pd/'seal.json') and desc['private_unit_sha256']==sha(ld/'seal.json') and sha(model_file)==desc['tables'][model_file.name]
    assert sha(qdir/'families.json')==j(qdir/'seal.json')['files']['families.json'] and sha(x/'models.tsv')==z['model_table_sha256'] and sha(x/'families.tsv')==z['family_table_sha256'];fm=j(qdir/'families.json');fm_by_id={v['family']:v for v in fm.values()};assert len(fm)==len(fm_by_id)==long['sequence_families_including_shared']
    control_words=historical_words();ck=set(j(pd/'seal.json')['checks']['control_family_ids']);seen=set();any_bridge=set();any_specific=set();short_control={};clean={};old_clean={};fc=Counter();fseq=defaultdict(set);mc=Counter();mseq=defaultdict(set);n=q=files_md5=0
    for lane,expected in z['sealed_lanes'].items():
        d=x/('lane-'+lane);seal=d/'seal.json';assert sha(seal)==expected;b=j(seal);assert b['binding']['library']==lib and str(b['binding']['lane'])==lane and b['binding']['configuration']==z['configuration'] and b['files']==digest_tree(d)
        previous=H.parent/'rna-v1'/lib/('lane-'+lane);orx=previous/'receipt.json';assert sha(orx)==b['binding']['old_lane_receipt'];oh=j(orx);ev=previous/'evidence.tsv';assert sha(ev)==oh['hashes']['evidence.tsv'];prev=strict_controls(ev,control_words);assert not prev.keys() & old_clean.keys();old_clean.update(prev)
        tally=b['checks'];assert tally['archived_control_counts_reproduced'];n+=tally['original_pairs'];q+=tally['usable_pairs'];files_md5+=sum(v['publisher_md5_verified'] for v in tally['compressed_inputs']);k=0
        for ident,proxy,labels,cl in jsonl(d/'validated.jsonl.gz'):
            k+=1;assert ident not in seen and len(set(labels))==len(labels);seen.add(ident);mids=set()
            if cl:clean[ident]=proxy
            if labels:any_bridge.add(ident)
            for label in labels:
                fam=fm[label];fid=fam['family'];fc[fid]+=1;fseq[fid].add(proxy)
                if fam['model']:assert not fam['shared'];mids.add(fam['model'])
                if fid in ck:short_control[ident]=proxy
            if mids:any_specific.add(ident)
            mc.update(mids)
            for m in mids:mseq[m].add(proxy)
        assert k==tally['positives_including_control']
    assert clean==old_clean and len(clean)==prior['J_clean']==z['archived_strict_control'] and len(set(clean.values()))==prior['distinct_clean_paired_sequences'];assert n==z['original_pairs']==prior['sequenced_pairs'] and q==z['usable_pairs']==prior['qc_fragments'] and files_md5==z['publisher_MD5_inputs']
    # Reproduce the published rows including all zeros; multi-word/mate/copy positives vote only once per physical fragment.
    fstatus=Counter();shared=Counter();fids=set()
    for row in rows(x/'families.tsv'):
        fid=row['sequence_family'];status=row['status'];assert fid not in fids and fid in fm_by_id;fids.add(fid);hits,div=fc[fid],len(fseq.get(fid,()));assert (hits,div)==(int(row['Q20_fragments']),int(row['distinct_paired_sequences']))
        assert int(row['shared_model_context'])==int(fm_by_id[fid]['shared']) and (hits>0)==(status in ('one_pair_sequence','two_distinct_pair_sequences')) and (div>=2)==(status=='two_distinct_pair_sequences');fstatus[status]+=1
        if fm_by_id[fid]['shared']:shared[status]+=1
    assert fids==set(fm_by_id) and dict(fstatus)==z['families_by_status']
    mstatus=Counter();mids=set();positive={};sub=defaultdict(Counter)
    for row in rows(x/'models.tsv'):
        mid=row['model'];status=row['status'];assert mid not in mids;mids.add(mid);hits,div=mc[mid],len(mseq.get(mid,()));assert (hits,div)==(int(row['Q20_union_fragments']),int(row['distinct_paired_sequences'])) and (hits>0)==(status in ('one_pair_sequence','two_distinct_pair_sequences')) and (div>=2)==(status=='two_distinct_pair_sequences');mstatus[status]+=1
        if hits:positive[mid]=div
    assert dict(mstatus)==z['model_specific_by_status'] and mids=={v['model'] for v in fm.values() if v['model']}
    for row in rows(model_file):
        mid=row['id'];assessable=row['N_exact_ZMW']!='NA';assert assessable==(mid in mids)
        if not assessable:continue
        div=positive.get(mid,0);cls=row['RNA_evidence'];groups=[cls]
        if cls=='recurrent_physical_split':
            ok=int(row['distinct_screened_full_length_sequences'])>=2;label=row['unique_exonic_sense_pair_all_cuts'];different=label!='.' and len(set(label.split('|')))==2
            if ok:groups.append('recurrent_physical_distinct_long_sequences')
            if different:groups.append('recurrent_physical_distinct_oriented_gene_labels')
            if ok and different:groups.append('recurrent_physical_distinct_long_sequences_and_distinct_oriented_gene_labels')
        for k in groups:sub[k].update(assessed=1,with_exact_fragment=int(div>0),with_two_or_more_distinct_pair_sequences=int(div>=2))
    primary=desc['RNA_disposition'];assert all(sub[k]['assessed']==v for k,v in primary.items() if k in ('one_physical_split','recurrent_physical_split','one_colinear_chain','recurrent_colinear_chain'));assert sum(sub[k]['with_exact_fragment'] for k in primary)==len(positive)
    o={'library':lib,'checker':sha(__file__),'survey_configuration':sha(cfg),'library_complete_sha256':sha(libfile),'long_description_sha256':sha(O/'full-RNA-description.json'),'lanes':len(z['sealed_lanes']),'original_pairs':n,'usable_pairs':q,'publisher_MD5_checked_inputs':files_md5,'distinct_fragments_with_any_countable_family':len(any_bridge),'distinct_fragments_with_any_model_specific_bridge':len(any_specific),'family_status':dict(fstatus),'family_status_shared_subset':dict(shared),'model_status':dict(mstatus),'models_by_long_class_including_overlapping_subsets':dict(sub),'known_control':{'archived_strict_IDs_and_pair_proxies_identical':True,'strict_Q20_fragments':len(clean),'strict_distinct_pair_sequences':len(set(clean.values())),'blind_short_family_exact_Q20_fragments':len(short_control),'short_family_distinct_pair_sequences':len(set(short_control.values())),'short_family_and_archived_strict':len(short_control.keys()&clean.keys()),'state':prior['release_state']},'limits':'Frozen April signatures only. Model rows exclude shared-only families. Paired-sequence diversity is a duplication proxy, not independent libraries, UMIs, genotype or proof of a biological fusion. Subsets overlap; do not sum across tiers or measurement types.'}
    if lib=='BG_F4':assert len(clean)==20 and prior['release_state']=='detected' and len(z['sealed_lanes'])==2
    put(O/('short-library-check-'+lib+'.json'),o,0o644);print('SEALED SHORT RNA LIBRARY CHECK',lib,n,len(positive),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('library',choices=LIBS);check(p.parse_args().library)
