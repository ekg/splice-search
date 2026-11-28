#!/usr/bin/env python3
"""Join the sealed per-library RNA evidence by frozen sequence or model ID, never by a gene label.
No raw reads or model strings exported. All library-specific zero/NA statuses survive in the private matrices.
"""
from collections import Counter, defaultdict
import csv
import gzip
import os
from pathlib import Path
from heldout_inputs import H,O,j,sha,put,unit


def table(p):
    with (gzip.open if p.suffix=='.gz' else open)(p,'rt') as f:
        yield from csv.DictReader(f,delimiter='\t')


def membership(tallies, key, hits, diverse):
    v=tallies[key];both=set(hits);many=set(diverse);assert many<=both
    v['assessed']+=1;v['any_exact']+=bool(both);v['exact_in_multiple_libraries']+=len(both)>=2;v['any_diverse']+=bool(many);v['diverse_in_multiple_libraries']+=len(many)>=2
    v['exact_April_only']+=both=={0};v['exact_outside_April_only']+=bool(both) and 0 not in both;v['exact_April_and_outside']+=0 in both and len(both)>1
    v['diverse_April_only']+=many=={0};v['diverse_outside_April_only']+=bool(many) and 0 not in many;v['diverse_April_and_outside']+=0 in many and len(many)>1
    return len(both),len(many)


def matrices(dest,liblist,audits,summary,desc):
    long=H/'full-RNA-description-v1';assert sha(long/'seal.json')==desc['private_unit_sha256'];out={};tabs=summary['per_library'];root=H/'short-unfiltered-v1'
    for role in ('model','family'):
        filename,identifier,long_id,short_id,hkey,filekey = ('model-context.tsv.gz','id','id','model','Q20_union_fragments','model') if role=='model' else ('sequence-family-context.tsv.gz','family_id','family_id','sequence_family','Q20_fragments','family')
        file=long/filename;assert sha(file)==desc['tables'][filename];labels=['RNA_evidence','geometry','unique_exonic_sense_pair_all_cuts','N_split_ZMW','distinct_screened_full_length_sequences','N_exact_ZMW','N_walk_ZMW','within_stratum_walk_rank','within_stratum_observation_rank'] if role=='model' else ['model_specific_or_shared','n_context_models_including_proposers','discovery_ZMW','N_exact_family_ZMW'];meta={r[identifier]:tuple(r[k] for k in labels) for r in table(file)};assert len(meta)==desc[role+'_rows'];stats=defaultdict(Counter);lanes=[];hists=defaultdict(Counter);per=defaultdict(Counter)
        for lib,v in zip(liblist,tabs,strict=True):
            sfile=root/lib/('models.tsv' if role=='model' else 'families.tsv');assert sha(sfile)==v[filekey+'_table_sha256'];lanes.append(table(sfile))
        panel=zip(*lanes,strict=True);checks=Counter();p=dest/(role+'-by-library.tsv.gz');n=0
        with gzip.open(p,'wt',compresslevel=1) as f:
            w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow([long_id,*labels,'n_libs_exact','n_libs_diverse',*(l+'_'+k for l in liblist for k in ('Q20_fragments','distinct_pair_sequences','status'))]);prev=None
            for key,ms in sorted(meta.items()):
                n+=1
                if role=='model' and ms[5]=='NA':
                    w.writerow([key,*ms,'NA','NA',*(['NA','NA','no_model_specific_assay']*len(liblist))]);checks['unassignable_model']+=1;continue
                seq=next(panel);assert all(row[short_id]==key for row in seq) and (prev is None or prev<key);prev=key;hit=[];div=[];cols=[];checks['assessed']+=1
                for i,row in enumerate(seq):
                    h=int(row[hkey]);d=int(row['distinct_paired_sequences']);status=row['status'];assert 0<=d<=h and bool(d)==bool(h) and (d>=2)==(status=='two_distinct_pair_sequences') and (d==1)==(status=='one_pair_sequence')
                    if h: hit.append(i)
                    if d>=2:div.append(i)
                    cols.extend((h,d,status));per[liblist[i]][status]+=1
                groups=['all_assessed',ms[0]]
                if role=='model' and ms[0]=='recurrent_physical_split':
                    two=int(ms[4])>=2;different=ms[2]!='.' and len(set(ms[2].split('|')))==2
                    if two:groups.append('recurrent_physical_diverse_long')
                    if different:groups.append('recurrent_physical_distinct_exonic_labels')
                    if two and different:groups.append('recurrent_physical_distinct_labels_and_diverse_long')
                for group in groups:
                    a,b=membership(stats,group,hit,div);hists[group]['exact_libraries_'+str(a)]+=1;hists[group]['diverse_libraries_'+str(b)]+=1
                w.writerow([key,*ms,a,b,*cols])
            assert next(panel,None) is None
        for lib in liblist:assert dict(per[lib])==audits[lib][role+'_status']
        for group,v in stats.items():
            for name in ('diverse','exact'):
                assert v['any_'+name]==sum(v[name+'_'+suffix] for suffix in ('April_only','outside_April_only','April_and_outside'))<=v['assessed'];assert sum(n for k,n in hists[group].items() if k.startswith(name+'_libraries_'))==v['assessed']
        out[role]={'all_rows':n,'row_types':dict(checks),'groups_including_overlapping_subsets':dict(stats),'library_count_histograms':dict(hists)}
    return out


def main():
    assert __debug__ and os.environ['TMPDIR']==str(H);os.umask(0o077);s=O/'short-unfiltered-summary.json';summary=j(s);c=O/'full-RNA-surveys-closed.json';assert j(c)['receipts']['short-unfiltered-summary']==sha(s);desc=j(O/'full-RNA-description.json');assert desc['binding']['recount']==j(c)['receipts']['full-RNA-recount'];libs=[a['library'] for a in summary['per_library']];assert libs[0]=='BG_F4' and len(set(libs))==len(libs)==8
    files={lib:O/('short-library-check-'+lib+'.json') for lib in libs};audits={lib:j(p) for lib,p in files.items()};assert all(z['checker']==sha(Path(__file__).with_name('check_short_library.py')) and z['library_complete_sha256']==sha(H/'short-unfiltered-v1'/lib/'complete.json') and z['known_control']['archived_strict_IDs_and_pair_proxies_identical'] for lib,z in audits.items());cfg={'code':sha(__file__),'surveys_closed':sha(c),'long_description':sha(O/'full-RNA-description.json'),'short_summary':sha(s),'per_library_checks':{k:sha(p) for k,p in files.items()}};k='full-short-RNA-series-v1';u=unit(k,cfg,lambda d:matrices(d,libs,audits,summary,desc));put(O/'full-short-RNA-series.json',{'configuration':cfg,'seal':sha(H/k/'seal.json'),'matrix_hashes':u['files'],'library_order':libs,'scope':'Every frozen model / countable family, raw exact evidence by original library. Shared words do not vote for individual models. Repeated paired sequences are not UMIs. No cross-library pooling to call a model or assert it is a genomic rearrangement.',**u['checks']},0o644);print('RNA SERIES MATCHED TO ALL FROZEN ROWS WITHOUT POOLING',flush=True)


if __name__=='__main__':main()
