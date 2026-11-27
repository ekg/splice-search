#!/usr/bin/env python3
"""Host controller: public benchmark, frozen model export, four-set parity, full panel, aggregate handoff.
Only reads assembly sequence and the frozen junction ledgers. Never touches FASTQs/BAMs or runs inference.
"""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import io
import json
import os
from pathlib import Path
import resource
import shutil
import subprocess as sp
import sys
import time

from preflight import H, J, O, R, W, put, st
from scan_all import lock
from finalize import SUPPORTED, write_text
import pilot

OUT = R/'results/junction-query-v1'
PRIVATE = H/'assembly-panel-query-v1'
PUBLIC = R/'scratch/junction-query-public-v2'
TOOL = R/'tools/impg-junction-query-v1/bin/impg'
AGC = R/'indexes/syng/HPRC_r2_assemblies_0.6.1.agc'
FULL = R/'indexes/syng/hprc-r2-full-k63-original/HPRC_r2_assemblies_0.6.1.syng'
FOUR = W/'graph/pan'
SOURCE_SHA = 'e9b417e4ea49a18009d522e33444f57b7c09773ff9ec0d5ecb942e282f5eba56'
AUDIT_SHA = '66889db04685d3bfb94080b560b2ef9caf7956d4cf93faf59e92216101a6ec38'
FREEZE = '2552c2172e2508dd976e639adb7fc47e06a023a277d34f169911bfec5551e208'
FOUR_SETS = {'CHM13#0','GRCh38#0','HG00097#1','HG00097#2'}
ROLES = ('flank1_40','flank2_40','join22','join33')


def sha_bytes(b):return hashlib.sha256(b).hexdigest()

def private_text(path, text):
    if path.exists():assert path.read_text()==text,'private ledger binding changed';return
    tmp=path.with_suffix('.part');tmp.write_text(text);tmp.chmod(0o600);tmp.rename(path)

def models():
    assert st.sha(O/'audited-genome.json')==AUDIT_SHA and st.sha(O/'audit-configuration.json')==FREEZE
    cfg=J(O/'audit-configuration.json');joint=H/'joint-v1';sealed=H/'audit-all';assert st.sha(joint/'receipt.json')==cfg['joint_sha256'];assert st.sha(joint/'recurrent-split.jsonl')==J(joint/'receipt.json')['hashes']['recurrent-split.jsonl']
    j=J(O/'audited-genome.json');assert st.sha(sealed/'complete.json')==j['private_audit_receipt_sha256'];complete=J(sealed/'complete.json');assert complete['config']==FREEZE
    out={};order=[];rows={}
    with (joint/'recurrent-split.jsonl').open() as s:
        for line in s:
            v=json.loads(line)
            if not v['primary'] or v['normal_seen']:continue
            eid=v['id'];assert eid==pilot.event_id(v['key']) and eid not in out
            a,b,ins=v['key'];rep,=v['support']['T']['reps'];dq=1 if a[2]!=b[2] else -1
            assert rep>=1 and (not ins or rep==1) and set(ins)<=set('ACGT')
            out[eid]=dict(id=eid,end1=a,end2=b,insert=ins,coupled=[[a[1]+i,b[1]+dq*i] for i in range(rep)])
    for n,pin in sorted(complete['groups'].items()):
        file=sealed/n;assert st.sha(file)==pin;g=J(file);assert g['bind']==FREEZE and [e['id'] for e in g['rows']]==g['ids'];order+=g['ids']
        for e in g['rows']:
            eid=e['id'];m=out[eid];assert (e['end1'],e['end2'],e['insert_nt'])==(m['end1'],m['end2'],len(m['insert'])) and eid not in rows
            rows[eid]=e
    assert set(rows)==set(out) and len(order)==len(rows)==1423 and sha_bytes(('\n'.join(order)+'\n').encode())==cfg['order_sha256']
    dest=PRIVATE/'models.jsonl';private_text(dest,''.join(json.dumps(out[e],separators=(',',':'))+'\n' for e in order));return dest,rows


def panel_hashes(prefix):
    manifest=prefix.parent/'files.sha256';want={}
    for line in manifest.read_text().splitlines():
        sha,n=line.split(maxsplit=1);n=n.removeprefix('*');
        for k in ('meta','names','pstep','spos','1gbwt','1khash'):
            suffix=('.' if k.startswith('1') or prefix.name.endswith('.syng') else '.syng.')+k
            if n==prefix.name+suffix:want[k]=sha
    assert len(want)==6;return want


def check_output(prefix,ledger,d,sets,expected_count):
    rec=J(d/'complete.json');cfg=J(d/'config.json');assert st.sha(d/'config.json')==rec['config_sha256'];assert st.sha(d/'summary.jsonl')==rec['summary_sha256'] and st.sha(d/'hits.jsonl')==rec['hits_sha256'];assert cfg['sha256']=={**panel_hashes(prefix),'agc':SOURCE_SHA,'models':st.sha(ledger),'executable':st.sha(TOOL)}
    lengths=defaultdict(dict);p=Path(str(prefix)+('.names' if prefix.name.endswith('.syng') else '.syng.names'))
    for line in p.read_text().splitlines():
        _,path,L,*_=line.split('\t');group=path.rsplit('#',1)[0];lengths[group][path]=int(L)
    sets=sets or set(lengths);assert set(cfg['sets'])==sets and len(rec['set_sha256_in_config_order'])==len(sets);total=paths=0
    for i,(g,seal) in enumerate(zip(sorted(sets),rec['set_sha256_in_config_order'])):
        u=d/'units'/f'set-{i:04}.json';assert (u.with_suffix('.sha256')).read_text()==seal==st.sha(u);x=J(u);assert x['bind']==rec['config_sha256'] and x['group']==g and x['paths']==len(lengths[g]) and x['bases']==sum(lengths[g].values());total+=x['bases'];paths+=x['paths']
    assert rec['models']==cfg['models']==expected_count and rec['paths_assessed']==paths==cfg['paths_expected'] and rec['bases_assessed']==total==cfg['bases_expected'];assert rec['signed_midpath_steps_compared_to_source']>0
    return total,paths,sets


def native(tag,prefix,ledger,d,sets,n,threads):
    env=dict(os.environ,IMPG_AGC_DECOMPRESSOR_SLOTS=str(min(threads,6)),RAYON_NUM_THREADS=str(threads));cmd=[str(TOOL),'junction-query','--index',str(prefix),'--assemblies',str(AGC),'--models',str(ledger),'--out',str(d),'--examples','3','-t',str(threads),'-v','0'];cmd+=(['--sets',','.join(sorted(sets))] if sets else []);metrics=OUT/(tag+'-run.json')
    # A retained resume unit is hash-bound to the executable, model ledger, panel sidecars,
    # selected sets and output cap. Never infer completion from the number of result files.
    if not (d/'complete.json').exists():
        start=time.monotonic();tmp=PRIVATE/(tag+'.time');sp.run(['/usr/bin/time','-f','%e %M','-o',str(tmp),'--',*cmd],env=env,check=True);elapsed,rss=tmp.read_text().strip().split();bytes_=sum(f.stat().st_size for f in d.rglob('*') if f.is_file());m={'native_wall_seconds':float(elapsed),'peak_RSS_KiB':int(rss),'retained_result_bytes':bytes_,'max_rayon_workers':threads,'decompressor_slots_cap':min(threads,6),'no_wall_clock_cutoff':True,'source_archive_sha256':SOURCE_SHA,'executable_sha256':st.sha(TOOL),'native_config_sha256':st.sha(d/'config.json'),'native_complete_sha256':st.sha(d/'complete.json')};put(metrics,m,0o644)
    total,paths,groups=check_output(prefix,ledger,d,sets,n);assert metrics.is_file() and J(metrics)['native_complete_sha256']==st.sha(d/'complete.json');print('VERIFIED',tag,len(groups),'sets',paths,'paths',total,'bases',flush=True)
    return J(metrics)


def read_rows(d):
    with (d/'summary.jsonl').open() as stream:
        for line in stream:yield json.loads(line)


def parity(d,rows):
    v=list(read_rows(d));assert [z['id'] for z in v]==list(rows) and len(v)==1423
    for z in v:
        pri=rows[z['id']]['literal_counts'];gold=[*pri['flanks'],*pri['join']];
        for k,want in zip(ROLES,gold):
            val=z['literal'][k];assert val['by_set']==want and val['occurrences']==sum(want.values()) and val['status']!= 'not_assessed', 'HOLD: four-set per-model literal parity failed'
    return {'models':len(v),'model_word_comparisons':len(v)*len(ROLES),'set_specific_counts_compared':len(v)*len(ROLES)*4,'all_counts_identical':True,'sealed_audit':AUDIT_SHA,'four_complete_sha256':st.sha(d/'complete.json')}


def release(rows,four,full):
    # Release no sample sequence or list of local-PBMC-supported/normal-only loci. IDs are the
    # 1,423 *tumour-nominated* frozen keys. Original six-way dispositions stay untouched on host.
    q={z['id']:z for z in read_rows(four)};fs={z['id']:z for z in read_rows(full)};assert list(q)==list(fs)==list(rows);out=io.StringIO();w=csv.writer(out,delimiter='\t',lineterminator='\n');w.writerow('id original_DNA_stratum four_short_word four_long_word full_short_word full_long_word full_sets_short_word full_sets_long_word full_join40_placements full_join96_placements four_placement_status full_placement_status full_unique_anchor_sets full_only_ambiguous_sets'.split());by=defaultdict(Counter);changes=Counter();all_status=Counter()
    for eid,row in rows.items():
        a,b=q[eid],fs[eid];tier=row['tier'] if row['tier'] in SUPPORTED else 'other_audited';A=a['literal'];B=b['literal']
        for k in A:
            assert {g:n for g,n in B[k]['by_set'].items() if g in FOUR_SETS}==A[k]['by_set'] and A[k]['reason']==B[k]['reason'],'HOLD: full/four mismatch on common paths'
        v=by[tier];v['models']+=1;full22,full33=(B[k]['occurrences'] for k in ('join22','join33'));old22,old33=(A[k]['occurrences'] for k in ('join22','join33'));assert full22>=full33>=B['joined40']['occurrences'] and old22>=old33
        v['short_word_anywhere']+=int(full22>0);v['short_word_newly_found']+=int(old22==0 and full22>0);v['long_word_newly_found']+=int(old33==0 and full33>0);v['no_either_test_word_on_assembled_panel']+=int(full22==0 and full33==0);v[b['placement']]+=1;changes[a['placement']+' -> '+b['placement']]+=1;all_status[b['placement']]+=1
        w.writerow([eid,tier,old22,old33,full22,full33,B['join22']['sets_with_hit'],B['join33']['sets_with_hit'],B['joined40']['occurrences'],B['joined96']['occurrences'],a['placement'],b['placement'],len(b['unique_anchor_sets']),len(b['ambiguous_only_sets'])]);
    dest=OUT/'panel-context.tsv';write_text(dest,out.getvalue());cfg=J(full/'config.json');ctrl='Dfce94d15576e40af1d33dc';C=fs[ctrl];s={'stage':'post-freeze source-backed full public assembly context; not de novo full-panel discovery, a germline genotype or a new tumour callset','release_sha256':st.sha(dest),'audited_genome_sha256':AUDIT_SHA,'preflight_sha256':st.sha(OUT/'launch.json'),'four_set_parity_sha256':st.sha(OUT/'four-set-parity.json'),'whole_panel_sha256':cfg['sha256'],'full_complete_sha256':st.sha(full/'complete.json'),'paths':cfg['paths_expected'],'bases':cfg['bases_expected'],'sets':len(cfg['sets']),'by_original_stratum':dict(by),'placement_status_counts':all_status,'placement_changes':changes,'FGFR3_TACC3_control':{'id':ctrl,'short_word_occurrences':C['literal']['join22']['occurrences'],'long_word_occurrences':C['literal']['join33']['occurrences'],'placement':C['placement']},'semantics':'Exact contiguous public AGC sequence; no stitching across contigs. Unique 40- or 96-base flanks in both reporting and target haplotype for a verified join. Does not establish this patient carries a public allele. Per-model prior tumour/PBMC support is unchanged.'};put(OUT/'panel-context.json',s,0o644);return s


def main():
    p=argparse.ArgumentParser();p.add_argument('--fixture',required=True,type=Path);p.add_argument('--bench-only',action='store_true');args=p.parse_args();os.umask(0o077);assert __debug__ and st.gate() and not os.getenv('IMPG_PANEL_LEGACY_V1_OK');assert len(os.sched_getaffinity(0))<=24
    PRIVATE.mkdir(exist_ok=True,mode=0o700);assert PRIVATE.stat().st_mode&0o077==0;guard=lock(PRIVATE/'owner.lock');assert TOOL.is_file() and FULL.parent.is_dir() and OUT.is_dir() and shutil.disk_usage(R).free>100*1024**3
    fixture=J(args.fixture/'fixture.json');assert fixture['passed'] and fixture['tool_sha256']==st.sha(TOOL) and all(st.sha(args.fixture/k/'complete.json')==h for k,h in fixture['outputs'].items());print('PUBLIC FIXTURE RECEIPT VERIFIED',flush=True)
    bench=PUBLIC/'real-public-models.jsonl';items=[]
    for i,k in enumerate((7648137,26530921,46119203,61892300)):
        c='GRCh38#0#chr1';items.append({'id':f'ordinary{i}','end1':[c,k,'L'],'end2':[c,k,'R'],'insert':'','coupled':[[k,k]]});items.append({'id':f'nonordinary{i}','end1':[c,k,'L'],'end2':['GRCh38#0#chr2',k,'R'],'insert':'AC','coupled':[[k,k]]})
    private_text(bench,''.join(json.dumps(m)+'\n' for m in items));bn=PUBLIC/'real-benchmark';native('public-real-benchmark',FULL,bench,bn,{'GRCh38#0'},len(items),1);r=list(read_rows(bn));assert all(z['literal']['joined40']['occurrences']>=1 for z in r if z['id'].startswith('ordinary'));assert J(bn/'config.json')['syng_metadata_version']==1 and J(bn/'config.json')['syncmer_length']==63
    if args.bench_only:return
    ledger,rows=models();launch={'input_models':len(rows),'known_insert_models':sum(bool(v['insert_nt']) for v in rows.values()),'models_sha256':st.sha(ledger),'audited_genome_sha256':AUDIT_SHA,'freeze_sha256':FREEZE,'public_fixture_sha256':st.sha(args.fixture/'fixture.json'),'public_benchmark_receipt_sha256':st.sha(bn/'complete.json'),'controller_sha256':st.sha(__file__),'executable_sha256':st.sha(TOOL),'full_staged_panel_manifest_sha256':st.sha(FULL.parent/'files.sha256'),'scope':'read-only assembly lookup, native PanelIdentity override not used; no WGS or patient inference'};put(OUT/'launch.json',launch,0o644)
    four=PRIVATE/'four';native('four-set',FOUR,ledger,four,None,len(rows),4);assert set(J(four/'config.json')['sets'])==FOUR_SETS and J(four/'config.json')['syncmer_length']==31 and J(four/'config.json')['syng_metadata_version']==2;put(OUT/'four-set-parity.json',parity(four,rows),0o644);print('GATE: ALL 1423 FROZEN MODELS REPRODUCE FOUR-SET EXACT COUNTS; START FULL PANEL',flush=True)
    full=PRIVATE/'full';native('full-panel',FULL,ledger,full,None,len(rows),12);cfg=J(full/'config.json');assert (len(cfg['sets']),cfg['paths_expected'],cfg['bases_expected'])==(466,38790,1403221029691);summary=release(rows,four,full);guard.close();print('FULL PANEL VERIFIED; COMPARISON TABLE READY',sum(summary['placement_status_counts'].values()),flush=True)

if __name__=='__main__':main()
