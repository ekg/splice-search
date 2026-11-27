#!/usr/bin/env python3
"""Select a named witness from every verified (model, assembly set) unit, not just the display sample.
Re-read only short source intervals through the independent C++ AGC reader. No WGS or panel scan.
"""
import argparse
from functools import lru_cache
import json
import os
from pathlib import Path
import subprocess

from run_junction_panel import AGC, FULL, J, OUT, PRIVATE, SOURCE_SHA, put, st

ROLES = ('flank1_40', 'flank2_40', 'join22', 'join33', 'joined40', 'flank1_96', 'flank2_96', 'joined96')
TRANS = str.maketrans('ACGT', 'TGCA')


def rc(word):
    return word.translate(TRANS)[::-1]


def source_ranges(helper, lengths, queries):
    queries = list(dict.fromkeys(queries))
    request = ''.join(f'{name}\t{lengths[name]}\t{lo}\t{hi}\n' for name, lo, hi in queries)
    result = subprocess.run([helper, AGC], input=request, capture_output=True, text=True)
    if result.returncode:
        raise RuntimeError(f'AGC range reader failed: {result.returncode}')
    values = result.stdout.splitlines()
    assert len(queries) == len(values) and all(len(s) == hi-lo and not (set(s)-set('ACGT'))
                                                for (_,lo,hi),s in zip(queries,values))
    return dict(zip(queries,values))


def arm_interval(end, width):
    name, cut, side = end
    return (name, cut-width, cut) if side == 'L' else (name, cut, cut+width)


def main(helper):
    assert __debug__ and st.gate() and PRIVATE.stat().st_mode & 0o077 == 0
    os.umask(0o077)
    full = PRIVATE/'full'; ledger = PRIVATE/'models.jsonl'; accepted = J(OUT/'acceptance.json')
    s = J(OUT/'panel-context.json'); cfg = J(full/'config.json'); done = J(full/'complete.json')
    assert accepted['context_summary_sha256'] == st.sha(OUT/'panel-context.json')
    assert s['full_complete_sha256'] == st.sha(full/'complete.json') and done['config_sha256'] == st.sha(full/'config.json')
    assert cfg['sha256'] == s['whole_panel_sha256'] and cfg['sha256']['agc'] == st.sha(AGC) == SOURCE_SHA
    assert cfg['sha256']['models'] == st.sha(ledger) and done['summary_sha256'] == st.sha(full/'summary.jsonl')
    names = Path(str(FULL)+'.names'); assert st.sha(names) == cfg['sha256']['names']
    paths=[]; lengths={}
    for line in names.read_text().splitlines():
        idx,path,n,*_ = line.split('\t'); assert int(idx) == len(paths) and path not in lengths
        paths.append(path); lengths[path]=int(n)
    models = [json.loads(l) for l in ledger.read_bytes().splitlines()]
    summaries = [json.loads(l) for l in (full/'summary.jsonl').read_bytes().splitlines()]
    assert [m['id'] for m in models] == [z['id'] for z in summaries] and len(models)==cfg['models']==1423
    # Reconstruct the insertion-order canonical word IDs from fresh source bytes, not from the output coordinates.
    req=[arm_interval(m[end],96) for m in models for end in ('end1','end2')]
    arms=source_ranges(helper,lengths,req); ids={}; witnesses=[]; requests=[]; pos=0
    offset={g:i for i,g in enumerate(cfg['sets'])}; assert len(offset)==466
    @lru_cache(maxsize=8)
    def unit(group):
        i=offset[group]; p=full/'units'/f'set-{i:04}.json'
        assert st.sha(p)==p.with_suffix('.sha256').read_text()==done['set_sha256_in_config_order'][i]
        u=J(p);assert u['group']==group and u['bind']==done['config_sha256'];return u['counts']
    for m,z in zip(models,summaries):
        l=arms[arm_interval(m['end1'],96)];r=arms[arm_interval(m['end2'],96)]
        if m['end1'][2]=='R':l=rc(l)
        if m['end2'][2]=='L':r=rc(r)
        ins=m['insert'];assert isinstance(ins,str)
        def join(w):return l[-w:]+ins+r[:w]
        words=(l[-40:],r[:40],join(22),join(33),join(40),l,r,join(96))
        keys=[str(ids.setdefault(min(w,rc(w)),len(ids))) for w in words]
        ref=m['end1'][0].rsplit('#',1)[0]; groups=z['unique_anchor_sets']; assert len(groups)==len(set(groups))
        assert bool(groups)==(z['placement']=='verified_same_path_join')
        if not groups:continue
        pos+=1
        # Independently recompute the complete set of claimed positive groups from role multiplicities.
        def count(k,g):return z['literal'][ROLES[k]]['by_set'].get(g,0)
        def qualifies(g,indices):
            a,b,j=indices
            return count(j,g)>0 and all(count(a,target)==count(b,target)==1 for target in (g,ref))
        assert set(groups)=={g for g in offset if qualifies(g,(0,1,4)) or qualifies(g,(5,6,7))}
        for g in groups:
            for target in (ref,g):
                obs=unit(target)
                assert all(obs.get(k,{}).get('n',0)==count(i,target) for i,k in enumerate(keys))
            w,j=(96,7) if qualifies(g,(5,6,7)) else (40,4)
            pid,lo,back=unit(g)[keys[j]]['examples'][0];path=paths[pid];word=words[j];hi=lo+len(word)
            assert path.rsplit('#',1)[0]==g and 0<=lo<hi<=lengths[path]
            reverse = back ^ (word > rc(word)); palindrome = word == rc(word)
            a,b=([hi-w,hi],[lo,lo+w]) if reverse else ([lo,lo+w],[hi-w,hi])
            witnesses.append({'id':m['id'],'set':g,'path':path,'strand':'+/-' if palindrome else '-' if reverse else '+',
                              'arm1':a,'arm2':b,'arm_bases':w,'intervening_bp':len(ins)})
            requests.append(((path,lo,hi),rc(word) if reverse else word))
    assert len(ids)==cfg['distinct_canonical_words'] and pos==s['placement_status_counts']['verified_same_path_join']
    targets=source_ranges(helper,lengths,(q for q,_ in requests))
    assert all(targets[q]==expected for q,expected in requests)
    assert len({(w['id'],w['set']) for w in witnesses})==len(witnesses)==sum(len(z['unique_anchor_sets']) for z in summaries)
    assert st.sha(full/'hits.jsonl')==done['hits_sha256']
    display={w['id'] for w in map(json.loads,(full/'hits.jsonl').read_bytes().splitlines()) if w['unique_flanks_in_reporting_and_target_set']}
    assert display<={w['id'] for w in witnesses}
    dest=PRIVATE/'positive-witnesses.json';put(dest,{'unit':'one source-checked named path per verified model and haplotype set; coordinates 0-based half-open','rows':witnesses},0o600)
    receipt={'full_complete_sha256':st.sha(full/'complete.json'),'acceptance_sha256':st.sha(OUT/'acceptance.json'),
             'private_witnesses_sha256':st.sha(dest),'verified_models':pos,'verified_model_set_pairs':len(witnesses),
             'models_with_unique_witness_in_original_capped_display':len(display),'source_agc_sha256':SOURCE_SHA,
             'reader_binary_sha256':st.sha(helper),'checker_sha256':st.sha(__file__),'unique_reporting_ranges':len(arms),
             'unique_target_ranges':len(targets),'widths_used':{str(w):sum(r['arm_bases']==w for r in witnesses) for w in (40,96)},
             'semantics':'Target word and both arms re-extracted from the original AGC for every claimed unique model/set. Coordinates stay private; not new genotypes or a second full scan.'}
    put(OUT/'positive-witness-check.json',receipt,0o644)
    print('SOURCE CHECKED EVERY VERIFIED MODEL/SET',pos,len(witnesses),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('range_reader',type=Path);main(p.parse_args().range_reader)
