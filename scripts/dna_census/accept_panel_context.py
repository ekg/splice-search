#!/usr/bin/env python3
"""Independent small-file release check; runs only once the full native panel result exists.
No WGS/AGC access or sequence output. Enrich counts, not classifications.
"""
import csv
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path
from preflight import J, O, R, put, st

D=R/'results/junction-query-v1'
ROLES=('four_short_word','four_long_word','full_short_word','full_long_word','full_join40_placements','full_join96_placements')


def tally(table, supported):
    known={r['id']:r for r in supported};seen=set();stat=defaultdict(Counter);support_status=Counter();changes=Counter();control=None
    for r in table:
        eid=r['id'];assert eid not in seen;seen.add(eid);tier=known.get(eid,{}).get('tier','other_audited');assert r['original_DNA_stratum']==tier
        f22,f33,n22,n33,n40,n96=(int(r[k]) for k in ROLES);assert n22>=f22>=f33>=0 and n22>=n33>=n40>=n96>=0 and n33>=f33
        unique=int(r['full_unique_anchor_sets']);ambig=int(r['full_only_ambiguous_sets']);ns=int(r['full_sets_short_word']);nl=int(r['full_sets_long_word']);assert 0<=unique+ambig<=nl<=ns<=466 and ns<=n22 and nl<=n33 and unique+ambig<=n40
        full='verified_same_path_join' if unique else 'ambiguous_locus' if ambig else 'no_verified_join'
        assert full==r['full_placement_status'] and bool(n40)==bool(unique+ambig)
        old=r['four_placement_status'];assert old in {'verified_same_path_join','ambiguous_locus','no_verified_join'};changes[old+' -> '+full]+=1
        t=stat[tier];t['models']+=1;t['short_word_anywhere']+=n22>0;t['short_word_newly_found']+=f22==0<n22;t['long_word_newly_found']+=f33==0<n33;t['no_either_test_word_on_assembled_panel']+=n22==0;t[full]+=1
        if eid in known:
            assert f22==f33==0 and old=='no_verified_join';support_status['models']+=1
            outcome=full if n40 else 'short_or_long_word_only' if n22 else 'no_checked_junction_word'
            support_status[outcome]+=1
            if eid=='Dfce94d15576e40af1d33dc': control={'id':eid,'short_word_occurrences':n22,'long_word_occurrences':n33,'placement':full}
    assert len(seen)==1423 and len(known)==741 and known.keys()<=seen and control is not None
    return {k:dict(v) for k,v in stat.items()},dict(changes),dict(support_status),control


def main():
    assert __debug__;s=J(D/'panel-context.json');launch=J(D/'launch.json');parity=J(D/'four-set-parity.json');assert parity['all_counts_identical'] and parity['set_specific_counts_compared']==22768
    assert s['release_sha256']==st.sha(D/'panel-context.tsv') and s['preflight_sha256']==st.sha(D/'launch.json') and s['four_set_parity_sha256']==st.sha(D/'four-set-parity.json');assert s['full_complete_sha256']==J(D/'full-panel-run.json')['native_complete_sha256'];assert s['audited_genome_sha256']==launch['audited_genome_sha256']==J(O/'release.json')['audited_genome_sha256'];assert (s['sets'],s['paths'],s['bases'])==(466,38790,1403221029691)
    data=Path(__file__).resolve().parents[2]/'data/derived';p=data/'dna_syng_genome_events.tsv';assert st.sha(p)==J(O/'release.json')['release_files'][p.name]
    with p.open() as fp,(D/'panel-context.tsv').open() as fq:
        tiers,changes,status,control=tally(csv.DictReader(fq,delimiter='\t'),csv.DictReader(fp,delimiter='\t'))
    assert tiers==s['by_original_stratum'] and changes==s['placement_changes'] and control==s['FGFR3_TACC3_control']
    put(D/'acceptance.json',{'context_summary_sha256':st.sha(D/'panel-context.json'),'context_table_sha256':st.sha(D/'panel-context.tsv'),'full_run_sha256':st.sha(D/'full-panel-run.json'),'original_supported_table_sha256':st.sha(p),'checked_rows':1423,'supported_models_panel_outcomes_not_new_DNA_tiers':status,'checker_sha256':st.sha(__file__),'no_WGS_reread':True},0o644)
    print('FULL PANEL CONTEXT SMALL-FILE ACCEPTANCE PASS',status,flush=True)

if __name__=='__main__':main()
