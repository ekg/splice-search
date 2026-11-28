#!/usr/bin/env python3
"""Small independent acceptance of the held-out recount: same molecule IDs checked privately, not just equal totals."""
from collections import Counter,defaultdict
import csv
import os
from pathlib import Path
from heldout_inputs import H,O,R,bucket,j,put,sha,zmw
from collect_rna import jsonl

def main():
    assert __debug__ and os.environ['TMPDIR']==str(H);os.umask(0o077);a=j(O/'b01-RNA-recount.json');p=H/'b01-postfreeze-assays-v2';assert a['assay_sha256']==sha(p/'seal.json');s=j(p/'seal.json')['checks'];target=set(s['control_family_ids']);expected=set(s['control_base_model_ids']);d=H/'b01-long-recount-v2';assert a['complete_sha256']==sha(d/'complete.json') and j(d/'complete.json')['sealed_units']['b01']==sha(d/'b01/seal.json');ledger=d/'b01/molecule-votes.jsonl.gz';assert j(d/'b01/seal.json')['files'][ledger.name]==sha(ledger);con={};fam=defaultdict(set);mobs=defaultdict(set)
    for z,models,seqs,cs in jsonl(ledger):
        assert bucket(z)==1
        if cs:assert z not in con;con[z]=set(cs)
        for k in target.intersection(seqs):fam[k].add(z)
    whole=R/'results/syng-flnc-v1/whole-graph-audit/read-checks.tsv';hist={}
    with whole.open() as f:
        for r in csv.DictReader(f,delimiter='\t'):
            z=zmw(r['graph_path']);assert r['exact_112nt'] in ('0','1')
            if bucket(z)!=1:continue
            assert z not in hist;hist[z]={'C'+t for t in r['tile_starts0'].split(',')}|({'C112'} if int(r['exact_112nt']) else set())
    assert con==hist
    cat=H/'b01-RNA-catalogue-v1';assert sha(cat/'seal.json')==j(O/'b01-RNA-freeze.json')['result_seal'];pr=cat/'provisional.jsonl.gz';assert sha(pr)==j(cat/'seal.json')['files'][pr.name]
    for mid,z,w,ext,route,cl in jsonl(pr):
        if mid in expected:mobs[mid].add(z)
    cr=[r for r in jsonl(p/'sequence-families.jsonl.gz') if r['id'] in target];assert len(cr)==1 and len(expected)==1 and len(fam)==1;ref={z for z,cs in hist.items() if 'C112' in cs};m=set.union(*mobs.values());ff=set.union(*fam.values());assert ff==ref and m<=ff;v=cr[0];assert len(m)==j(O/'heldout-acceptance.json')['exact_with_clean_graph_split_and_second_axis']==v['discovery_ZMW'];rec={'recount_sha256':sha(O/'b01-RNA-recount.json'),'historical_positive_ledger_sha256':sha(whole),'new_per_molecule_votes_sha256':sha(ledger),'checker_sha256':sha(__file__),'same_heldout_molecule_ids_and_exact_tile_labels':True,'exact_control_molecules':len(ref),'blind_control_model_provisional_ZMW':len(m),'observed_short_bridge_family_distinct_ZMW':len(ff),'identical_set_for_112_and_short_family_in_this_bucket':True,'competing_local_context_models_containing_short_word_including_nominator':len(v['observed_context_models']),'directly_proposing_models_for_short_word':len(v['proposing_models']),'limit':'The short word has no unique model-specific abundance here. Its occurrence and the original 112 nt control are two overlapping measurements of the same molecules.'};put(O/'b01-RNA-handoff.json',rec,0o644);print('HELDOUT PER-MOLECULE CONTROL-ID AND SEQUENCE-GROUP RECONCILIATION PASS',flush=True)

if __name__=='__main__':main()
