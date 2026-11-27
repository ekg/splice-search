#!/usr/bin/env python3
"""Reconcile the held-out RNA rescue report; recover a known RNA control only AFTER both ledgers freeze."""
from collections import Counter,defaultdict
import csv
import fcntl
import gzip
import json
import os
from pathlib import Path
from heldout_inputs import A,FAI,GFF,H,O,PY,R,REF,S,bucket,command,fasta,j,put,sha,unit,verify,zmw
from census_refine import canonical,rc
from census_splice_compare import centre_status,read_alns,PHYS
from census_pilot_review import load,same_boundary

def main():
    assert __debug__ and os.environ['TMPDIR']==str(H);os.umask(0o077);lock=(H/'check.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    obs=j(O/'heldout-observations.json');assert obs['inputs_sha256']==sha(O/'heldout-inputs.json');bind=sha(O/'heldout-observations.json'); G=H/'b01-graph/nominations/nominations.tsv';reads=H/'b01-walk/walk/sample.fa'
    for k,seal in obs['sealed_units'].items():assert sha(H/k/'seal.json')==seal;verify(H/k,obs['inputs_sha256'] if k=='b01-walk' else obs['sealed_units']['b01-walk'])
    def refine(t):command(t,'local',PY,'-B',S/'census_refine.py',G,reads,REF,FAI,GFF,t/'models');return j(t/'models/summary.json')
    local=unit('b01-local',bind,refine)
    if not (O/'heldout-rescue.json').is_file():return
    result=j(O/'heldout-rescue.json');assert result['observations_sha256']==bind and result['result_seal_sha256']==sha(H/'b01-rescue/seal.json');check=verify(H/'b01-rescue',sha(O/'rescue-binding.json'));assert check['checks']==result['observations']
    # Evidence totals must count model, path, ZMW and pair as distinct units.
    rows=[json.loads(l) for l in gzip.open(H/'b01-rescue/review/private-pair-evidence.jsonl.gz','rt')];assert len(rows)==sum(result['observations']['status_pairs'].values())
    bins=defaultdict(Counter);qualified=defaultdict(set);new=defaultdict(set);short=set()
    for x in rows:
        good=x['status']=='source_checked_split_for_review';matched=x['graph_compatible'];b=bins[x['bin']];b.update(dict(mapper_pairs=1,graph_compatible=int(matched),additional_checked_pairs=int(good and not matched),graph_or_checked_rescue=int(good or matched)))
        if good:
            assert x['word'] and x['equivalent_cuts'] and bucket(x['zmw'])==1;qualified[x['model']].add(x['zmw'])
            if not matched:
                new[x['model']].add(x['zmw'])
                if x['bin']=='100-149':short.add(x['zmw'])
    rep=result['observations'];assert dict(bins)==rep['shorter_mapped_arm_bins'] and len(qualified)==rep['qualified_exact_models'] and len(new)==rep['models_with_additional_qualified_observation'] and bool(short)==result['short_arm_increment_gate']
    # Only now use the frozen original positive control, never to seed discovery. Compare within THIS bucket.
    J=R/'results/syng-flnc-v1/junction';meta=j(J/'junction.json');word=meta['modal_nt'];part,=meta['modal_partitions'];assert len(word)==112
    with (J/'rna-implied-parent-coordinates.tsv').open() as f:co={z['gene']:z for z in csv.DictReader(f,delimiter='\t') if z['reference_path'].startswith('CHM13#')}
    l,r=co['FGFR3'],co['TACC3'];expected=list(canonical(l['reference_path'],'+',int(l['reference_pos1']),r['reference_path'],'+',int(r['reference_pos1'])-1,part['between_parents_nt']))
    exact={n for n,s in fasta(reads) if word in s or rc(word) in s};L=H/'b01-local/models';ids={m['local_model_id'] for m in load(L/'local-models.tsv') if expected in json.loads(m['equivalent_models_CHM13_interbase0_JSON'])}
    by=defaultdict(list)
    for g in load(G):by[g['path']].append(g)
    hits=defaultdict(list)
    for x in load(L/'local-model-evidence.tsv.gz'):
        if x['local_model_id'] in ids:hits[x['path']].append(by[x['path']][int(x['edge0'])])
    with gzip.open(H/'b01-CHM13/align/hits.paf.gz','rt') as f:ch={n:v for n,v in read_alns(f) if n in hits}
    gr=defaultdict(list)
    for x in load(H/'b01-GRCh38/align/split-pairs.tsv'):
        if x['path'] in hits and x['class'] in PHYS:gr[x['path']].append(x)
    corroborated={n for n in hits if any(centre_status(g,ch.get(n,[]))[0]=='two_HQ_split_placements' and any(same_boundary(g,x) for x in gr[n]) for g in hits[n])}
    rescued={x['path'] for x in rows if x['status']=='source_checked_split_for_review' and expected in x['equivalent_cuts']}
    positive=corroborated|rescued;op=len(exact);whole=len({zmw(n) for n in exact});assert op==whole
    rec={'original_sample_molecules':obs['bucket_1_molecules'],'observations_sha256':bind,'rescue_sha256':sha(O/'heldout-rescue.json'),'baseline_local_seal_sha256':sha(H/'b01-local/seal.json'),'checker_sha256':sha(__file__),'targeted_control_sources_sha256':[sha(J/f) for f in ('junction.json','rna-implied-parent-coordinates.tsv')],'exact_112_ZMW_in_heldout':op,'exact_with_blind_graph_base_model':len(exact&hits.keys()),'exact_with_clean_graph_split_and_second_axis':len(exact&corroborated),'exact_with_qualified_alignment_route':len(exact&rescued),'exact_with_either_clean_route':len(exact&positive),'all_expected_graph_model_ZMW':len(hits),'additional_distinct_100_149_ZMW':len(short),'additional_distinct_models_with_2plus_new_ZMW':sum(len(s)>=2 for s in new.values()),'synthetic_and_increment_passed':bool(short) and j(O/'synthetic-gate.json')['passed'],'control_recovered_on_heldout':bool(exact&positive),'scope':'positive-control comparison on this blinded bucket only; not every junction has 112 nt of probe opportunity. Counts are overlapping; unknown expression, normal tissue and RT/PCR artefacts not excluded.'};put(O/'heldout-acceptance.json',rec,0o644);print('HELDOUT RECONCILIATION AND POST-FREEZE CONTROL COMPLETE',rec['exact_with_either_clean_route'],op,flush=True)

if __name__=='__main__':main()
