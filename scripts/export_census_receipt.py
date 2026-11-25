#!/usr/bin/env python3
"""Export aggregate QC and fingerprints only. Never export reads, per-molecule IDs or patient records."""
import csv
import gzip
import hashlib
from itertools import groupby
import json
from pathlib import Path
import sys


def run(root,out):
    d=root/'results/fusion-census-v1'
    def doc(p):return json.loads((d/p).read_text())
    walk=doc('pilot-01/walk/walk.json');nom=doc('pilot-01/nominations/summary.json');local=doc('pilot-01-local/local/summary.json');axes=doc('pilot-01-splice/comparison.json')['axes'];review=doc('pilot-01-review-v2/review.json');replay=doc('pilot-01-unblind/control.json')
    assert walk['sample_paths']==nom['sample_paths']==review['pilot_QC_ZMW']==replay['pilot']['paths'] and local['different_models']==review['local_models'] and sum(nom['edges_by_class'].values())==review['anchor_edges']
    assert replay['gate_passed'] and replay['all_primary_FLNC_paths']==walk['input_paths']
    # Enforce integer count cells even for singletons, and independently reconcile all votes.
    ranked=d/'pilot-01-review-v2'
    with (ranked/'events.tsv').open() as f:events={r['model_id']:r for r in csv.DictReader(f,delimiter='\t')}
    checked=set()
    with gzip.open(ranked/'read-evidence.tsv.gz','rt') as f:
        for mid,rows in groupby(csv.DictReader(f,delimiter='\t'),key=lambda r:r['model_id']):
            votes=list(rows);assert mid not in checked;checked.add(mid);row=events[mid]
            assert int(row['N_model'])==len(votes)==len({r['zmw'] for r in votes})
            for field,vote in [('N_split','N_split_vote'),('N_both_mapper_axes','N_two_mapper_axis_vote'),('N_both_mapper_and_anchor_axes','N_two_mapper_and_graph_axis_vote')]:
                assert int(row[field])==sum(int(r[vote]) for r in votes)
            assert int(row['N_model'])>=int(row['N_split'])>=int(row['N_both_mapper_axes'])>=int(row['N_both_mapper_and_anchor_axes']) and row['N_walk']=='NA'
    assert checked==events.keys() and len(checked)==review['local_models']
    files='pilot-01/methods.sha256 pilot-01/outputs.sha256 pilot-01/fixture/gate.json pilot-01-local/methods.sha256 pilot-01-local/outputs.sha256 pilot-01-local/fixture/gate.json pilot-01-splice/methods.sha256 pilot-01-splice/outputs.sha256 pilot-01-splice/fixture/gate.json pilot-01-review-v2/events.tsv pilot-01-review-v2/junction-windows.fa pilot-01-review-v2/read-evidence.tsv.gz pilot-01-review-v2/mapper-opportunity.tsv pilot-01-review-v2/CHM13-mapper-only-rescue.tsv.gz pilot-01-review-v2/unresolved-edges.tsv.gz pilot-01-review-v2/review.json pilot-01-unblind/control.json pilot-01-unblind/blind-output-sha256.json'.split()
    sha={}
    for p in files:
        with (d/p).open('rb') as f:sha[p]=hashlib.file_digest(f,'sha256').hexdigest()
    receipt=dict(scope='One deterministic April femur FLNC pilot. Full-library target replay only; not a full-library blind discovery census.',walk=walk,nomination=nom,local_refinement=local,independent_splice_comparison_paths=axes,review_tiers=review['tier_counts'],mapper_only_by_graph_flow=review['mapper_only_by_graph_flow'],known_control_replay=replay,product_sha256=sha)
    out.write_text(json.dumps(receipt,indent=2)+'\n');print(out)

if __name__=='__main__':run(*(Path(x) for x in sys.argv[1:]))
