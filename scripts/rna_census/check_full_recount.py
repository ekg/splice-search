#!/usr/bin/env python3
"""Verify the full post-freeze RNA recount from signed-off block ledgers, by physical molecule.
Do not assume that a control's bridge/112-nt window, or its discovery and exact sets, coincide.
Only aggregate counts leave private storage. Does not recruit new candidates or touch FASTQs/WGS.
"""
from collections import Counter, defaultdict
import csv
import os

from heldout_inputs import H, O, R, j, put, sha, verify, zmw
from collect_rna import jsonl


def checked_file(path, seal):
    assert sha(path) == seal['files'][path.name], 'sealed input mismatch'
    return path


def main():
    assert __debug__ and os.environ['TMPDIR'] == str(H)
    os.umask(0o077)
    root = H/'full-long-recount-v2'
    panel = H/'full-postfreeze-assays-v2'
    cat = H/'full-RNA-catalogue-v1'
    rp = O/'full-RNA-recount.json'
    recount = j(rp)
    freeze = j(O/'full-RNA-freeze.json')
    assert sha(O/'full-RNA-freeze.json') == recount['frozen_RNA_sha256']
    assert sha(cat/'seal.json') == freeze['result_seal']
    assert sha(panel/'seal.json') == recount['assay_sha256']
    assert sha(root/'complete.json') == recount['complete_sha256']
    result = j(root/'complete.json')
    assert result['input']['frozen_RNA'] == recount['frozen_RNA_sha256']
    assert result['panel_sha256'] == recount['assay_sha256']
    assert sha(root/'model-counts.json') == result['model_counts_sha256']
    assert sha(root/'family-counts.json') == result['family_counts_sha256']
    ps = j(panel/'seal.json'); cs = j(cat/'seal.json')
    cc = ps['checks']; control_models = set(cc['control_base_model_ids']); target = set(cc['control_family_ids'])
    families = {r['id']: r for r in jsonl(checked_file(panel/'sequence-families.jsonl.gz', ps))}
    assay = {}
    for r in jsonl(checked_file(panel/'assays.jsonl.gz', ps)):
        if r.get('family'): assay[r['id']] = r['model']
    assert families.keys() == assay.keys() and target == {k for k,v in families.items() if control_models.intersection(v['proposing_models'])}
    # Re-identify every (molecule, observed bridge), retaining shared words exactly once per molecule.
    expected = defaultdict(set); members = defaultdict(set); control_proposers = set()
    for mid, z, k, route, bad in jsonl(checked_file(cat/'screened-observations.jsonl.gz', cs)):
        if mid in control_models: control_proposers.add(z)
        if k not in assay:
            assert bad
            continue
        expected[z].add(k)
        if not bad:
            assert assay[k] == mid
            members[mid].add(z)
    n_expected = sum(map(len, expected.values()))
    n_expected_paths = len(expected)
    seen = set(); controls = {}; ctrl_family = defaultdict(set)
    counts = defaultdict(Counter); fc = defaultdict(Counter); all_controls = Counter(); totals = Counter(); ns = Counter()
    layout_path = H/'full-v1/input/complete.json'
    assert sha(layout_path) == j(O/'full-inputs.json')['input_manifest_sha256']
    blocks = j(layout_path)['chunks']
    assert {v['tag'] for v in blocks} == set(result['sealed_units']) and len(blocks) == 101
    for v in blocks:
        block = root/v['tag']
        assert sha(block/'seal.json') == result['sealed_units'][v['tag']]
        b = verify(block, {'panel_sha256': recount['assay_sha256'], 'source_sha256': v['sha256']})
        checks = b['checks']; n = 0
        assert (checks['reads'], checks['bases']) == (v['paths'], v['bases'])
        for z, votes, seqs, ctrl in jsonl(block/'molecule-votes.jsonl.gz'):
            assert z not in seen and len(seqs) == len(set(seqs))
            seen.add(z); n += 1
            want = expected.pop(z, set()); assert want.issubset(seqs), 'missing acquisition on discovery molecule'
            exact = set(); ns['any_family'] += bool(seqs)
            for k in seqs:
                fc[k]['N_exact'] += 1; fc[k]['N_also_discovery'] += int(k in want)
                if assay[k]: exact.add(assay[k])
                if k in target: ctrl_family[k].add(z)
            assert exact == {mid for mid, roles in votes.items() if 'N_exact_bridge' in roles}
            ns['any_specific_model_bridge'] += bool(exact)
            for mid, roles in votes.items():
                assert mid in members and len(roles) == len(set(roles))
                counts[mid].update(roles)
                if z in members[mid]: counts[mid].update(s+'_also_discovery' for s in roles)
            if ctrl:
                controls[z] = set(ctrl); all_controls.update(ctrl)
        assert n == checks['positive_paths_any_assay_or_control']; totals.update(reads=v['paths'], bases=v['bases'])
    assert not expected and (totals['reads'],totals['bases']) == (recount['molecules_scanned'],recount['bases'])
    assert dict(counts) == j(root/'model-counts.json') and dict(fc) == j(root/'family-counts.json')
    assert all(v['N_also_discovery'] == families[k]['discovery_ZMW'] for k,v in fc.items())
    # Independent molecule-by-molecule comparison to the archived positive controls, not just equal totals.
    archive = R/'results/syng-flnc-v1/whole-graph-audit/read-checks.tsv'
    orig = {}
    with archive.open() as f:
        for row in csv.DictReader(f,delimiter='\t'):
            z = zmw(row['graph_path']); assert z not in orig and row['exact_112nt'] in ('0','1')
            orig[z] = {'C'+off for off in row['tile_starts0'].split(',')} | ({'C112'} if int(row['exact_112nt']) else set())
    assert controls == orig and all(recount['known_control'][k] == n for k,n in all_controls.items())
    exact112 = {z for z, cs in orig.items() if 'C112' in cs}
    three = {z for z, cs in orig.items() if {'C6','C17','C42'} <= cs}
    any_tile = {z for z,cs in orig.items() if cs-{'C112'}}
    assert (len(any_tile), len(three), len(exact112)) == (464,444,434)
    assert len(three) == recount['known_control']['three_same_orientation_spacing']
    family_union = set().union(*(ctrl_family[k] for k in target))
    assert target and all(len(ctrl_family[k]) == fc[k]['N_exact'] for k in target)
    report = {
        'recount_sha256': sha(rp), 'checker_sha256': sha(__file__), 'old_control_ledger_sha256': sha(archive),
        'fully_rehashed_blocks': len(blocks), 'paths': totals['reads'], 'bases': totals['bases'],
        'families': len(fc), 'shared_families': sum(v is None for v in assay.values()), 'specific_models': len(counts),
        'discovery_ZMW_bridge_pairs_refound': n_expected, 'distinct_ZMW_originating_these_pairs': n_expected_paths,
        'distinct_ZMW_with_any_countable_bridge': ns['any_family'],
        'distinct_ZMW_with_any_specific_bridge': ns['any_specific_model_bridge'],
        'full_counts_equal_reduction_of_private_molecule_ledgers': True,
        'known_control': {
            'original_and_recount_control_IDs_and_tile_labels_identical': True,
            'any_stored_tile': len(any_tile), 'three_at_expected_orientation_and_spacing': len(three), 'full_112nt': len(exact112),
            'blind_base_models': len(control_models), 'blind_base_model_dispositions': recount['control_blind_dispositions'],
            'blind_base_model_provisional_ZMW': len(control_proposers),
            'distinct_short_bridge_families_from_control_models': len(target),
            'short_family_union_ZMW': len(family_union), 'both_short_and_full112_ZMW': len(family_union&exact112),
            'short_without_full112': len(family_union-exact112), 'full112_without_short': len(exact112-family_union),
            'provisional_with_full112': len(control_proposers&exact112),
            'families': sorted([{'directly_proposing_models': len(families[k]['proposing_models']),
                              'context_models_including_proposers': len(families[k]['observed_context_models']),
                              'shared': assay[k] is None, 'exact_ZMW': len(ctrl_family[k])} for k in target],
                              key=lambda a:tuple(sorted(a.items()))),
        },
        'limits': 'One library. A molecule, a bridge sequence and a local model are different units. Shared bridge counts are not abundances for each possible source. The historical control is a replay, not independent replication.',
    }
    put(O/'full-RNA-molecule-reconciliation.json',report,0o644)
    print('FULL RECOUNT: SAME DISCOVERY AND CONTROL MOLECULES VERIFIED',len(blocks),totals['reads'],flush=True)


if __name__ == '__main__': main()
