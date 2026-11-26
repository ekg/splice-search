#!/usr/bin/env python3
"""Export genome-wide opportunity, not callability or a list of germline findings."""
from collections import Counter
from preflight import J, O, put, st


def summarize(directory):
    complete = J(directory / 'complete.json')
    config = st.sha(directory / 'configuration.json')
    assert complete['config_sha256'] == config
    chroms = [f'chr{c}' for c in [*range(1, 23), 'X', 'Y']]
    assert set(complete['chromosomes']) == set(chroms)
    qcs = {r: Counter() for r in 'TN'}
    totals = {r: Counter() for r in 'TN'}
    regions = {r: Counter() for r in ('nuclear', 'autosomal')}
    for c in chroms:
        path = directory / (c + '.json')
        assert st.sha(path) == complete['chromosomes'][c]
        x = J(path)
        assert (x['config_sha256'], x['chr']) == (config, c)
        both = x['both_at_least20_same_reference_bases']
        assert both == sum(x['bins_shared_ge20']) <= x['length']
        for r in 'TN':
            qc, t = x['role_qc'][r], x['role_totals'][r]
            assert 0 <= both <= t['bases_ge20'] <= t['bases_ge8'] <= t['bases_ge1'] <= x['length']
            assert qc['indexed_records'] == sum(qc[k] for k in ('flag_excluded', 'low_or_unknown_MAPQ', 'missing_seq_or_quality', 'HQ_primary'))
            assert qc['HQ_read_bases'] == t['depth_sum'] and qc['bases_at_least20'] == t['bases_ge20']
            qcs[r].update(qc)
            totals[r].update(t)
        for scope in ('nuclear', 'autosomal') if c not in ('chrX', 'chrY') else ('nuclear',):
            regions[scope].update(bases=x['length'], both_ge20=both, chromosomes=1)
    L, b = (regions['nuclear'][k] for k in ('bases', 'both_ge20'))
    t, n = (totals[r]['bases_ge20'] for r in 'TN')
    partition = dict(both=b, tumour_only=t-b, PBMC_only=n-b, neither=L-t-n+b)
    assert min(partition.values()) >= 0 and sum(partition.values()) == L
    return {'definition': J(directory / 'configuration.json')['definition'],
            'complete_sha256': st.sha(directory / 'complete.json'), 'configuration_sha256': config,
            'territory': regions, 'at_least_20_HQ_read_bases_partition': partition,
            'role_QC_counts': qcs, 'role_depth_totals': totals,
            'interpretation': 'Native GRCh38 nuclear chromosomes including reference gaps (no mitochondrion or alt contigs). Raw aligned read-base depth, not independent fragments or sensitivity to an SV. CIGAR counts are operations; primary records with SA are records, not events.'}

if __name__ == '__main__':
    assert __debug__
    put(O / 'opportunity-summary.json', summarize(O / 'opportunity'), 0o644)
