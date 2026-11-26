#!/usr/bin/env python3
"""Bind the three accepted aggregate results by model ID. No read, alignment or sequence inputs.

Run on the analysis host after finalize.py, rna_after_audit.py and sv_depth_context.py.
Use the explicit release_files allowlist, never a glob over host-private, for a repository export.
"""
from collections import Counter, defaultdict
import csv
import io
import os
from pathlib import Path
import statistics

from preflight import H, J, O, put, st
from finalize import SUPPORTED, write_text

# Host aggregate -> internal repository filename. The large audit, its per-group seals and all
# individual-normal/background models stay on the host. None of the tabular exports has sequences.
RELEASE_FILES = {
    'event-table.tsv': 'dna_syng_genome_events.tsv',
    'audit-configuration.json': 'dna_syng_genome_audit_config.json',
    'final-support-summary.json': 'dna_syng_genome_support.json',
    'all-breakend-context-config.json': 'dna_syng_genome_depth_context_config.json',
    'supported-depth-context.json': 'dna_syng_genome_depth_context.json',
    'supported-breakend-context.tsv': 'dna_syng_genome_breakends.tsv',
    'rna-after-audit-config.json': 'dna_syng_genome_rna_config.json',
    'deposited-compatible-RNA.json': 'dna_syng_genome_rna.json',
    'deposited-compatible-RNA.tsv': 'dna_syng_genome_rna.tsv',
}
PAIR_FIELDS = ('HQ_geometry_pairs_T', 'HQ_geometry_pairs_N', 'split_and_pair_T', 'pair_and_exact_T', 'all_three_T')


def read_tsv(p):
    with p.open(newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def boolean(s):
    assert s in ('True', 'False'), repr(s)
    return s == 'True'


def opportunity(z):
    if not z['evaluable']:
        assert not z['narrow_peak']
        return 'not_assessable'
    return 'narrow_peak' if z['narrow_peak'] else 'not_flagged'


def check_sets(v):
    # Seven disjoint Venn cells of the high-MQ local split/pair/exact template-name sets.
    a,b,c,ab,ac,bc,abc = [int(v[k]) for k in ('HQ_split_T', 'HQ_geometry_pairs_T', 'HQ_exact_word_T',
                                               'split_and_pair_T', 'split_and_exact_T', 'pair_and_exact_T', 'all_three_T')]
    cells = [abc, ab-abc, ac-abc, bc-abc, a-ab-ac+abc, b-ab-bc+abc, c-ac-bc+abc]
    assert min(cells) >= 0 and sum(cells) == int(v['distinct_local_union_T'])
    assert 1 <= int(v['graph_and_HQ_split_T']) <= min(a, int(v['graph_templates_T']), int(v['graph_and_local_union_T']))
    assert int(v['graph_and_local_union_T']) <= min(int(v['graph_templates_T']), sum(cells))


def rna_support(events, summary, config):
    src = summary['available_retained_tables']
    assert src == config['RNA_tables'] and summary['unavailable'] == ['BG_L2']
    hits = defaultdict(lambda: defaultdict(set)); seen = set(); sigs = defaultdict(set)
    for row in read_tsv(O/'deposited-compatible-RNA.tsv'):
        eid, lib, n = row['event'], row['library'], int(row['row'])
        assert (eid, lib, n) not in seen and 1 <= n <= src[lib]['retained_rows']
        seen.add((eid, lib, n)); assert row['tier'] == events[eid]['tier']
        transcript = boolean(row['both_arms_same_parental_transcript_spans'])
        direct = boolean(row['direct_coupled_DNA_cuts_zero_insert'])
        assert transcript or direct
        hits[eid]['compatible_libraries'].add(lib)
        lit = boolean(row['literal_consensus_31plus32'])
        if lit:
            hits[eid]['literal_libraries'].add(lib)
        else:
            assert row['four_assembly_genomic_word_occurrences'] == row['GENCODE_v37_pc_transcript_word_entries'] == 'NA'
        counts = [int(row[k]) for k in ('split_field1','split_field2','discordant_mates')]
        assert min(counts) >= 0
        strict = lit and any(counts[:2]) and int(row['four_assembly_genomic_word_occurrences']) == 0 and int(row['GENCODE_v37_pc_transcript_word_entries']) == 0
        assert strict == boolean(row['literal_with_reported_split_and_no_checked_ordinary_word'])
        if strict:
            hits[eid]['literal_split_no_ordinary_word_libraries'].add(lib)
            if transcript: hits[eid]['strict_routes'].add('transcript_spans')
            if direct: hits[eid]['strict_routes'].add('direct_cuts')
        sig = tuple(row[k] for k in ('gene1', 'gene2', 'bp1', 'bp2', 'strand1', 'strand2'))
        sigs[sig].add(eid)
    assert len(hits) == summary['DNA_models_with_transcript_consistent_or_direct_RNA']
    assert set(hits) == set(summary['events']) and len(sigs) == summary['unique_compatible_RNA_signatures']
    assert sum(len(ids)>1 for ids in sigs.values()) == summary['compatible_RNA_signatures_assigned_to_multiple_supported_DNA']
    for eid, d in hits.items():
        for k in ('compatible_libraries', 'literal_libraries', 'literal_split_no_ordinary_word_libraries'):
            assert sorted(d[k]) == summary['events'][eid][k]
    return hits


def depth_receipts(summary, events):
    directory = H/'supported-depth-context-v1'; unit = {}; data = defaultdict(dict)
    for chrom, roles in summary['all_groups_sha256'].items():
        assert set(roles) == {'T','N'}
        for role, digest in roles.items():
            p = directory/f'{chrom}-{role}.json'; assert st.sha(p) == digest
            j = J(p); assert (j['bind'],j['role'],j['chr']) == (summary['cfg'],role,chrom)
            unit[chrom,role] = j['ends']
    for b in read_tsv(O/'supported-breakend-context.tsv'):
        eid, i = b['id'], int(b['end']); assert i in (1,2) and i not in data[eid]
        e = events[eid]; c,p,s = e[f'end{i}']
        assert b['tier'] == e['tier'] and b['class'] == e['class'][0]
        assert c == 'GRCh38#0#'+b['chr'] and p == int(b['cut0']) and s == b['retained_side']
        item = {'previous_peak':boolean(b['inside_previously_measured_chr18_peak'])}
        for role in 'TN':
            z = unit[b['chr'],role][f'{p}:{s}']; old = e['local_Q20'][role]['depth_20bp_by_end'][i-1]
            assert z['core_min'] == old['min'] and abs(z['core_mean']-old['mean']) < 0.011
            assert z['core_median'] == float(b[role+'_core_median'])
            assert z['evaluable'] == boolean(b[role+'_evaluable']) and z['narrow_peak'] == boolean(b[role+'_narrow_peak'])
            item[role] = opportunity(z)
        data[eid][i] = item
    assert set(data) == set(events) and all(set(ends) == {1,2} for ends in data.values())
    return data


def gene_context(e):
    a,b = set(e['genes1']),set(e['genes2'])
    if e['sense_compatible_pairs']: return 'at_least_one_distinct_5to3_pair'
    if not a and not b: return 'neither_end_in_transcript'
    if not a or not b: return 'one_end_in_transcript'
    return 'same_gene_only' if len(a|b) == 1 else 'different_labels_without_5to3_pair'


def main():
    os.umask(0o077); assert __debug__ and st.gate()
    core = J(O/'final-support-summary.json'); pins = core['source_sha256']; audit = J(O/'audited-genome.json')
    depth = J(O/'supported-depth-context.json'); rna = J(O/'deposited-compatible-RNA.json')
    rc = J(O/'rna-after-audit-config.json'); dc = J(O/'all-breakend-context-config.json')
    assert pins['audited_genome'] == rc['DNA_audit_sha256'] == dc['audit'] == st.sha(O/'audited-genome.json')
    assert pins['configuration'] == audit['configuration'] == st.sha(O/'audit-configuration.json')
    assert pins['supported_tsv'] == rc['per_event_export_sha256'] == st.sha(O/'supported-junctions.tsv')
    assert depth['cfg'] == st.sha(O/'all-breakend-context-config.json') and depth['tsv_sha256'] == st.sha(O/'supported-breakend-context.tsv')
    assert rna['source_config_sha256'] == st.sha(O/'rna-after-audit-config.json') and rna['compatible_RNA_TSV_sha256'] == st.sha(O/'deposited-compatible-RNA.tsv')
    for filename, pin in [('finalize.py',pins['exporter']), ('rna_after_audit.py',rc['code_sha256']), ('sv_depth_context.py',dc['source'])]:
        assert st.sha(Path(__file__).with_name(filename)) == pin
    events = {e['id']:e for e in audit['supported_events']}; assert len(events) == len(audit['supported_events'])
    ctx = depth_receipts(depth, events); evidence = rna_support(events, rna, rc)
    out = io.StringIO(); writer = None; seen = set(); annotation = defaultdict(Counter); by_tier = defaultdict(list)
    for v in read_tsv(O/'supported-junctions.tsv'):
        eid = v['id']; assert eid not in seen; seen.add(eid); e = events[eid]; tier = e['tier']
        check_sets(v); assert tier == v['tier'] and e['class'] == [v['signature']]
        a,b = e['end1'],e['end2']; testable = a[0] != b[0] or abs(b[1]-a[1]) >= 2000
        assert testable == (tier == SUPPORTED[0])
        if testable: assert int(v['HQ_geometry_pairs_T']) >= 2
        else:
            assert all(v[k]=='0' for k in PAIR_FIELDS)
            for k in PAIR_FIELDS: v[k] = 'NA'   # the frozen test cannot count a pair here; not a biological zero
        assert v['graph_templates_N'] == v['HQ_split_N'] == v['HQ_exact_word_N'] == v['distinct_local_union_N'] == '0'
        assert min(int(v['PBMC_min_depth_end1']),int(v['PBMC_min_depth_end2'])) >= 20
        assert all(e['checks'][k] for k in ('placed_GRCh38_flanks','no_four_set_join','normal_min20_each','no_local_PBMC_evidence','tumour_word_multiple_starts_sequences','tumour_HQ_splits_intersect_graph'))
        v['pair_test'] = 'applicable' if testable else 'not_applicable_lt2kb'
        v['gene_context'] = gene_context(e); annotation[tier][v['gene_context']]+=1
        for i in (1,2):
            v[f'GRCh38_40nt_flank{i}_occurrences'] = e['literal_counts']['flanks'][i-1]['GRCh38#0']
            for role in 'TN': v[f'{role}_end{i}_depth_context'] = ctx[eid][i][role]
        for kind, matches in zip(('short','long'),e['literal_counts']['join']):
            v[f'four_assembly_{kind}_junction_word_occurrences'] = sum(matches.values())
        v['touches_premeasured_chr18_peak'] = any(h['previous_peak'] for h in ctx[eid].values())
        hits = evidence.get(eid,{})
        for k, col in [('compatible_libraries','RNA_compatible_libraries'), ('literal_split_no_ordinary_word_libraries','RNA_literal_split_libraries'), ('strict_routes','RNA_literal_split_routes')]:
            v[col] = ','.join(sorted(hits.get(k,()))) or '.'
        if writer is None:
            writer = csv.DictWriter(out,fieldnames=list(v),delimiter='\t',lineterminator='\n'); writer.writeheader()
        writer.writerow(v); by_tier[tier].append(v)
    assert seen == set(events) and dict(annotation) == core['gene_context_by_supported_tier']
    margins = {}
    for tier, rows in by_tier.items():
        assert len(rows) == core['mutually_exclusive_primary_tiers'][tier] == depth['tier_counts_context'][tier]['models']
        measures = ['graph_templates_T','HQ_split_T','distinct_local_union_T','weaker_PBMC_min_depth']
        if tier == SUPPORTED[0]: measures.append('HQ_geometry_pairs_T')
        margins[tier] = {}
        for k in measures:
            vs = [min(int(v['PBMC_min_depth_end1']),int(v['PBMC_min_depth_end2'])) if k == 'weaker_PBMC_min_depth' else int(v[k]) for v in rows]
            margins[tier][k] = {'min':min(vs),'median':statistics.median(vs),'max':max(vs)}
    write_text(O/'event-table.tsv',out.getvalue())
    manifest = {'scope':'April tumour/PBMC WGS model table, internal aggregate only. Pair fields are NA when geometry is inapplicable. Depth and RNA annotations are post-freeze; neither changes the DNA tier.',
                'model_rows':len(events), 'breakend_rows':2*len(events), 'strict_nominees':core['strict_nominees'],
                'release_files':{dest:st.sha(O/src) for src,dest in RELEASE_FILES.items()},
                'host_source_event_tsv_sha256':pins['supported_tsv'], 'audited_genome_sha256':pins['audited_genome'],
                'support_margins':margins, 'release_script_sha256':st.sha(__file__)}
    put(O/'release.json',manifest,0o644)
    print('VERIFIED FINAL RELEASE:',len(seen),'event rows;',len(ctx)*2,'breakend rows;',len(evidence),'models with compatible deposited RNA rows',flush=True)


if __name__ == '__main__':
    main()
