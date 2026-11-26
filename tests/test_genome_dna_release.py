"""Acceptance tests on the internal aggregate release; no access to specimen reads is required."""
from collections import Counter, defaultdict
import csv
import hashlib
import json
from pathlib import Path
import unittest

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'data' / 'derived'
CORE = 'dna_syng_genome_'
TOP = 'paired_DNA_supported'
CLOSE = 'split_supported_pair_geometry_not_testable'


def js(name):
    return json.loads((DATA / (CORE + name + '.json')).read_bytes())


def tab(name):
    with (DATA / (CORE + name + '.tsv')).open(newline='') as stream:
        return list(csv.DictReader(stream, delimiter='\t'))


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


class CompletedGenomeAudit(unittest.TestCase):
    def test_manifest_and_provenance(self):
        release = js('release')
        self.assertEqual(release['audited_genome_sha256'], '66889db04685d3bfb94080b560b2ef9caf7956d4cf93faf59e92216101a6ec38')
        for filename, digest in release['release_files'].items():
            self.assertEqual(Path(filename).name, filename)
            self.assertEqual(sha(DATA / filename), digest, filename)
        pins = js('support')['source_sha256']
        self.assertEqual(release['audited_genome_sha256'], pins['audited_genome'])
        self.assertEqual(pins['configuration'], js('nominations')['sources_sha256']['audit_config'])
        self.assertEqual(pins['supported_tsv'], release['host_source_event_tsv_sha256'])
        self.assertEqual(js('rna_config')['per_event_export_sha256'], pins['supported_tsv'])
        self.assertEqual(js('depth_context_config')['audit'], pins['audited_genome'])
        self.assertEqual(release['model_rows'], 741)
        self.assertEqual(release['breakend_rows'], 1482)

    def test_complete_partition_and_table_semantics(self):
        core = js('support'); nom = js('nominations'); counts = core['mutually_exclusive_primary_tiers']
        self.assertEqual(sum(counts.values()), nom['strict_primary_axis_exact_splits'])
        self.assertEqual(counts, {TOP:672, CLOSE:69, 'ambiguous_or_ordinary_reference':539,
                                  'local_PBMC_support':32, 'limited_normal_opportunity':6, 'unresolved_graph_nomination':105})
        rows = tab('events'); self.assertEqual(len(rows), len({r['id'] for r in rows}))
        self.assertEqual(Counter(r['tier'] for r in rows), {TOP:672, CLOSE:69})
        self.assertEqual(Counter(r['gene_context'] for r in rows),
                         {'neither_end_in_transcript':219,'one_end_in_transcript':294,'same_gene_only':29,
                          'different_labels_without_5to3_pair':83,'at_least_one_distinct_5to3_pair':116})
        for v in rows:
            self.assertRegex(v['id'], r'^D[0-9a-f]{22}$')
            self.assertEqual((v['GRCh38_40nt_flank1_occurrences'], v['GRCh38_40nt_flank2_occurrences']), ('1','1'))
            self.assertEqual((v['four_assembly_short_junction_word_occurrences'], v['four_assembly_long_junction_word_occurrences']), ('0','0'))
            self.assertTrue(all(v[k]=='0' for k in ('graph_templates_N','HQ_split_N','HQ_exact_word_N','distinct_local_union_N',
                                                    'Q20_short_word_all_MQ_N','Q20_long_word_all_MQ_N')))
            self.assertGreaterEqual(min(int(v['PBMC_min_depth_end1']),int(v['PBMC_min_depth_end2'])),20)
            near = v['end1_chr']==v['end2_chr'] and abs(int(v['end1_cut0'])-int(v['end2_cut0']))<2000
            self.assertEqual(near, v['tier']==CLOSE)
            pair_keys = ('HQ_geometry_pairs_T','HQ_geometry_pairs_N','split_and_pair_T','pair_and_exact_T','all_three_T')
            self.assertEqual([v[k]=='NA' for k in pair_keys], [near]*len(pair_keys))
            union = int(v['HQ_split_T'])+int(v['HQ_exact_word_T'])-int(v['split_and_exact_T'])
            if not near:
                self.assertGreaterEqual(int(v['HQ_geometry_pairs_T']), 2)
                union += int(v['HQ_geometry_pairs_T'])-int(v['split_and_pair_T'])-int(v['pair_and_exact_T'])+int(v['all_three_T'])
            self.assertEqual(union, int(v['distinct_local_union_T']))
        ctrl, = [r for r in rows if r['id']=='Dfce94d15576e40af1d33dc']
        self.assertEqual([int(ctrl[k]) for k in ('graph_templates_T','HQ_split_T','HQ_geometry_pairs_T','HQ_exact_word_T','distinct_local_union_T')], [5,16,12,10,19])

    def test_post_freeze_annotations_do_not_select_DNA_events(self):
        events = {v['id']:v for v in tab('events')}; ends = tab('breakends'); rna = tab('rna')
        self.assertEqual({(b['id'],b['end']) for b in ends}, {(e,i) for e in events for i in ('1','2')})
        self.assertEqual(len(ends), 1482)
        for b in ends:
            e=events[b['id']]; i=b['end']; self.assertEqual((b['chr'],b['cut0'],b['retained_side']), tuple(e[f'end{i}_{x}'] for x in ('chr','cut0','retained')))
            for role in 'TN':
                context = 'not_assessable' if b[role+'_evaluable']=='False' else ('narrow_peak' if b[role+'_narrow_peak']=='True' else 'not_flagged')
                self.assertEqual(e[f'{role}_end{i}_depth_context'], context)
        flagged = {e for e,r in events.items() if 'narrow_peak' in (r['T_end1_depth_context'],r['T_end2_depth_context'])}
        self.assertEqual(len(flagged),220); self.assertEqual(sum(r['touches_premeasured_chr18_peak']=='True' for r in events.values()),127)
        libs=defaultdict(set); compatible=defaultdict(set)
        for v in rna:
            e = v['event']; self.assertIn(e,events); self.assertNotEqual(v['library'],'BG_L2'); compatible[e].add(v['library'])
            self.assertTrue('True' in (v['direct_coupled_DNA_cuts_zero_insert'],v['both_arms_same_parental_transcript_spans']))
            if v['literal_with_reported_split_and_no_checked_ordinary_word']=='True':
                self.assertEqual((v['literal_consensus_31plus32'], v['four_assembly_genomic_word_occurrences'], v['GENCODE_v37_pc_transcript_word_entries']), ('True','0','0'))
                self.assertGreater(max(int(v['split_field1']),int(v['split_field2'])),0)
                libs[e].add(v['library'])
        self.assertEqual((len(compatible),len(libs),sum(len(v)>=2 for v in libs.values())),(19,18,13))
        for e,v in events.items():
            self.assertEqual(v['RNA_compatible_libraries'], ','.join(sorted(compatible.get(e,()))) or '.')
            self.assertEqual(v['RNA_literal_split_libraries'], ','.join(sorted(libs.get(e,()))) or '.')
