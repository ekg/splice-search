"""The private-project aggregate release is verifiable without the AGC or specimen files."""
import csv
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import unittest

DATA = Path(__file__).resolve().parents[1] / 'data/derived'
PREFIX = 'dna_syng_full_panel_'


def doc(name):
    return json.loads((DATA / name).read_bytes())


def digest(name):
    return sha256((DATA / name).read_bytes()).hexdigest()


class FullPanelArtifacts(unittest.TestCase):
    def test_release_bindings(self):
        summary = doc(PREFIX + 'context.json')
        acceptance = doc(PREFIX + 'acceptance.json')
        run = doc(PREFIX + 'run.json')
        launch = doc(PREFIX + 'launch.json')
        self.assertEqual(summary['release_sha256'], digest(PREFIX + 'context.tsv'))
        self.assertEqual(acceptance['context_table_sha256'], summary['release_sha256'])
        self.assertEqual(acceptance['context_summary_sha256'], digest(PREFIX + 'context.json'))
        self.assertEqual(acceptance['full_run_sha256'], digest(PREFIX + 'run.json'))
        self.assertEqual(acceptance['original_supported_table_sha256'], digest('dna_syng_genome_events.tsv'))
        self.assertEqual(summary['preflight_sha256'], digest(PREFIX + 'launch.json'))
        self.assertEqual(summary['four_set_parity_sha256'], digest(PREFIX + 'four_set_parity.json'))
        self.assertEqual(summary['full_complete_sha256'], run['native_complete_sha256'])
        self.assertEqual(summary['whole_panel_sha256']['models'], launch['models_sha256'])
        self.assertEqual(summary['whole_panel_sha256']['executable'], run['executable_sha256'])
        self.assertEqual(summary['whole_panel_sha256']['agc'], run['source_archive_sha256'])
        self.assertEqual((summary['sets'], summary['paths'], summary['bases']), (466, 38790, 1403221029691))

    def test_frozen_rows_widths_and_strata(self):
        with (DATA / (PREFIX + 'context.tsv')).open() as stream:
            table = list(csv.DictReader(stream, delimiter='\t'))
        with (DATA / 'dna_syng_genome_events.tsv').open() as stream:
            supported = {r['id']: r['tier'] for r in csv.DictReader(stream, delimiter='\t')}
        cols = 'id original_DNA_stratum four_short_word four_long_word full_short_word full_long_word full_sets_short_word full_sets_long_word full_join40_placements full_join96_placements four_placement_status full_placement_status full_unique_anchor_sets full_only_ambiguous_sets'.split()
        order = ''.join(r['id'] + '\n' for r in table).encode()
        self.assertEqual(sha256(order).hexdigest(), doc('dna_syng_genome_audit_config.json')['order_sha256'])
        self.assertEqual((len(table), len({r['id'] for r in table}), len(supported)), (1423, 1423, 741))
        outcomes = Counter()
        for r in table:
            self.assertEqual(list(r), cols)
            self.assertRegex(r['id'], r'^D[0-9a-f]{22}$')
            self.assertEqual(r['original_DNA_stratum'], supported.get(r['id'], 'other_audited'))
            short, long, j40, j96 = (int(r[k]) for k in ('full_short_word', 'full_long_word', 'full_join40_placements', 'full_join96_placements'))
            self.assertTrue(short >= long >= j40 >= j96 >= 0)
            u, a = int(r['full_unique_anchor_sets']), int(r['full_only_ambiguous_sets'])
            self.assertEqual(r['full_placement_status'], 'verified_same_path_join' if u else 'ambiguous_locus' if a else 'no_verified_join')
            self.assertEqual(bool(j40), bool(u or a))
            if r['id'] in supported:
                self.assertEqual(short, 0)
            outcomes['unique' if u else 'ambiguous' if a else 'word_only' if short else 'neither_word'] += 1
        self.assertEqual(outcomes, dict(unique=13, ambiguous=315, word_only=63, neither_word=1032))

    def test_positive_witness_receipt_covers_every_claimed_set(self):
        receipt = doc(PREFIX + 'witness_check.json')
        self.assertEqual(receipt['acceptance_sha256'], digest(PREFIX + 'acceptance.json'))
        self.assertEqual(receipt['full_complete_sha256'], doc(PREFIX + 'context.json')['full_complete_sha256'])
        with (DATA / (PREFIX + 'context.tsv')).open() as stream:
            sizes = [int(r['full_unique_anchor_sets']) for r in csv.DictReader(stream, delimiter='\t')]
        self.assertEqual(receipt['verified_models'], sum(n > 0 for n in sizes))
        self.assertEqual(receipt['verified_model_set_pairs'], sum(sizes))
        self.assertEqual(sum(receipt['widths_used'].values()), sum(sizes))
        self.assertNotIn('rows', receipt)  # actual target paths and intervals stay on the host
