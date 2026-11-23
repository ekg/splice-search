"""Small offline regression tests: distinguish reference windows from measured ligands."""
import csv
import subprocess
import sys
import tempfile
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
from check_junction_reference import queries, closest_parent


class TestJunction(unittest.TestCase):
    def test_windows_and_tryptic_boundaries(self):
        seq = 'A' * 12 + 'RGMG' + 'S' * 12
        vals = [(kind, seq[a:b]) for kind, a, b in queries(seq, 12, 16)]
        windows = [p for kind, p in vals if kind == 'class_I_length_window']
        self.assertEqual(Counter(map(len, windows)), {8: 11, 9: 12, 10: 13, 11: 14})
        self.assertTrue(all(set(p) & set('RGM') for p in windows))
        self.assertEqual([p for kind, p in vals if kind == 'predicted_tryptic'],
                         ['A' * 12 + 'R', 'GMG' + 'S' * 12])
        self.assertEqual(closest_parent('AAAR', ('QAAAP', 'GGGG')), (1, 'FGFR3', 2))

    def test_committed_reference_screen(self):
        with (ROOT / 'data/derived/cdc_001_reference_junction.tsv').open() as fh:
            rows = list(csv.DictReader(fh, delimiter='\t'))
        windows = [r for r in rows if r['query_kind'] == 'class_I_length_window']
        self.assertEqual(len(windows), len({r['peptide'] for r in windows}))
        self.assertEqual(len(windows), 50)
        self.assertTrue(all(int(r['n_exact_gene_ids']) == 0 for r in windows))
        self.assertEqual(sum(int(r['min_parent_substitutions']) == 1 for r in windows), 8)
        motif, = (r for r in rows if r['query_kind'] == 'junction_motif')
        self.assertEqual((motif['peptide'], motif['n_exact_gene_ids']), ('RGMG', '65'))

    def test_cli_agrees_and_unknown_allele_is_not_a_negative_call(self):
        with tempfile.TemporaryDirectory() as d:
            path = Path(d)
            (path / 'ex.fa').write_text('>observed\n' + 'A' * 14 + 'RGMG' + 'S' * 14 + '\n')
            result = subprocess.run([sys.executable, str(ROOT / 'scripts/junction_neoantigen_candidates.py'),
                                     '--fasta', 'ex.fa', '--record', 'observed', '--insertion', 'RGMG',
                                     '--alleles', 'C*04:01', '--out', 'test'], cwd=d, text=True,
                                    check=True, capture_output=True)
            self.assertIn('no anchor heuristic', result.stderr)
            with (path / 'test.tsv').open() as fh:
                table = csv.DictReader(fh, delimiter='\t')
                self.assertNotIn('anchor_C*04:01', table.fieldnames)
                rows = list(table)
            self.assertEqual(Counter(int(r['length']) for r in rows), {8: 11, 9: 12, 10: 13, 11: 14})
            self.assertEqual(sum(r['length'] == '9' and r['n_insertion'] == '4' for r in rows), 6)


if __name__ == '__main__':
    unittest.main()
