"""Data-independent checks on the genome-wide SV census (no WGS or reference required)."""
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts' / 'dna_census'))
import audit_all
import opportunity
from test_reduction import exercise


class GenomeDNASV(unittest.TestCase):
    def test_joint_evidence_units_across_shards(self):
        with tempfile.TemporaryDirectory() as d:
            exercise(Path(d))

    def test_same_bases_not_smaller_breadth(self):
        width = opportunity.WIDTH
        t = [(1, 20), (width-5, width+10)]
        n = [(20, 45), (width-3, width+3), (width+9, width+21)]
        self.assertEqual(opportunity.intersection(iter(t), iter(n), width+32), [3, 4])

    def test_pair_geometry_is_not_a_negative_when_inapplicable(self):
        ref = {'flanks': [{'GRCh38#0': 1}]*2, 'join': [{}, {}]}
        q = {'N': {'depth_20bp_by_end': [{'width': 20, 'min': 50}]*2,
                   'q20_exact_templates': [0, 0]},
             'T': {key: [3, 2] for key in ('q20_exact_templates', 'distinct_starts', 'distinct_mate_sequences')}}
        g = {'T': {'HQ_SA_split_templates': 3, 'graph_and_SA': 1, 'two_observed_mates_supporting_geometry': 0},
             'N': {'local_union_unique_templates': 0}}
        self.assertEqual(audit_all.classify(ref, q, g, True)[0], 'unresolved_graph_nomination')
        self.assertEqual(audit_all.classify(ref, q, g, False)[0], 'split_supported_pair_geometry_not_testable')
        q['N']['depth_20bp_by_end'][1] = {'width': 20, 'min': 0}
        self.assertEqual(audit_all.classify(ref, q, g, False)[0], 'limited_normal_opportunity')
