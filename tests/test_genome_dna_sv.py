"""Data-independent checks on the genome-wide SV census (no WGS or reference required)."""
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts' / 'dna_census'))
import aligned_gaps
import audit_all
import gap_context
import nomination_summary
import opportunity
import overlap_spelling
import rna_after_audit
import sv_depth_context
from test_reduction import exercise


class GenomeDNASV(unittest.TestCase):
    def test_joint_evidence_units_across_shards(self):
        with tempfile.TemporaryDirectory() as d:
            exercise(Path(d))

    def test_nomination_annotation_is_one_partition_per_event(self):
        def at(left, right, compatible=()):
            return nomination_summary.context({'genes1':left, 'genes2':right, 'orientation_compatible_5prime_3prime_gene_pairs':compatible})
        self.assertEqual(at([], []), 'neither_end_in_transcript')
        self.assertEqual(at([], ['A']), 'one_end_in_transcript')
        self.assertEqual(at(['A'], ['A']), 'same_gene_only')
        self.assertEqual(at(['A', 'B'], ['A']), 'different_labels_without_5to3_pair')
        self.assertEqual(at(['A', 'B'], ['A'], [('B', 'A')]), 'at_least_one_distinct_5to3_pair')

    def test_coupled_cuts_and_one_transcript_per_RNA_arm(self):
        rna_after_audit.fixture()

    def test_narrow_peak_is_not_a_broad_gain_or_a_zero_opportunity_negative(self):
        sv_depth_context.fixture()

    def test_origin_context_requires_actual_reciprocal_mate(self):
        gap_context.fixture()

    def test_outer_anchor_comparison_never_joins_mates(self):
        overlap_spelling.fixture()

    def test_equivalent_alignment_gap_representations(self):
        aligned_gaps.fixture()  # motif rotations preserve the alternate sequence
        class Ref:
            d = {'chr': (5,)}
            def get(self, path, a, b): return 'AANAA'[a:b]
        r = Ref()
        self.assertEqual(aligned_gaps.normalize(r, 'chr', 4, 'I', 1, 'A'), ('chr', 3, 'I', 1, 'A'))
        self.assertEqual(aligned_gaps.key_for_words(('chr', 4, 'D', 1, '.')), (('chr', 4, 'L'), ('chr', 5, 'R'), ''))
        self.assertEqual(aligned_gaps.key_for_words(('chr', 4, 'I', 2, 'AC')), (('chr', 4, 'L'), ('chr', 4, 'R'), 'AC'))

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
