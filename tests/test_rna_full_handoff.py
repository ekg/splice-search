"""Aggregate integrity + synthetic invariants. Never load host molecule files in project tests."""
import importlib.util
from pathlib import Path
import random
import sys
import unittest

ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'scripts/rna_census'))
from heldout_inputs import j,sha

class FullHandoff(unittest.TestCase):
    def test_chains_and_overlaps_not_counts_in_different_units(self):
        p=lambda k:ROOT/'data/derived'/f'rna_syng_{k}.json'
        obs=j(p('b01_collected'));f=j(p('b01_freeze'));r=j(p('b01_recount'));h=j(p('b01_handoff'));m=j(p('b01_intersections'));start=j(p('full_continuation'))
        self.assertEqual(m['graph_parity_sha256'],sha(p('full_graph_parity')))
        cells=m['pair_totals'];self.assertEqual(sum(cells.values()),obs['counts']['mapper_physical_pairs']);self.assertEqual(cells['G_Q']+cells['not_G_Q'],obs['rescue_observations']['status_pairs']['source_checked_split_for_review']);self.assertGreater(cells['G_Q']+cells['not_G_Q'],m['molecules_with_qualified_pair'])
        self.assertEqual(obs['configuration'],sha(p('b01_collection_config')));self.assertEqual(f['binding'],sha(p('b01_freeze_config')));self.assertEqual(r['frozen_RNA_sha256'],sha(p('b01_freeze')));self.assertEqual(h['recount_sha256'],sha(p('b01_recount')))
        self.assertEqual(sum(f['model_disposition'].values()),f['all_local_models']);self.assertEqual(r['molecules_scanned'],obs['counts']['inputs']);self.assertLessEqual(r['models_with_scoreable_stored_tile'],r['models_with_specific_observed_bridge']);self.assertEqual(f['diagnostic_models'],r['models_with_specific_observed_bridge']);self.assertTrue(h['identical_set_for_112_and_short_family_in_this_bucket']);self.assertGreater(h['competing_local_context_models_containing_short_word_including_nominator'],h['directly_proposing_models_for_short_word'])
        self.assertEqual(start['qualification']['b01-RNA-recount'],sha(p('b01_recount')));self.assertEqual(start['qualification']['short-RNA-preflight'],sha(p('short_preflight')));self.assertEqual(sum(j(p('short_preflight'))['lane_counts'].values()),21)

    def test_ordinary_transcript_reconstruction_is_oriented_and_not_an_arbitrary_splice(self):
        from annotated_competitors import spelling
        class Genome:
            ix={'chr1':(12,)}
            def get(self,c,a,b):return 'TGATCGTAAGCC'[a:b]
        g=Genome();self.assertEqual(spelling(g,'chr1','+',[(0,4),(8,12)]),('TGATAGCC','emitted'));self.assertEqual(spelling(g,'chr1','-',[(0,4),(8,12)]),('GGCTATCA','emitted'));self.assertIsNone(spelling(g,'absent','+',[(0,4)])[0]);self.assertIsNone(spelling(g,'chr1','+',[(1,5),(3,8)])[0])

@unittest.skipUnless(importlib.util.find_spec('mappy'),'RNA runtime requires mappy')
class SourceWindows(unittest.TestCase):
    def test_balanced_crossing_positions_not_just_any_overlapping_63mer(self):
        from freeze_rna import balanced,extend,canon,rc
        rng=random.Random(9046)
        for ins in (0,1,12,30):
            s=''.join(rng.choices('ACGT',k=100+ins));want={canon(s[i:i+63]) for i in range(len(s)-62) if 50-i>=15 and i+63-(50+ins)>=15};self.assertEqual(balanced(s,ins),want);self.assertEqual(balanced(rc(s),ins),want);w=canon(s[19:-19]);self.assertEqual(extend(s,w),canon(s));self.assertEqual(extend(rc(s),w),canon(s));self.assertIsNone(extend(s+s,w));self.assertIsNone(extend(s[19:-19],w))

    def test_all_starts_orientation_and_palindrome_not_double_counted(self):
        from recount_rna import positions
        self.assertEqual(sorted(positions('AA','AAANTTT')),[(0,1),(1,1),(4,-1),(5,-1)]);self.assertEqual(sorted(positions('AT','ATAT')),[(0,1),(2,1)])

if __name__=='__main__':unittest.main()
