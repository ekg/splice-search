"""Synthetic checks for held-out RNA selection and splice-aware anchor geometry."""
import importlib.util
from pathlib import Path
import random
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'scripts/rna_census'))
from heldout_inputs import bucket, j, sha


class HeldoutSelection(unittest.TestCase):
    def test_aggregate_chain_and_full_denominator(self):
        data = Path(__file__).resolve().parents[1]/'data/derived'
        path = lambda tag:data/('rna_syng_'+tag+'.json')
        q = j(path('b01_rescue')); a = j(path('b01_acceptance')); full = j(path('full_inputs'))
        self.assertEqual(q['method_sha256'],sha(path('b01_method')))
        self.assertEqual(q['observations_sha256'],sha(path('b01_observations')))
        self.assertEqual(q['fixture_sha256'],sha(path('b01_fixture')))
        self.assertEqual(a['rescue_sha256'],sha(path('b01_rescue')))
        self.assertEqual(a['original_sample_molecules'],q['bucket_1_molecules'])
        for b in q['observations']['shorter_mapped_arm_bins'].values():
            self.assertEqual(b['graph_compatible']+b['additional_checked_pairs'],b['graph_or_checked_rescue'])
            self.assertLessEqual(b['graph_or_checked_rescue'],b['mapper_pairs'])
        self.assertEqual(full['config'],sha(path('full_splice_launch')))
        self.assertTrue(full['zero_duplicate_movie_holes'])
        self.assertEqual((full['paths'],full['bases'],full['chunk_count']),(15112246,16625394756,101))

    def test_bucket_excludes_pilot_and_is_stable_per_movie_hole(self):
        ids=[f'synthetic/{i}' for i in range(2000)]
        first={i for i in ids if bucket(i)==0};second={i for i in ids if bucket(i)==1}
        self.assertTrue(first and second);self.assertFalse(first & second)
        self.assertEqual(second,{i for i in reversed(ids) if bucket(i)==1})


@unittest.skipUnless(importlib.util.find_spec('mappy'), 'splice-aware RNA test requires mappy')
class RNAAnchors(unittest.TestCase):
    def test_reverse_splice_never_uses_an_anchor_across_an_intron(self):
        from rescue import anchor, blocks, rc
        from census_splice_compare import Aln
        rng=random.Random(327);ref=''.join(rng.choices('ACGT',k=1000))
        class G:
            def get(self,c,a,b):return ref[a:b]
        a=Aln('p','-',0,180,100,480,60,180,180,'80M200N100M')
        read=rc(ref[100:180]+ref[380:480]);self.assertEqual(list(blocks(a)),[(100,180,100,180),(0,100,380,480)])
        for left,edge in ((True,130),(False,70)):
            q,r,s=anchor(a,read,G(),edge,left);self.assertEqual(s,read[q:q+63]);self.assertEqual(rc(s),ref[r:r+63]);self.assertTrue(r+63<=180 or r>=380)

    def test_short_and_mutated_sequence_cannot_supply_a_contiguous_exact_arm(self):
        from rescue import anchor
        from census_splice_compare import Aln
        class G:
            def get(self,c,a,b):return 'C'*(b-a)
        for n,s in [(62,'C'*62),(105,'A'*105)]:
            a=Aln('p','+',0,n,0,n,60,n,n,f'{n}M');self.assertIsNone(anchor(a,s,G(),n,True))
