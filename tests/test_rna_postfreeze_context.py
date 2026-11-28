"""Geometric context, not just shared gene symbols, on generated data only."""
import importlib.util
from pathlib import Path
import sys
import tempfile
import unittest
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'scripts/rna_census'))
from heldout_inputs import j,sha
from qualify_dna_context import geometry

class DNAMatching(unittest.TestCase):
    def test_unique_coupled_pair_insert_orientation_and_single_transcript_per_arm(self):
        self.assertTrue(geometry())

    def test_full_graph_receipt_is_a_per_observation_partition(self):
        d=ROOT/'data/derived';a=j(d/'rna_syng_full_graph_reconciliation.json');g=j(d/'rna_syng_full_graph_observations.json');self.assertEqual(a['full_graph_observations_sha256'],sha(d/'rna_syng_full_graph_observations.json'));self.assertEqual(a['counts'],g['counts']);self.assertEqual(sum(a['local_observation_status_not_model_counts'].values()),g['counts']['graph_edges']);self.assertEqual(sum(a['molecule_graph_flow'].values()),g['counts']['paths']);self.assertGreater(g['counts']['graph_edges'],g['counts']['nominated_ZMW'])

@unittest.skipUnless(importlib.util.find_spec('mappy'),'RNA host analysis methods require mappy')
class RNALabels(unittest.TestCase):
    def test_do_not_create_new_gene_pairs_from_uncoupled_model_shifts(self):
        from describe_rna import annotate_points,labels
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'example.gff';p.write_text(''.join(f'{c}\ttest\texon\t{x}\t{x}\t.\t{s}\t.\tgene={g}\n' for c,x,s,g in [('a',10,'+','A'),('b',21,'+','B'),('a',11,'+','C'),('b',22,'+','D'),('a',10,'-','E'),('b',21,'-','F')]))
            db=annotate_points(p,{'a':{9,10},'b':{20,21}});x=labels([['a','+',10,'b','+',20,''],['a','+',11,'b','+',21,'']],db)
            self.assertEqual(x['unique_exonic_sense_pair_all_cuts'],'.');self.assertEqual(set(x['possible_exonic_sense_pairs'].split(';')),{'A->B','F->E','C->D'});self.assertEqual(x['geometry'],'trans')

if __name__=='__main__':unittest.main()
