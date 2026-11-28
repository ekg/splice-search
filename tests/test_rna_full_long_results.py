"""Long RNA checkpoint checks on aggregate-only files; no access to source molecules required."""
import hashlib
import json
from pathlib import Path
import unittest

DATA = Path(__file__).resolve().parents[1]/'data/derived'


def path(name): return DATA/f'rna_syng_full_{name}.json'
def get(name): return json.loads(path(name).read_bytes())
def digest(name): return hashlib.sha256(path(name).read_bytes()).hexdigest()
def bit_count(cells, bit): return sum(v for k,v in cells.items() if k[bit] == '1')


class LongRNA(unittest.TestCase):
    def test_discovery_to_recount_chain(self):
        q = get('splice_observations'); g = get('graph_observations'); c = get('collected'); f = get('freeze'); r = get('recount'); v = get('frozen_ledger_reconciliation')
        self.assertEqual(q['source'], digest('inputs'))
        for axis in q['axes'].values():
            self.assertEqual((axis['paths'], axis['bases']), (c['counts']['inputs'], c['counts']['bases']))
            self.assertEqual(axis['heldout_reproduced'],151154)
        self.assertEqual(c['configuration'], digest('collection_config'))
        self.assertEqual(get('collection_config')['inputs']['full-splice-observations'],digest('splice_observations'))
        self.assertEqual(sum(c['graph_observation_status'].values()),g['counts']['graph_edges'])
        self.assertTrue(c['all_heldout_rescue_rows_reproduced'])
        self.assertEqual(f['binding'], digest('freeze_config'))
        self.assertEqual(get('freeze_config')['sources']['full-collected'],digest('collected'))
        self.assertEqual(r['frozen_RNA_sha256'],digest('freeze'))
        self.assertEqual(v['freeze_receipt_sha256'],digest('freeze'))
        self.assertEqual(v['disjoint_dispositions'],f['model_disposition'])
        self.assertEqual(sum(f['model_disposition'].values()), f['all_local_models'])
        self.assertEqual(sum(v['recurrent_physical_split_distinct_ZMW_histogram'].values()), f['model_disposition']['recurrent_physical_split'])

    def test_count_units_and_control_sets(self):
        x=get('set_intersections'); d=get('description'); m=get('molecule_reconciliation'); r=get('recount'); k=m['known_control']
        self.assertEqual(x['inputs'],{u:digest(v) for u,v in [('full-RNA-recount','recount'),('full-RNA-description','description'),('full-RNA-molecule-reconciliation','molecule_reconciliation')]})
        self.assertEqual(m['recount_sha256'],d['binding']['recount']);self.assertEqual(m['paths'],r['molecules_scanned'])
        c=x['within_all_exact_family_molecules_bits_originating_any_family_and_carrying_any_model_specific_bridge'];self.assertEqual(sum(c.values()),m['distinct_ZMW_with_any_countable_bridge']);self.assertEqual(bit_count(c,0),m['distinct_ZMW_originating_these_pairs']);self.assertEqual(bit_count(c,1),m['distinct_ZMW_with_any_specific_bridge']);self.assertGreater(c['01'],0);self.assertGreater(c['10'],0)
        t=x['control_bits_exact_short_exact112_three_stored_any_stored'];self.assertEqual([bit_count(t,i) for i in range(4)],[k['short_family_union_ZMW'],k['full_112nt'],k['three_at_expected_orientation_and_spacing'],k['any_stored_tile']]);self.assertEqual(t['1111'],434);self.assertEqual(k['short_without_full112'],16);self.assertTrue(k['original_and_recount_control_IDs_and_tile_labels_identical'])
        f=x['recurrent_physical_bits_diverse_screened_complete_sequences_single_oriented_exonic_pair_scoreable_stored_tile'];self.assertEqual(sum(f.values()),d['RNA_disposition']['recurrent_physical_split']);self.assertEqual([bit_count(f,i) for i in range(3)],[d['recurrent_physical_with_at_least_two_distinct_full_length_sequences'],d['recurrent_physical_with_one_unambiguous_exonic_sense_gene_pair_across_all_cuts'],d['recurrent_physical_with_an_assessable_balanced_stored_63mer']]);self.assertEqual(r['models_with_scoreable_stored_tile']+x['models_with_exact_assay_but_no_scoreable_stored_tag'],r['models_with_specific_observed_bridge'])


if __name__=='__main__':unittest.main()
