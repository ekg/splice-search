"""Offline final release checks. No specimen source data needed to reproduce the aggregate accounting."""
import csv
import hashlib
import json
from pathlib import Path
import unittest

ROOT=Path(__file__).resolve().parents[1]
D=ROOT/'data/derived'


def final(name):return D/('rna_syng_final_'+name.replace('-','_'))
def contents(name):return json.loads(final(name+'.json').read_bytes())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rows(name):
    with final(name).open() as f:return list(csv.DictReader(f,delimiter='\t'))


class FinalRNAContext(unittest.TestCase):
    def test_immutable_sources_and_per_library_fragments(self):
        z=contents('RNA-short-and-DNA-release');q=z['binding'];u=z['checks'];self.assertEqual(q['method_sha256'],sha(ROOT/'scripts/rna_census/release_context.py'))
        for s,h in q['aggregate_sources'].items():self.assertEqual(sha(final(s+'.json')),h)
        for s,h in z['aggregate_tables'].items():self.assertEqual(sha(final(s)),h)
        a=contents('short-unfiltered-summary');rr=rows('short-library-summary.tsv');self.assertEqual([v['library'] for v in rr],[v['library'] for v in a['per_library']]);self.assertEqual(len(rr),8);self.assertEqual(sum(int(v['lanes']) for v in rr),21)
        for k in ('original_pairs','usable_pairs','compressed_inputs_with_publisher_MD5'):self.assertEqual(sum(int(v[k]) for v in rr),u[k]);
        for v,s in zip(rr,a['per_library']):
            self.assertEqual(int(v['original_pairs']),s['original_pairs']);self.assertEqual(int(v['usable_pairs']),s['usable_pairs']);self.assertEqual(int(v['control_strict_Q20_fragments']),s['archived_strict_control']);self.assertLessEqual(int(v['control_strict_and_71nt_same_fragments']),min(int(v['control_strict_Q20_fragments']),int(v['control_71nt_shared_family_fragments'])))
        first=next(v for v in rr if v['library']=='BG_F1');self.assertEqual((first['control_strict_Q20_fragments'],first['control_strict_distinct_pair_sequences'],first['control_strict_state']),('3','1','indeterminate'))

    def test_series_sets_not_per_library_sums(self):
        r=contents('full-short-RNA-series');s=r['model'];t=s['groups_including_overlapping_subsets']['recurrent_physical_split'];h=s['library_count_histograms']['recurrent_physical_split'];self.assertEqual(s['row_types']['assessed']+s['row_types']['unassignable_model'],s['all_rows']);self.assertEqual(r['family']['all_rows'],109791)
        for tag in ('exact','diverse'):
            self.assertEqual(sum(h.get(tag+'_libraries_'+str(i),0) for i in range(9)),t['assessed']);self.assertEqual(sum(h.get(tag+'_libraries_'+str(i),0) for i in range(2,9)),t[tag+'_in_multiple_libraries']);self.assertEqual(t['any_'+tag],sum(t[tag+'_'+k] for k in ('April_only','outside_April_only','April_and_outside')))
        self.assertEqual((t['any_exact'],t['exact_in_multiple_libraries'],t['diverse_in_multiple_libraries']),(440,330,227));self.assertEqual(t['exact_April_only']+t['exact_April_and_outside'],192)

    def test_dna_witness_classes_and_separate_control(self):
        x=contents('post-RNA-DNA-context');a=contents('RNA-DNA-joint-witness-audit');d=x['DNA_match_counts_by_original_stratum'];self.assertEqual(sum(v['DNA_models'] for v in d.values()),1423);self.assertEqual(sum(d[k]['at_least_one_pair_uniquely_transferred'] for k in ('paired_DNA_supported','split_supported_pair_geometry_not_testable')),613);self.assertEqual(sum(x['transfer_checks']['transfer_status'].values()),x['transfer_checks']['distinct_source_interbase_positions']);self.assertEqual(a['source_neighborhoods_reextracted_both_axes'],x['transfer_checks']['transfer_status']['uniquely_transferred']);self.assertEqual(a['configuration']['joint'],sha(final('post-RNA-DNA-context.json')))
        by=a['groups_with_nonexclusive_witness_classes'];rr=rows('recurrent-RNA-DNA-summary.tsv');self.assertEqual(len(rr),30)
        for r in rr:self.assertEqual({k:int(r[k]) for k in ('links','RNA_models','DNA_models')},by[r['RNA_and_DNA_subset']].get(r['link_rule_nonexclusive'],dict(links=0,RNA_models=0,DNA_models=0)))
        s=by['supported_recurrent_physical_split'];self.assertEqual(s['any'],dict(links=28,RNA_models=28,DNA_models=26));self.assertEqual(s['same_observed_word']['RNA_models']+s['span_without_direct']['RNA_models'],28);self.assertEqual(by['supported_recurrent_physical_diverse_short_in_multiple_libraries']['any'],dict(links=11,RNA_models=11,DNA_models=10));self.assertEqual(by['other_recurrent_physical_split']['any']['DNA_models'],4)
        ctrl=a['known_control_diagnostic'];self.assertFalse(x['control_links_to_frozen_DNA']);self.assertEqual(x['control_DNA_coupled_coordinate_transfer'],[5,5]);self.assertEqual(ctrl['per_arm_combinations_not_molecules']['TACC3_arm']['retained_side_ok'],0);self.assertTrue(ctrl['prior_GRCh38_three_piece_spelling_rechecked']);self.assertEqual(sum(ctrl['targeted_portions_bp']),112);self.assertEqual(ctrl['excised_bp'],194)


if __name__=='__main__':unittest.main()
