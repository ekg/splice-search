"""Offline report gates on aggregated releases and an invented bin/loop fixture; no specimen reads."""
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import re
import sys
import unittest
import xml.etree.ElementTree as ET

ROOT=Path(__file__).resolve().parents[1]
REPORT=ROOT/'reports/splice-search'; DATA=ROOT/'data/derived'; SRC=ROOT/'scripts/splice_atlas'
sys.path.insert(0,str(SRC))
from genome import neighborhoods,window
from figures import draw


def table(p):
    with p.open() as f:return list(csv.DictReader(f,delimiter='\t'))


def readj(p):return json.loads(p.read_bytes())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


class SpliceSearchAtlas(unittest.TestCase):
    def test_pins_no_private_assets(self):
        x=readj(REPORT/'report-release.json');over=readj(REPORT/'overlap-check.json');self.assertEqual(over['atlas_report_sha256'],sha(REPORT/'report-release.json'));self.assertEqual(over['checker_sha256'],sha(SRC/'overlap.py'));self.assertEqual(over['library_overlap_tsv_sha256'],sha(REPORT/'library-overlap.tsv'))
        for k,name in dict(dna='dna_syng_genome_release.json',rna='rna_syng_final_RNA_short_and_DNA_release.json',panel='dna_syng_full_panel_acceptance.json',aligned_gaps='dna_genome_aligned_gaps.json').items():self.assertEqual(x['source_release_roots'][k],sha(DATA/name))
        for name,h in x['programs_sha256'].items():self.assertEqual(sha(SRC/name),h)
        for name,h in x['public_report_assets_sha256'].items():self.assertEqual(sha(REPORT/name),h)
        self.assertEqual({p.name for p in REPORT.iterdir()},set(x['public_report_assets_sha256'])|{'coding-summary.tsv','coding.md','coding-release.json','existing-material.md','existing-material-summary.tsv','existing-material-release.json','fusion-protein-topology.md','README.md','methods.md','genome.md','candidates.md','report-release.json','overlap-check.json','library-overlap.tsv','junction-peptides.md','repeat-tolerant-scan.md'});self.assertGreater(x['private_html_pages_verified'],400)
        for p in REPORT.glob('*.md'):
            self.assertNotRegex(p.read_text(),r'(?<![A-Za-z0-9])[MD][0-9a-f]{20,}(?![A-Za-z0-9])|[ACGT]{19,}')
            for ref in re.findall(r'\]\(([^)]+)\)',p.read_text()):
                local=ref.split('#')[0]
                if local and '://' not in local:self.assertTrue((p.parent/local).is_file(),f'{p.name}: {ref}')

    def test_all_dispositions_and_set_units(self):
        fr=readj(DATA/'rna_syng_full_freeze.json');s=readj(DATA/'rna_syng_final_full_short_RNA_series.json')['model'];rows=table(REPORT/'candidate-counts.tsv');self.assertEqual({r['disposition']:int(r['models']) for r in rows},fr['model_disposition']);tot=Counter()
        for r in rows:
            g=s['groups_including_overlapping_subsets'].get(r['disposition'],{});
            for k,source in [('with_specific_short_assay','assessed'),('any_library_exact','any_exact'),('multiple_libraries_exact','exact_in_multiple_libraries'),('diverse_in_multiple_libraries','diverse_in_multiple_libraries')]:self.assertEqual(int(r[k]),g.get(source,0))
            tot.update({k:int(v) for k,v in r.items() if k!='disposition'})
        self.assertEqual((tot['models'],tot['with_specific_short_assay'],tot['any_library_exact'],tot['with_supported_DNA_geometry']),(219904,102753,2679,125));self.assertEqual(tot['models']-tot['with_specific_short_assay'],117151)
        libs=table(DATA/'rna_syng_final_short_library_summary.tsv');diag={r['library']:(int(r['recurrent_physical_specific_positive']),int(r['recurrent_physical_two_distinct_pair_sequences'])) for r in libs};matrix=table(REPORT/'library-overlap.tsv');self.assertEqual(len(matrix),36);self.assertEqual(len({(r['library_a'],r['library_b']) for r in matrix}),36)
        for r in matrix:
            a,b=r['library_a'],r['library_b'];x,y=int(r['exact_in_both']),int(r['diverse_in_both']);self.assertLessEqual(y,x);self.assertLessEqual(x,min(diag[a][0],diag[b][0]));self.assertLessEqual(y,min(diag[a][1],diag[b][1]));
            if a==b:self.assertEqual((x,y),diag[a])
        cls=readj(REPORT/'overlap-check.json')['recurrent_classes_in_this_comparison'];self.assertEqual(tuple(sum(g[k] for g in cls.values()) for k in ('models','any_short_hit','diverse_short_in_multiple_libs')),(5274,440,227));self.assertEqual(sum(cls[c]['any_short_hit'] for c in ('supported_DNA','other_DNA')),20)

    def test_map_agrees_with_original_supported_models(self):
        a=Counter();peaks=Counter()
        for r in table(DATA/'dna_syng_genome_events.tsv'):
            k=frozenset([r['end1_chr'],r['end2_chr']]);a[k]+=1;peaks[k]+=int('narrow_peak' in (r['T_end1_depth_context'],r['T_end2_depth_context']))
        t=table(REPORT/'chromosome-pairs.tsv');self.assertEqual(len(t),300);self.assertEqual(len({(r['chr1'],r['chr2']) for r in t}),300);self.assertEqual((sum(a.values()),sum(peaks.values())),(741,220));self.assertEqual(len([k for k in a if len(k)==2]),62)
        for r in t:
            k=frozenset([r['chr1'],r['chr2']]);self.assertEqual((int(r['models']),int(r['touch_peak']),int(r['not_flagged'])),(a[k],peaks[k],a[k]-peaks[k]))
        svg=draw([{k:int(v) if k not in ('chr1','chr2') else v for k,v in r.items()} for r in t]);self.assertEqual(svg,(REPORT/'genome-map.svg').read_text());root=ET.fromstring(svg);self.assertEqual(len(root.findall('{http://www.w3.org/2000/svg}g')),600)
        s=table(REPORT/'window-sensitivity.tsv');self.assertEqual(len(s),14);self.assertEqual({r['subset']:int(r['largest_component_models']) for r in s if r['width_bp']=='10000' and r['origin_offset_bp']=='0'},{'all':154,'not_flagged_at_either_end':46})

    def test_coding_exports_are_aggregate_only(self):
        x=readj(REPORT/'coding-release.json');self.assertEqual(x['table_sha256'],sha(REPORT/'coding-summary.tsv'));self.assertEqual(x['orf_receipt_sha256'],sha(DATA/'rna_syng_final_coding.json'));self.assertEqual(x['frame_receipt_sha256'],sha(DATA/'rna_syng_final_coding_frame.json'))
        for k,h in x['programs'].items():self.assertEqual(sha(SRC/k),h)
        rr=table(REPORT/'coding-summary.tsv');self.assertEqual(len(rr),x['rows']);self.assertEqual(sum(int(r['April_molecules']) for r in rr),175);self.assertEqual(sum(int(r['open_best50']) for r in rr),23);self.assertEqual(sum(int(r['open_best30']) for r in rr),49);self.assertEqual((sum(int(r['null_trials']) for r in rr),sum(int(r['null_best30']) for r in rr),sum(int(r['null_best50']) for r in rr)),(10492,3267,1609))
        self.assertEqual(sum(int(r['frame_compatible_pairs']) for r in rr if r['frame_compatible_pairs']!='NA'),0);self.assertEqual(sum(int(r['ordered_pairs_tested']) for r in rr if r['ordered_pairs_tested']!='NA'),28)
        for r in rr:  # report-local row ids only; no frozen model id, coordinate or sequence
            self.assertRegex(r['row'],r'^R\d{2}$');self.assertNotRegex(' '.join(r.values()),r'(?<![A-Za-z0-9])[MD][0-9a-f]{20,}(?![A-Za-z0-9])|[ACGT]{19,}')

    def test_existing_material_exports(self):
        x=readj(REPORT/'existing-material-release.json');self.assertEqual(x['table_sha256'],sha(REPORT/'existing-material-summary.tsv'));self.assertEqual(x['targeted_dna_receipt_sha256'],sha(DATA/'rna_syng_final_targeted_dna.json'));self.assertEqual(x['tenx_receipt_sha256'],sha(DATA/'rna_syng_final_10x.json'))
        for k,h in x['programs'].items():self.assertEqual(sha(SRC/k),h)
        rr={r['measure']:int(r['value']) for r in table(REPORT/'existing-material-summary.tsv')};self.assertEqual(len(rr),28)
        self.assertEqual((rr['caller_breakpoints_tumour_templates'],rr['caller_breakpoints_blood_templates']),(0,0))
        self.assertEqual(rr['refined_junction_tumour_distinct_templates'],94);self.assertEqual(rr['refined_junction_blood_split_templates'],0);self.assertEqual(rr['refined_junction_blood_mate_pair_templates'],0)
        self.assertEqual(rr['10x_nodule_A_C19orf47_ZNF227_fragments'],0);self.assertEqual(rr['10x_nodule_B_C19orf47_ZNF227_fragments'],0)
        self.assertEqual({p.name for p in REPORT.iterdir()},set(readj(REPORT/'report-release.json')['public_report_assets_sha256'])|{'coding-summary.tsv','coding.md','coding-release.json','existing-material.md','existing-material-summary.tsv','existing-material-release.json','fusion-protein-topology.md','README.md','methods.md','genome.md','candidates.md','report-release.json','overlap-check.json','library-overlap.tsv','junction-peptides.md','repeat-tolerant-scan.md'})

    def test_retained_base_bins_and_only_observed_edges(self):
        def edge(name,a,b,coupled=None):return dict(id=name,ends=(a,b),coupled=coupled or [(a[1],b[1])],signature=('trans' if a[0]!=b[0] else 'cis_flip'),peak=False,rna=set())
        a=('chr1',10,'L');b=('chr2',20,'R');c=('chr1',11,'L');events=[edge('A',a,b,[(10,20),(11,21)]),edge('B',c,b),edge('C',('chr1',35,'R'),('chr1',39,'L')),edge('D',a,b)]
        s,g,_,m=neighborhoods(events,10);self.assertEqual((s['distinct_window_pairs'],s['components'],s['largest_component_models'],s['within_one_window'],s['multiple_models_same_window_pair'],s['models_with_bin_pair_dependent_on_coupled_cut']),(3,2,3,1,2,1));self.assertEqual(m['A'],m['D']);self.assertNotEqual(m['C'],m['B']);self.assertEqual(g[0]['windows'],3);self.assertEqual(window(a,10,10,0),('chr1',0));self.assertEqual(window(('chr1',10,'R'),10,10,0),('chr1',10));self.assertEqual(window(('chr1',0,'R'),0,10,5),('chr1',-5))


if __name__=='__main__':unittest.main()
