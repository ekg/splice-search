#!/usr/bin/env python3
"""Resolve reviewer crosswalk question using source folders, mirror rows and dated catalog sections, not RNA abundance."""
import csv,hashlib,html,json,re,sys
from datetime import date
from pathlib import Path
from export_targeted_timeline import R,O,H,src_labels,put,fmt,sha

def main():
    cat=R/'manifests/catalog-20261124T174605Z.html';assert sha(cat)=='b77413dbdd1dda840e68a99082cff06f78af41e870173f6c3cb06ce384d6c1bd';text=cat.read_text();parts=re.split(r'<summary><span class="when">([^<]+)</span>\s*<span class="what">([^<]+)</span>',text);sections={parts[i]:(parts[i+1],html.unescape(re.sub('<[^>]+>',' ',parts[i+2].split('</details>',1)[0]))) for i in range(1,len(parts),3)};intake={r['library']:r for r in json.loads((O/'A/intake.json').read_bytes())['libraries']};private=json.loads((H/'inputs.json').read_bytes())['libraries'];manifest={r['path']:int(r['bytes']) for r in csv.DictReader((R/'manifests/files.tsv').open(),delimiter='\t')};timeline=[];found=set();marker=list(csv.DictReader((H/'fp-v1/loci.tsv').open(),delimiter='\t'));h={state:{(z['chrom'],z['pos1']) for z in marker if z['state']==state} for state in ('HOMALT','HET')};assert len(h['HOMALT'])==len(h['HET'])==400 and not h['HOMALT']&h['HET']
    for lib,(iso,site) in [*src_labels.items(),('BG_L3',('2026-09-14','right lung failed RNA'))]:
        d=date.fromisoformat(iso);key=f'{d.month}/{d.day}/{d.year%100:02d}';what,section=sections[key];available=private[lib];prefix='Boston Gene' if lib.startswith('BG') else 'ImmunoID';folder='BostonGene '+iso.replace('-','') if lib.startswith('BG') else 'E023_'+lib.split('_')[-1];assert (('lung' in what.lower())==('lung' in site));required='BostonGene' if lib.startswith('BG') else 'Personalis';assert required.lower() in section.lower();
        if lib.startswith('PER_'):
            assert 'right lung' in what.lower() and section.count('Personalis ImmunoID')>=2 and 'shared_normal' in text
        elif lib=='BG_L2':assert 'left lung' in what.lower()
        elif lib in ('BG_L1','BG_L3'):assert 'right lung' in what.lower()
        else:assert 'femur' in what.lower() or 'amputation' in what.lower()
        expected={k for k in manifest if (p:=Path(k)).parts[0].startswith(prefix) and p.parts[1]==folder and ('/raw_data/bulk-rnaseq/fastq/' in k if lib.startswith('BG') else '/tumor_rna/' in k) and k.endswith('.fastq.gz')};actual=set();nbytes=0
        for t in available:
            for k in ('r1','r2'):
                f=Path(t[k]);rel=f.relative_to(R/'raw').as_posix();actual.add(rel);assert f.stat().st_size==manifest[rel];nbytes+=manifest[rel]
        assert actual==expected and not found&actual;found.update(actual);assert len(actual)==2*len(available)==2*intake[lib]['paired_lanes'] and nbytes==intake[lib]['raw_fastq_bytes'];assert bool(available)==(lib!='BG_L3');timeline.append(dict(library=lib,collection_date=iso,public_folder=folder,catalog_collection=html.unescape(what),assay=required+' bulk RNA',unique_FASTQs=len(actual),lane_pairs=len(available),source_bytes=nbytes,role='unavailable_failed' if not actual else 'assayed'))
    assert len(found)==42;pn,=(R/'raw').glob('ImmunoID*/README.txt');s=pn.read_text();assert all(q in s for q in ('E023_S10/tumor_rna','E023_S11/tumor_rna','shared_normal/normal_dna','Only one normal'))
    rec=dict(scope='Public specimen/library-level binding; these checks do not establish identical block or extraction. No S10/S11 to named nodule A/B permutation is assumed.',pinned_catalog=sha(cat),personalis_delivery_readme=sha(pn),intake_private_manifest_sha256=sha(H/'inputs.json'),marker_strata_disjoint=True,normal_marker_strata_counts=[400,400],rows=timeline);put(O/'internal-handoff-v1/specimen-binding.json',fmt(rec));print('Crosswalk verified: 42 files, 21 pairs, 8 assayed libraries, 1 failed; disjoint WGS marker strata confirmed')
if __name__=='__main__':main()
