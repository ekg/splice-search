#!/usr/bin/env python3
"""Export aggregate-only coding-potential tables from the two sealed private analyses."""
import csv
import os
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent; REPO=HERE.parents[1]
sys.path.insert(0,str(HERE));sys.path.insert(0,str(REPO/'scripts'))
from splice_atlas.build import H,O,checked,j,put,sha

OUT=REPO/'reports/splice-search'


def rows(p):
    with p.open() as f:return list(csv.DictReader(f,delimiter='\t'))


def main():
    assert __debug__ and os.environ['TMPDIR']==str(H);os.umask(0o077)
    o=j(O/'splice-search-coding.json');c=j(O/'splice-search-coding-frame.json')
    for name,rec,d in (('orf',o,'splice-search-coding-v1'),('frame',c,'splice-search-coding-frame-v1')):
        seal=H/d/'seal.json';checked(seal,rec['private_seal_sha256']);s=j(seal)
        for f,h in s['files'].items():checked(H/d/f,h)
    orf=rows(H/'splice-search-coding-v1'/'model-summary.tsv');fr={r['model']:r for r in rows(H/'splice-search-coding-frame-v1'/'frame.tsv')}
    assert len(orf)==32 and set(fr)<= {r['model'] for r in orf}
    out=[]
    for i,r in enumerate(sorted(orf,key=lambda r:(r['label']=='.',r['label'],r['model'])),1):
        f=fr.get(r['model'],{k:'NA' for k in ('arm1_CDS_transcripts','arm2_CDS_transcripts','arm1_CDS_transcripts_flipped','arm2_CDS_transcripts_flipped','arm1_exon_genes','arm2_exon_genes','label_pairs_tested','frame_compatible_pairs')})
        out.append({'row':f'R{i:02d}','RNA_labels':r['label'],'geometry':r['geometry'],'DNA_link_rule':r['DNA_link_rule'],
                    'April_molecules':r['sequences_recovered'],'open_best30':r['open_best_of_three_ge30aa'],'open_best50':r['open_best_of_three_ge50aa'],
                    'upstream_ATG_and_open30':r['upstream_ATG_and_open_ge30aa'],'null_best30':r['null_best30'],'null_best50':r['null_best50'],'null_trials':r['null_best_trials'],
                    'CDS_transcripts_arm1':('NA' if f['arm1_CDS_transcripts']=='NA' else int(f['arm1_CDS_transcripts'])+int(f['arm1_CDS_transcripts_flipped'])),'CDS_transcripts_arm2':('NA' if f['arm2_CDS_transcripts']=='NA' else int(f['arm2_CDS_transcripts'])+int(f['arm2_CDS_transcripts_flipped'])),
                    'exonic_genes_arm1':f['arm1_exon_genes'],'exonic_genes_arm2':f['arm2_exon_genes'],'ordered_pairs_tested':f['label_pairs_tested'],'frame_compatible_pairs':f['frame_compatible_pairs']})
    assert sum(int(r['April_molecules']) for r in out)==o['sequences_recovered']==175
    assert sum(int(r['open_best50']) for r in out)==o['open_best_of_three_ge50aa']
    assert sum(int(r['frame_compatible_pairs']) for r in out if r['frame_compatible_pairs']!='NA')==c['frame_compatible_pairs']
    p=OUT/'coding-summary.tsv'
    new=('\t'.join(out[0])+'\n'+''.join('\t'.join(str(r[k]) for k in out[0])+'\n' for r in out)).encode()
    if p.exists():assert p.read_bytes()==new,'existing export differs'
    else:p.write_bytes(new);p.chmod(0o644)
    put(OUT/'coding-release.json',{'orf_receipt_sha256':sha(O/'splice-search-coding.json'),'frame_receipt_sha256':sha(O/'splice-search-coding-frame.json'),'orf_private_seal':o['private_seal_sha256'],'frame_private_seal':c['private_seal_sha256'],'programs':{k:sha(HERE/k) for k in ('coding.py','coding_frame.py','release_coding.py')},'table_sha256':sha(p),'rows':len(out),'checks':['both private seals rehashed; every sealed file rehashed','175 April molecules and all per-model counters reconcile to the sealed aggregates','no sequence, coordinate, read name or model ID exported'],'scope':'Aggregate coding-potential view of the 32 frozen recurrent RNA models with a compatible DNA link. Not a protein measurement; row IDs are report-local and the ID mapping stays private.'})
    print('CODING AGGREGATES RELEASED',len(out),flush=True)


if __name__=='__main__':main()
