#!/usr/bin/env python3
"""Place the last/first retained RNA base on each reference. Not a DNA breakend call.

Map each versioned parental CDS separately in each AGC locus slice (mappy splice:hq),
then walk its CIGAR over introns. Cross-check the resulting bases against exon projections.
"""
import csv
import json
import os
from pathlib import Path
import sys
import mappy
import isoseq_junction_probes as jp
import project_isoseq_fusions as pr


def map_base(seq, cds, q0):
    aln=mappy.Aligner(seq=seq,preset='splice:hq',best_n=5,n_threads=1)
    matches=[h for h in aln.map(cds) if h.q_st==0 and h.q_en==len(cds)]
    if len(matches)!=1 or matches[0].strand!=1: raise ValueError('Non-unique/partial/unexpected-strand parent alignment within slice')
    h=matches[0];q=0;r=h.r_st;mapping={};match_block=None
    for n,op in h.cigar:
        if op in (0,7,8):
            if q<=q0<q+n:match_block=(q,q+n)
            for x in range(n):mapping[q+x]=r+x
            q+=n;r+=n
        elif op==1:q+=n
        elif op in (2,3):r+=n
        else:raise ValueError(f'Unexpected spliced CIGAR operation {op}')
    assert q==len(cds) and r==h.r_en and match_block
    # Validate a 25-nt *spliced* parent window around the retained base, not a contiguous genomic window.
    assert ''.join(seq[mapping[i]] for i in range(q0-12,q0+13))==cds[q0-12:q0+13]
    return mapping[q0],h,match_block


def main(out):
    p=out/'locus-pilot';inp=p/'inputs';a=out/'annotation';m=json.loads((out/'junction/junction.json').read_text());part,=m['modal_partitions'];parents=jp.parents(a/'gencode.v37.pc_transcripts.fa.gz')
    genes=[('FGFR3',jp.TX5,part['fgfr3_CDS_kept_nt'],'last_retained',parents[0][0].decode()),('TACC3',jp.TX3,part['tacc3_CDS_start1'],'first_retained',parents[1][0].decode())];sel=json.loads((p/'selection.json').read_text());features=pr.exons(a/'fusion-exons.bed');results=[]
    with (inp/'references.fa').open() as ref:
        for path,off,end in sel['reference_slices_0based']:
            slice_name=f'{path}:{off}-{end}';assert next(ref).strip()=='>'+slice_name;seq=next(ref).strip().upper();assert len(seq)==end-off
            for gene,tx,q1,role,cds in genes:
                loc,h,block=map_base(seq,cds,q1-1);full0=off+loc
                if path==pr.SRC: IDs=[k for k,(p_,s,e,g,_) in features.items() if g==gene and s<=full0<e]
                else:
                    IDs=sorted({z[6] for z in pr.rows_in(p/'projection/exons.bedpe') if z[0]==slice_name and int(z[1])<=loc<int(z[2]) and features[z[6]][3]==gene})
                results.append([path,gene,tx,role,q1,full0+1,seq[loc],'+',block[0]+1,block[1],h.mapq,h.mlen,h.blen,','.join(IDs) or '.',h.cigar_str])
    f=out/'junction/rna-implied-parent-coordinates.tsv';os.umask(0o022)
    with f.open('w') as fh:
        w=csv.writer(fh,delimiter='\t',lineterminator='\n');w.writerow('reference_path gene transcript role CDS_pos1 reference_pos1 base genomic_strand mapped_CDS_block_start1 mapped_CDS_block_end1 within_slice_mapq matched_CDS_bases aligned_CDS_bases covering_CHM13_source_or_lifted_exons CDS_to_slice_CIGAR'.split());w.writerows(results)
    print('mappy',mappy.__version__,'; RNA-implied placements; no tumour DNA examined')
    for row in results:print(*row[:8],sep='\t')

if __name__=='__main__':main(Path(sys.argv[1]).resolve())
