#!/usr/bin/env python3
"""Discover a local FGFR3–TACC3 junction sequence in public FLNC reads, not by reverse translation.

Exact paired anchors define a deliberately conservative screen, not a fusion caller or
an estimate of tumour prevalence. Both orientations; read-local coordinates 0-based half-open.
Inputs: the graph's two-line FLNC FASTA, the pinned GENCODE v37 transcript FASTA, output directory.
"""
import collections
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import sys

TX5,TX3='ENST00000440486.8','ENST00000313288.9'
# Local search windows, not asserted DNA breakpoints. Each anchor is 24 nt.
L0=798*3-50; REND=(583-1)*3+50; A=24
TAB=bytes.maketrans(b'ACGTN',b'TGCAN')
RC=lambda s:s.translate(TAB)[::-1]
AA={bytes((a,b,c)):v for (a,b,c),v in zip(((a,b,c) for a in b'TCAG' for b in b'TCAG' for c in b'TCAG'),'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG')}


def parents(path):
    d={}; active=None
    with gzip.open(path,'rt') as f:
        for l in f:
            if l.startswith('>'):
                h=l[1:].strip().split('|'); active=None
                if h[0] in (TX5,TX3):
                    cds,=[x[4:] for x in h if x.startswith('CDS:')];s,e=map(int,cds.split('-'))
                    assert h[0] not in d; d[h[0]]=(s-1,e,[]);active=h[0]
            elif active:d[active][2].append(l.strip())
    def get(k):
        s,e,ls=d[k];tx=''.join(ls).upper().encode();cd=tx[s:e];assert cd[-3:] in {b'TAA',b'TGA',b'TAG'};return cd,tx,s
    return get(TX5),get(TX3)


def occurrences(s,q):
    pos=s.find(q)
    while pos!=-1:
        yield pos;pos=s.find(q,pos+1)


def bridges(seq,left,right):
    """All geometrically valid anchor pairs, including inverted and multi-hit cases."""
    out=[]
    for st,needle in (('+',left),('-',RC(left))):
        if needle not in seq:continue
        oriented=seq if st=='+' else RC(seq)
        for i in occurrences(oriented,left):
            start=i+len(left);stop=min(len(oriented),i+350)
            for d in occurrences(oriented[start:stop],right):
                j=start+d+len(right);a,b=(i,j) if st=='+' else (len(seq)-j,len(seq)-i)
                out.append((st,a,b,oriented[i:j]))
    return out


def explain(q,c5,c3,l0=L0,rend=REND):
    """All minimum-insertion partitions into exact prefix, intervening bases, exact suffix."""
    scores=[]
    for l in range(A,len(q)-A+1):
        if c5[l0:l0+l]!=q[:l]:break
        for r in range(A,min(rend,len(q)-l)+1):
            if c3[rend-r:rend]!=q[-r:]:break
            scores.append((l+r,l0+l,q[l:len(q)-r],rend-r))
    m=max(x[0] for x in scores);return [x[1:] for x in scores if x[0]==m]


def screen(fasta,transcripts,out):
    os.umask(0o022);out.mkdir(exist_ok=True,parents=True)
    (c5,tx5,s5),(c3,tx3,s3)=parents(transcripts);assert (len(c5),len(c3))==(807*3,839*3)
    left=c5[L0:L0+A];right=c3[REND-A:REND];assert c5.count(left)==c3.count(right)==1 and left not in c3 and right not in c5
    controls={'ex17_to_TACC3_583_comparator':c5[2274-50:2274]+c3[1746:1796],
              'ex17_to_TACC3_648_comparator':c5[2274-50:2274]+c3[1941:1991],
              'WT_FGFR3_local':tx5[s5+2394-50:s5+2394+50],
              'WT_TACC3_local':tx3[s3+1746-50:s3+1746+50]}
    # Exactly 50 nt on each arm: no 63-mer from a comparator can lie wholly on just one arm.
    assert all(len(x)==100 for x in controls.values()); variants=collections.Counter(); support=collections.Counter(); scanned=amb=0
    probes=[(label,p,st) for label,q in controls.items() for st,p in (('+',q),('-',RC(q)))]
    names=['graph_path','strand','read_start0','read_end0','bridge_nt']; fields=['probe','graph_path','strand','read_start0','read_end0']
    with (out/'anchored-reads.tsv').open('w') as fh, (out/'exact-probe-reads.tsv').open('w') as ev, (out/'ambiguous-pairs.tsv').open('w') as skip, fasta.open('rb') as f:
        w=csv.writer(fh,delimiter='\t',lineterminator='\n');w.writerow(names);v=csv.writer(ev,delimiter='\t',lineterminator='\n');v.writerow(fields);print('graph_path\tn_pairs',file=skip)
        for h in f:
            assert h.startswith(b'>CDC001_AprFemur_FLNC#0#'); seq=next(f).rstrip(b'\r\n').upper();assert seq and not seq.startswith(b'>');scanned+=1
            pairs=bridges(seq,left,right)
            if len(pairs)==1:
                st,a,b,q=pairs[0];w.writerow([h[1:].strip().decode(),st,a,b,q.decode()]);variants[q]+=1
            elif pairs: amb+=1;print(h[1:].strip().decode(),len(pairs),sep='\t',file=skip)
            for label,p,st in probes:
                i=seq.find(p)
                if i>=0:
                    v.writerow([label,h[1:].strip().decode(),st,i,i+len(p)]);support[label]+=1
    common=variants.most_common();assert common and common[0][1]>=3 and (len(common)==1 or common[1][1]<common[0][1]),'No well-supported unique modal bridge'
    modal,n=common[0];label='FLNC_modal_local_join';parts=explain(modal,c5,c3); decoded=[]
    for end5,ins,start3 in parts:
        assert end5-L0<63 and REND-start3<63, '63-mer could fit in one parent; do not use as a junction probe'
        nt=c5[:end5]+ins+c3[start3:];aa=''.join(AA.get(nt[i:i+3],'X') for i in range(0,len(nt)-2,3));decoded.append(dict(fgfr3_CDS_kept_nt=end5,between_parents_nt=ins.decode(),tacc3_CDS_start1=start3+1,reference_flanked_ORF_nt=len(nt),one_terminal_stop=(not len(nt)%3 and aa.endswith('*') and aa.count('*')==1),aa788_812=aa[787:812]))
    controls={label:modal,**controls};support[label]=n
    with (out/'junction-probes.fa').open('wb') as f:
        for k,q in controls.items():f.write(b'>'+k.encode()+b'\n'+q+b'\n')
    with (out/'anchored-reads.tsv').open() as f,(out/'exact-probe-reads.tsv').open('a') as ev:
        v=csv.writer(ev,delimiter='\t',lineterminator='\n');v.writerows([label,row['graph_path'],row['strand'],row['read_start0'],row['read_end0']] for row in csv.DictReader(f,delimiter='\t') if row['bridge_nt']==modal.decode())
    with (out/'bridge-variants.tsv').open('w') as f:
        print('exact_bridge_nt\tunique_anchor_pair_reads',file=f)
        for q,nq in common:print(q.decode(),nq,sep='\t',file=f)
    summary=dict(specimen='April femur public FLNC cDNA',gene_5p=TX5,gene_3p=TX3,flnc_scanned=scanned,unique_anchor_pair_reads=sum(variants.values()),multi_pair_reads=amb,distinct_bridges=len(variants),modal_nt=modal.decode(),modal_reads=n,modal_partitions=decoded,left_anchor24=left.decode(),right_anchor24=right.decode(),exact_hits={k:support[k] for k in controls},interpretation='Exact local sequence screen, not all fusion transcripts, genomic breakends, or tumour-cell prevalence. Comparator probes are hypotheses, not input paths.')
    (out/'junction.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2),flush=True)

if __name__=='__main__': screen(*(Path(x) for x in sys.argv[1:]))
