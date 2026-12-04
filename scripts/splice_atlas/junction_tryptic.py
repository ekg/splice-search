#!/usr/bin/env python3
"""Junction tryptic peptides for targeted mass-spec search.

Input is the exact strand-oriented junction sequence as read from the cDNA molecules — never a
stitched reference exon pair and never the DNA breakpoint. Everything is derived in the
transcript's own 5'->3' orientation.

Because neither junction has an annotated coding frame (see `splice-search-coding-frame`), every
translation here is EXPLORATORY and is labelled as such: what is reported is the open stretch
each frame offers, its start/stop context, and how many molecules support it.

Outputs stay in the authorised workspace.
"""
import collections
import csv
import gzip
import json
import os
from pathlib import Path
import statistics
import sys

REPO=Path(__file__).resolve().parents[2]
R=Path('/moosefs/erikg/fgfr3-tacc3')
H=R/'scratch/longitudinal-v1/host-private/rna-discovery-v2'
OUT=R/'results/share-salisbury-v1'/'peptides'
FULL=R/'results/share-salisbury-v1'/'assembly'/'full_length'

CODON={}; _b='TCAG'; _aa='FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
for _i in range(64):CODON[_b[_i//16]+_b[(_i//4)%4]+_b[_i%4]]=_aa[_i]


def tr(s):return ''.join(CODON.get(s[i:i+3],'X') for i in range(0,len(s)-2,3))
def rc(s):return s.translate(str.maketrans('ACGTN','TGCAN'))[::-1]


def fasta(p):
    n=None;ch=[]
    for line in open(p):
        if line[0]=='>':
            if n:yield n,''.join(ch)
            n=line[1:].split()[0];ch=[]
        else:ch.append(line.strip())
    if n:yield n,''.join(ch)


def trypsin(prot,max_missed=2):
    """Cleave after K/R unless the next residue is P; return (start,end) spans up to max_missed joins."""
    sites=[i+1 for i,c in enumerate(prot[:-1]) if c in 'KR' and prot[i+1]!='P']
    bounds=[0]+sites+[len(prot)]
    base=[(bounds[i],bounds[i+1]) for i in range(len(bounds)-1) if bounds[i+1]>bounds[i]]
    out=[]
    for i in range(len(base)):
        for missed in range(0,max_missed+1):
            if i+missed>=len(base):break
            out.append((base[i][0],base[i+missed][1],missed))
    return out


def norm(p):return p.replace('L','I')   # leucine and isoleucine equivalent


def main():
    os.umask(0o077); OUT.mkdir(parents=True,exist_ok=True)
    words={a['id']:a['word'] for a in (json.loads(l) for l in gzip.open(H/'full-postfreeze-assays-v2/assays.jsonl.gz','rt'))}
    def rna(mid):
        best=''
        for line in gzip.open(H/'full-RNA-catalogue-v1/screened-observations.jsonl.gz','rt'):
            m,z,wl,route,flags=json.loads(line)
            if m==mid and not flags:
                w=words.get(wl,'')
                if len(w)>len(best):best=w
        return best
    J={'PHF8_EXOC4':rna('Mb260f2dd8dca8a1feea02912'),'C19orf47_ZNF227':rna('M55d57c4a391a7aa75982db44')}
    apex={}   # accessory: FGFR3 control ORF window
    modal=json.loads((R/'results/syng-flnc-v1/junction/junction.json').read_bytes())['modal_nt'].upper()
    apex['FGFR3_TACC3_control']=tr(modal[2:])

    # canonical reference proteome, L->I normalised, all three frames (conservative)
    print('translating canonical transcripts ...',flush=True)
    can=[]
    with gzip.open(R/'results/syng-flnc-v1/annotation/gencode.v37.pc_transcripts.fa.gz','rt') as fh:
        seq=[]
        def add(s):
            for f in range(3):can.append(norm(tr(s[f:])))
        for line in fh:
            if line[0]=='>':
                if seq:add(''.join(seq));seq=[]
            else:seq.append(line.strip())
        if seq:add(''.join(seq))
    print('canonical frames',len(can),flush=True)
    def in_reference(pep):
        q=norm(pep)
        return any(q in t for t in can)

    rows=[];summary=[]
    for lab,w in J.items():
        mols=list(fasta(FULL/f'{lab}.fa'))
        per_frame=collections.defaultdict(list)
        for name,seq in mols:
            # orient: the junction word is read 5'->3' from the molecule; accept either spelling
            i=seq.find(w);tag='as_read'
            if i<0:i=seq.find(rc(w));tag='reverse_complemented_to_transcript'
            if i<0:continue
            j=i+31     # first base after the junction in transcript orientation
            for f in range(3):
                prot=tr(seq[f:]);pos=(j-f)//3
                if pos<0 or pos>=len(prot):continue
                left_end=pos            # residues [0,pos) lie left of / at the junction
                pre,post=prot[:pos],prot[pos:]
                up=pos-(pre.rfind('*')+1);dn=post.find('*');dn=dn if dn>=0 else len(post)
                start=pre.rfind('M')
                seg_lo=pre.rfind('*')+1;seg_hi=pos+dn if dn<len(post) else len(prot)
                seg=prot[seg_lo:seg_hi]
                for a,b,missed in trypsin(seg):
                    pep=seg[a:b]
                    if not(7<=len(pep)<=30):continue
                    lo,hi=seg_lo+a,seg_lo+b
                    # must contain residues from both sides of the junction
                    if not(lo<left_end<hi):continue
                    rows.append(dict(junction=lab,molecule=name,orientation=tag,frame=f,
                        open_upstream_aa=up,open_downstream_aa=dn,
                        start_codon_upstream=('ATG %d aa upstream'%(pos-start) if start>=0 else 'none in read'),
                        peptide=pep,length=len(pep),missed_cleavages=missed,
                        junction_offset=left_end-lo,
                        reference_match=('yes' if in_reference(pep) else 'no'),
                        annotation_status='exploratory: no annotated coding frame for this junction'))
        # aggregate
        seen=collections.defaultdict(lambda:dict(molecules=set(),frames=set(),missed=set()))
        for r in rows:
            if r['junction']!=lab:continue
            d=seen[(r['peptide'],r['length'])];d['molecules'].add(r['molecule']);d['frames'].add(r['frame']);d['missed'].add(r['missed_cleavages'])
            d['ref']=r['reference_match'];d['off']=r['junction_offset']
        summary.append(dict(junction=lab,molecules=len(mols),
            distinct_peptides=len(seen),
            distinguishable=sum(1 for v in seen.values() if v['ref']=='no'),
            reached_in_reference=sum(1 for v in seen.values() if v['ref']=='yes'),
            lengths=sorted({k[1] for k in seen}),
            frames=sorted({f for v in seen.values() for f in v['frames']})))
        for (pep,L),v in sorted(seen.items(),key=lambda kv:(kv[0][1],kv[0][0])):
            rows.append(dict(junction=lab,molecule=','.join(sorted(v['molecules'])),orientation='aggregated',
                frame=','.join(map(str,sorted(v['frames']))),open_upstream_aa='',open_downstream_aa='',
                start_codon_upstream='',peptide=pep,length=L,missed_cleavages=','.join(map(str,sorted(v['missed']))),
                junction_offset=v['off'],reference_match=v['ref'],
                annotation_status='exploratory: no annotated coding frame for this junction'))
    # control
    ctrl=apex['FGFR3_TACC3_control']
    want='GMGSMHGANETPSGRPR'
    hits=[(a,b,m) for a,b,m in trypsin(ctrl) if ctrl[a:b]==want]
    summary.append(dict(junction='FGFR3_TACC3_control',molecules=1,distinct_peptides=len(hits),
        distinguishable=(1 if hits and not in_reference(want) else 0),reached_in_reference=(0 if hits and not in_reference(want) else 1),
        lengths=[len(want)] if hits else [],frames=[2]))
    cols=['junction','peptide','length','missed_cleavages','frame','reference_match','junction_offset','molecule','orientation','open_upstream_aa','open_downstream_aa','start_codon_upstream','annotation_status']
    with (OUT/'junction-tryptic-peptides.tsv').open('w') as f:
        wtr=csv.DictWriter(f,fieldnames=cols,delimiter='\t',lineterminator='\n');wtr.writeheader()
        for r in rows:wtr.writerow({k:r.get(k,'') for k in cols})
    with (OUT/'junction-tryptic-summary.tsv').open('w') as f:
        wtr=csv.DictWriter(f,fieldnames=list(summary[0]),delimiter='\t',lineterminator='\n');wtr.writeheader();wtr.writerows(summary)
    for s in summary:print(s,flush=True)
    print('control 17-mer recovered:',bool(hits),'in reference:',in_reference(want) if hits else 'n/a',flush=True)


if __name__=='__main__':main()
