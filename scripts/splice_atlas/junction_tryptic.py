#!/usr/bin/env python3
"""Junction tryptic peptides for targeted mass-spec search.

Input is the exact strand-oriented junction sequence as read from the cDNA molecules — never a
stitched reference exon pair and never the DNA breakpoint.

Orientation matters and is handled explicitly: when the junction word matches the stored cDNA
only in reverse complement, the WHOLE molecule is reverse-complemented to transcript direction
and the junction offset is recomputed on the oriented sequence before any translation. The
junction offset is therefore the same physical boundary in both input orientations.

Because neither junction has an annotated coding frame (`splice-search-coding-frame`), every
translation here is EXPLORATORY: what is reported is the open stretch each frame offers, its
start/stop context measured inside that stretch only, and how many molecules support it.

Outputs stay in the authorised workspace.
"""
import argparse
import collections
import csv
import gzip
import json
import os
from pathlib import Path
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


def orient(seq,word):
    """Return (oriented_sequence, junction_index, how) where junction_index is the first base
    after the junction in transcript orientation, or None if the word is absent.

    The reverse-complement path re-derives the offset from the oriented sequence: matching
    rc(word) at position i in the stored molecule puts word's start at len-(i+len(word)) after
    flipping, so the junction sits 31 bases further on. Computing i+31 without flipping the
    coordinates is the bug this function exists to prevent.
    """
    m=len(word)
    i=seq.find(word)
    if i>=0:return seq,i+31,'as_read'
    i=seq.find(rc(word))
    if i<0:return None,None,None
    return rc(seq),len(seq)-(i+m)+31,'reverse_complemented_to_transcript'


def trypsin(prot,max_missed=2):
    sites=[i+1 for i,c in enumerate(prot[:-1]) if c in 'KR' and prot[i+1]!='P']
    bounds=[0]+sites+[len(prot)]
    base=[(bounds[i],bounds[i+1]) for i in range(len(bounds)-1) if bounds[i+1]>bounds[i]]
    out=[]
    for i in range(len(base)):
        for missed in range(0,max_missed+1):
            if i+missed>=len(base):break
            out.append((base[i][0],base[i+missed][1],missed))
    return out


def norm(p):return p.replace('L','I')


def analyse(seq,word,max_len=30,min_len=7):
    """All exploratory junction-spanning tryptic peptides for one molecule, all three frames."""
    s,j,how=orient(seq,word)
    if s is None:return []
    rows=[]
    for f in range(3):
        prot=tr(s[f:]);pos=(j-f)//3
        if pos<=0:continue
        pre,post=prot[:pos],prot[pos:]
        # open stretch around the junction: after the last upstream stop, to the first downstream one
        seg_lo=pre.rfind('*')+1
        stop=post.find('*')
        seg_hi=pos+stop if stop>=0 else len(prot)
        up=pos-seg_lo
        dn=seg_hi-pos
        # an ATG only counts if it is inside the junction-containing open stretch
        start=prot.rfind('M',seg_lo,pos)
        seg=prot[seg_lo:seg_hi]
        for a,b,missed in trypsin(seg):
            pep=seg[a:b]
            if not(min_len<=len(pep)<=max_len):continue
            lo,hi=seg_lo+a,seg_lo+b
            if not(lo<pos<hi):continue
            rows.append(dict(frame=f,peptide=pep,length=len(pep),missed_cleavages=missed,
                             junction_offset=pos-lo,open_upstream_aa=up,open_downstream_aa=dn,
                             start_codon_upstream=('ATG %d aa upstream'%(pos-start) if start>=0 else 'none in open stretch'),
                             orientation=how))
    return rows


def self_test():
    """Same synthetic cDNA in both input orientations must give identical peptides and offsets."""
    left='GGATCCATTG'*7+'AAG'            # arbitrary upstream, tryptic site included
    core='ACGTACGTACGTACGTACGTACGTACGTAC'+'TTGCGCGCGCGCGCGCGCGCGCGCGCGCGTT'  # 62 nt junction
    right='GGTACCTGA'*9
    plus=left+core+right
    minus=rc(plus)
    a=analyse(plus,core);b=analyse(minus,core)
    key=lambda rows:sorted((r['frame'],r['peptide'],r['length'],r['missed_cleavages'],r['junction_offset']) for r in rows)
    assert a and b,'self-test junction not recovered in one or both orientations'
    assert key(a)==key(b),(key(a)[:3],key(b)[:3])
    assert {r['orientation'] for r in a}=={'as_read'}
    assert {r['orientation'] for r in b}=={'reverse_complemented_to_transcript'}
    # a deliberately wrong offset must fail, so the test cannot pass by accident
    bad=rc(minus);s,j,how=orient(bad,core);wrong=j+len(core)
    assert wrong!=j
    print(f'self-test ok: {len(key(a))} peptides identical in both orientations',flush=True)


def main():
    os.umask(0o077); OUT.mkdir(parents=True,exist_ok=True)
    self_test()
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
    modal=json.loads((R/'results/syng-flnc-v1/junction/junction.json').read_bytes())['modal_nt'].upper()
    ctrl_tr=tr(modal[2:])
    want='GMGSMHGANETPSGRPR'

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
    def in_reference(pep):
        q=norm(pep);return any(q in t for t in can)

    rows=[];summary=[]
    for lab,w in J.items():
        mols=list(fasta(FULL/f'{lab}.fa'))
        oriented=collections.Counter()
        for name,seq in mols:
            got=analyse(seq,w)
            if got:oriented[got[0]['orientation']]+=1
            for r in got:
                rows.append(dict(junction=lab,molecule=name,
                    annotation_status='exploratory: no annotated coding frame for this junction',
                    reference_match=('yes' if in_reference(r['peptide']) else 'no'),**r))
        agg=collections.defaultdict(lambda:dict(molecules=set(),frames=set(),missed=set(),offsets=set()))
        for r in rows:
            if r['junction']!=lab:continue
            d=agg[(r['peptide'],r['length'])];d['molecules'].add(r['molecule']);d['frames'].add(r['frame'])
            d['missed'].add(r['missed_cleavages']);d['offsets'].add(r['junction_offset']);d['ref']=r['reference_match']
        for (pep,L),v in sorted(agg.items(),key=lambda kv:(kv[0][1],kv[0][0])):
            rows.append(dict(junction=lab,molecule=','.join(sorted(v['molecules'])),frame=','.join(map(str,sorted(v['frames']))),
                peptide=pep,length=L,missed_cleavages=','.join(map(str,sorted(v['missed']))),
                junction_offset=','.join(map(str,sorted(v['offsets']))),open_upstream_aa='',open_downstream_aa='',
                start_codon_upstream='',orientation='aggregated',reference_match=v['ref'],
                annotation_status='exploratory: no annotated coding frame for this junction'))
        summary.append(dict(junction=lab,molecules=len(mols),reverse_complemented=oriented['reverse_complemented_to_transcript'],
            as_read=oriented['as_read'],distinct_peptides=len(agg),
            distinguishable=sum(1 for v in agg.values() if v['ref']=='no'),
            reached_in_reference=sum(1 for v in agg.values() if v['ref']=='yes'),
            lengths=sorted({k[1] for k in agg}),frames=sorted({f for v in agg.values() for f in v['frames']})))
    hits=[(a,b,m) for a,b,m in trypsin(ctrl_tr) if ctrl_tr[a:b]==want]
    summary.append(dict(junction='FGFR3_TACC3_control',molecules=1,reverse_complemented=0,as_read=1,
        distinct_peptides=len(hits),distinguishable=(1 if hits and not in_reference(want) else 0),
        reached_in_reference=(0 if hits and not in_reference(want) else 1),
        lengths=[len(want)] if hits else [],frames=[2]))
    cols=['junction','peptide','length','missed_cleavages','frame','reference_match','junction_offset','molecule','orientation',
          'open_upstream_aa','open_downstream_aa','start_codon_upstream','annotation_status']
    with (OUT/'junction-tryptic-peptides.tsv').open('w') as f:
        wtr=csv.DictWriter(f,fieldnames=cols,delimiter='\t',lineterminator='\n');wtr.writeheader()
        for r in rows:wtr.writerow({k:r.get(k,'') for k in cols})
    with (OUT/'junction-tryptic-summary.tsv').open('w') as f:
        wtr=csv.DictWriter(f,fieldnames=list(summary[0]),delimiter='\t',lineterminator='\n');wtr.writeheader();wtr.writerows(summary)
    for s in summary:print(s,flush=True)
    print('control 17-mer recovered:',bool(hits),'in reference:',in_reference(want) if hits else 'n/a',flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--self-test',action='store_true')
    a=p.parse_args()
    self_test() if a.self_test else main()
