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


# Which way round the stored junction word sits relative to transcription, established from
# reference placement of each 31-base arm plus the coding strand of each gene - NOT from the
# word spelling, which is canonicalised and carries no direction.
#
#   PHF8->EXOC4 : armA -> chr7:133895599(-) [EXOC4 is +]   armB -> chrX:53999870(+) [PHF8 is -]
#                 both arms antisense to their genes     => word is ANTISENSE
#   C19orf47-ZNF227 : armA -> chr19:40324006(-) [C19orf47 is -] armB -> chr19:44217791(+) [ZNF227 is +]
#                 both arms sense to their genes          => word is SENSE
#
# Reproduce the placements with an exact 31-mer search of each arm against GRCh38 chr7/chrX and
# chr19; both arms are unique in those chromosomes.
WORD_IS_SENSE={'PHF8_EXOC4':False,'C19orf47_ZNF227':True}


def orient(seq,word,word_is_sense):
    """Return (oriented_sequence, junction_index, how, stored_is_sense).

    The molecule is already a sequenced cDNA; whether it runs with or against transcription is
    decided by the anchored strand evidence above, not by which spelling of the word matched.
    If the stored sequence is already sense it is used as-is (junction at the word's midpoint);
    if it is antisense the whole molecule is flipped and the offset recomputed on the flip.
    """
    m=len(word);assert m%2==0
    i=seq.find(word)
    if i>=0:stored_is_sense=word_is_sense
    else:
        i=seq.find(rc(word))
        if i<0:return None,None,None,None
        stored_is_sense=not word_is_sense
    if stored_is_sense:
        return seq,i+m//2,'as_stored_sense',True
    return rc(seq),len(seq)-(i+m)+m//2,'reverse_complemented_to_sense',False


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


def analyse(seq,word,word_is_sense,max_len=30,min_len=7):
    """All exploratory junction-spanning tryptic peptides for one molecule, all three frames."""
    s,j,how,stored_sense=orient(seq,word,word_is_sense)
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
                             orientation=how,stored_is_sense=stored_sense))
    return rows


def self_test():
    """Direction must come from the anchored strand call, not from the spelling that matched.

    Two cases are exercised: a word that is sense relative to transcription and one that is
    antisense. In each, the same physical transcript entered as stored-sense and as
    stored-antisense must yield identical peptides and offsets - and the two cases must NOT
    yield the same peptides, which is what a spelling-driven flip would do.
    """
    left='GGATCCATTG'*7+'AAG'
    core='ACGT'*7+'AC'+'TT'+'GC'*15            # exactly 62 nt: 30 + 32
    right='GGTACCTGA'*9
    plus=left+core+right
    key=lambda rows:sorted((r['frame'],r['peptide'],r['length'],r['missed_cleavages'],r['junction_offset']) for r in rows)
    for word_is_sense in (True,False):
        a=analyse(plus,core,word_is_sense);b=analyse(rc(plus),core,word_is_sense)
        assert a and b,'self-test junction not recovered'
        assert key(a)==key(b),'orientation-invariance failed'
    sense_set=key(analyse(plus,core,True));anti_set=key(analyse(plus,core,False))
    assert sense_set!=anti_set,'sense and antisense calls must differ'
    print(f'self-test ok: invariant within an orientation call ({len(sense_set)} peptides), '
          f'distinct between sense and antisense',flush=True)
    return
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
            got=analyse(seq,w,WORD_IS_SENSE[lab])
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
        summary.append(dict(junction=lab,molecules=len(mols),stored_sense=oriented['as_stored_sense'],
            flipped_to_sense=oriented['reverse_complemented_to_sense'],distinct_peptides=len(agg),
            distinguishable=sum(1 for v in agg.values() if v['ref']=='no'),
            reached_in_reference=sum(1 for v in agg.values() if v['ref']=='yes'),
            lengths=sorted({k[1] for k in agg}),frames=sorted({f for v in agg.values() for f in v['frames']})))
    hits=[(a,b,m) for a,b,m in trypsin(ctrl_tr) if ctrl_tr[a:b]==want]
    summary.append(dict(junction='FGFR3_TACC3_control',molecules=1,stored_sense=1,flipped_to_sense=0,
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
