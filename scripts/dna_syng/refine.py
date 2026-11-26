#!/usr/bin/env python3
"""PRIVATE: check both original-read seed spellings, refine cut pairs, preserve coupled microhomology.
Names, individual sequences and normal-only models never go in the aggregate table.
"""
import collections, csv, functools, hashlib, json, os
from pathlib import Path
RC=str.maketrans('ACGTNacgtn','TGCANtgcan')
def rc(s):return s.translate(RC)[::-1]
class Fasta:
    def __init__(self,p):
        self.f=Path(p).open('rb');self.d={}
        for s in Path(str(p)+'.fai').read_text().splitlines():
            n,*v=s.split('\t');self.d[n]=tuple(map(int,v))
    @functools.lru_cache(maxsize=65536)
    def get(self,n,a,b):
        l,o,x,y=self.d[n];assert 0<=a<=b<=l
        if a==b:return ''
        loc=lambda i:o+i//x*y+i%x
        raw=os.pread(self.f.fileno(),loc(b-1)-loc(a)+1,loc(a));v=b''.join(raw.splitlines()).decode('ascii').upper();assert len(v)==b-a;return v
    def segment(self,n,a,b):
        l=self.d[n][0];lo=max(0,a);hi=min(b,l)
        if hi<=lo:return 'N'*(b-a)
        return 'N'*(lo-a)+self.get(n,lo,hi)+'N'*(b-hi)

def normalized(left,right,ins):
    if right<left:return right,left,rc(ins)
    return left,right,ins

def model(f,x):
    """One exact optimal trim of reference-matching flanks, all equivalent cuts, or None.
    Coordinates are 0-based interbase; first/second in key are canonical breakends, not transcriptional order.
    """
    seq=x['same_mate_bases'].upper();qual=x['same_mate_quality'];L=len(seq);assert len(qual)==L and x['mate']!='pair';comp=[]
    for i,left in ((1,True),(2,False)):
        n=x[f'path{i}'];side=x[f'side{i}'];rev=side==('R' if left else 'L');org=int(x[f'intercept{i}']);at=lambda j,org=org,rev=rev:org-j if rev else org+j
        lo,hi=int(x[f'qlo{i}']),int(x[f'qhi{i}']);assert at(hi if left else lo)==int(x[f'inner{i}']);grow=rc(f.segment(n,org-L,org)) if rev else f.segment(n,org,org+L);assert len(grow)==L
        for k in (lo,hi-31):assert seq[k:k+31]==grow[k:k+31] and len(seq[k:k+31])==31 and min(qual[k:k+31])>='5','graph anchor/source base or quality mismatch'
        comp.append((n,side,at,grow,lo,hi))
    (n,side,A,s,la,u),(m,other,B,t,v,hb)=comp
    good=lambda j,b:j>=0 and j<L and qual[j]>='5' and seq[j] in 'ACGT' and seq[j]==b[j]
    while u<L and good(u,s):u+=1
    while v>0 and good(v-1,t):v-=1
    # Low-quality/edge-bounded extension would create false precision. Require a clean fixed-width word on both sides of each cut (including all microhomology).
    mm=min(u,v);mx=max(u,v);w=20
    if mm<w or mx+w>L or any(q<'5' for q in qual[mm-w:mx+w]) or set(seq[mm-w:mx+w])-set('ACGT') or seq[mm-w:u]!=s[mm-w:u] or seq[v:mx+w]!=t[v:mx+w]:return None
    if u<v:poss=[normalized((n,A(u),side),(m,B(v),other),seq[u:v])]
    else:poss=[normalized((n,A(i),side),(m,B(i),other),'') for i in range(v,u+1)]
    return min(poss),len(poss),seq[mm-w:mx+w]

def observe(directory,fasta):
    all_models=collections.defaultdict(lambda:{'names':set(),'starts':set(),'seqs':set(),'micro_reps':set(),'classes':set()});counts=collections.Counter()
    with (Path(directory)/'observations.tsv').open() as f:
        for x in csv.DictReader(f,delimiter='\t'):
            counts['rows']+=1
            if x['mate']=='pair':counts['pair_rows']+=1;continue
            if x['status']!='review':counts['panel_alternative']+=1;continue
            q=model(fasta,x)
            if q is None:counts['not_base_resolved']+=1;continue
            k,rep,_=q;v=all_models[k];v['names'].add(x['template']);s=x['same_mate_bases'];v['seqs'].add(min(s,rc(s)));v['starts'].add(tuple(sorted((x[f'path{i}'],int(x[f'intercept{i}']),x[f'side{i}']) for i in (1,2))));v['micro_reps'].add(rep);v['classes'].add(x['class']);counts['base_resolved_rows']+=1
    return all_models,dict(counts)

def junction_word(f,k,w=22):
    (n,a,s),(m,b,t),ins=k
    left=f.segment(n,a-w,a) if s=='L' else rc(f.segment(n,a,a+w));right=f.segment(m,b,b+w) if t=='R' else rc(f.segment(m,b-w,b));return left+ins+right

def fixture_check(path):
    d=Path(path);f=Fasta(d/'fixture.fa');models,_=observe(d/'scan',f)
    pair=[(k,v) for k,v in models.items() if 'trans' in v['names']];assert len(pair)==1;k,v=pair[0];assert v['names']=={'trans','transRC'} and str(k[0][0]).endswith('#chr1') and str(k[1][0]).endswith('#chr2') and k[0][2]=='L' and k[1][2]=='R';assert abs(k[0][1]-6000)<=5 and abs(k[1][1]-8000)<=5 and k[2]=='';assert 'panelOrdinary' not in {n for v in models.values() for n in v['names']};obs=list(csv.DictReader((d/'scan/observations.tsv').open(),delimiter='\t'));word=junction_word(f,k);assert all(word in r['same_mate_bases'] or rc(word) in r['same_mate_bases'] for r in obs if r['template'] in v['names']);return True
