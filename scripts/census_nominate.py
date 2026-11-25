#!/usr/bin/env python3
"""Blind, molecule-first nominations. Output anchor bounds, NOT inferred breakpoints."""
import argparse
from bisect import bisect_right
from collections import Counter, defaultdict
import csv
from dataclasses import dataclass
from functools import lru_cache
import gzip
from itertools import groupby, zip_longest
import json
from pathlib import Path
import re
from urllib.parse import unquote

K = 63
MIN_SPAN = 80                    # span of >=2 distinct reference starts on one arm
MAX_INTRON = 500_000             # nominations across larger gaps are not automatically SVs
BACKTRACK = 20
GENE = re.compile(r'(?:^|;)gene=([^;]+)')


class Exons:
    """Midpoint annotation, never a gate for physically discordant chains."""
    def __init__(self, gff, contigs):
        ids = {v:k for k,v in contigs.items()}; by_gene = defaultdict(set)
        with (gzip.open if str(gff).endswith('.gz') else open)(gff,'rt') as f:
            for line in f:
                if '\texon\t' not in line or line.startswith('#'): continue
                seq,_,typ,s,e,_,_,_,attributes = line.rstrip('\n').split('\t')
                g = GENE.search(attributes); ref = ids.get(unquote(seq))
                if typ=='exon' and g and ref is not None:
                    by_gene[ref,unquote(g[1])].add((int(s)-1,int(e)))
        assert by_gene, 'No GFF3 exon seqids matched the reference path names'
        events=defaultdict(list)
        for (ch,g), spans in by_gene.items():
            a=b=-1
            for s,e in sorted(spans):
                if s>b:
                    if a>=0: events[ch].extend(((a,1,g),(b,0,g)))
                    a,b=s,e
                else: b=max(b,e)
            events[ch].extend(((a,1,g),(b,0,g)))
        self.idx={}
        for ch,ev in events.items():
            keys=[]; values=[]; active=set()
            for pos,it in groupby(sorted(ev),key=lambda x:x[0]):
                for _,add,g in it:
                    if add: active.add(g)
                    else: active.remove(g)
                keys.append(pos);values.append(tuple(sorted(active)))
            self.idx[ch]=keys,values

    @lru_cache(maxsize=131072)
    def at(self,ch,p):
        if ch not in self.idx: return ()
        pos,labels=self.idx[ch]; i=bisect_right(pos,p)-1
        return labels[i] if i>=0 else ()


@dataclass(frozen=True,slots=True)
class Hit:
    q:int
    c:int        # signed, 1-based contig key; sign is relative to the native read
    p:int        # genomic forward-sequence start, independent of sign
    genes:tuple


def compatible(a,b):
    if a.c != b.c: return False
    dr=(b.p-a.p)*(1 if a.c>0 else -1)
    return -BACKTRACK<=dr<=MAX_INTRON+b.q-a.q


def strong(h):
    return len(h)>=2 and h[-1].q+K-h[0].q>=MIN_SPAN and len({x.p for x in h})>=2


def boundary_genes(h, left):
    # Nearest labelled anchor, preserving ties rather than arbitrarily choosing a gene.
    return next((x.genes for x in (reversed(h) if left else h) if x.genes),())


@dataclass
class Edge:
    kind:str
    l:list
    r:list
    @property
    def qlo(self): return self.l[-1].q+K
    @property
    def qhi(self): return self.r[0].q


def segment(row,exons=None):
    hits=[]
    for triple in row['anchors_q_signedContig_ref0'].split(','):
        if not triple:continue
        q,c,p=map(int,triple.split(':'));hits.append(Hit(q,c,p,exons.at(abs(c),p+K//2) if exons else ()))
    if len(hits)!=int(row['unique']):raise ValueError('Anchor count mismatch')
    runs=[]
    for h in hits:
        if not runs or not compatible(runs[-1][-1],h):runs.append([])
        runs[-1].append(h)
    # Isolated hits cannot nominate two arms. After removing them, reconnect compatible runs.
    arms=[];weak=0
    for run in runs:
        if not strong(run):weak+=1;continue
        if arms and compatible(arms[-1][-1],run[0]):arms[-1].extend(run)
        else:arms.append(run)
    edges=[]
    for l,r in zip(arms,arms[1:]):
        a,b=l[-1],r[0]; shared=set(boundary_genes(l,True))&set(boundary_genes(r,False))
        if abs(a.c)!=abs(b.c):kind='trans'
        elif a.c!=b.c:kind='cis_strand_switch'
        elif (b.p-a.p)*(1 if a.c>0 else -1)<0:kind='cis_backtrack' if not shared else 'same_gene_backtrack'
        else:kind='cis_long_gap'
        edges.append(Edge(kind,l,r))
    for arm in arms if exons else ():
        # Record colinear changes between sustained unambiguous exonic gene labels. If an
        # overlapping gene also explains both ends, a multi-label midpoint cannot trigger it.
        labels=[]
        for _,it in groupby((h for h in arm if len(h.genes)==1),key=lambda h:h.genes):
            group=list(it)
            if strong(group):labels.append(group)
        for l,r in zip(labels,labels[1:]):
            if l[-1].genes!=r[0].genes:edges.append(Edge('cis_colinear_intergenic',l,r))
    return sorted(edges,key=lambda e:(e.qlo,e.qhi)),len(arms),weak


def zmw(path):return '/'.join(path.split('#')[-1].split('/')[:2])

def writer(f,fields):
    w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',lineterminator='\n');w.writeheader();return w


EDGE_COLS='path zmw class left_path left_strand left_genes left_anchor_n left_q_start0 left_q_end0 left_ref_edge0 right_path right_strand right_genes right_anchor_n right_q_start0 right_q_end0 right_ref_edge0 gap_bp axis_check flags'.split()

def as_row(e,alt,contigs,name,total):
    a,b=e.l[-1],e.r[0];lg=boundary_genes(e.l,True);rg=boundary_genes(e.r,False)
    def arm_key(h):return (contigs[abs(h.c)].split('#')[-1],h.c>0)
    concord=any(arm_key(x.l[-1])==arm_key(a) and arm_key(x.r[0])==arm_key(b) and abs(e.qlo-x.qlo)<=150 and abs(e.qhi-x.qhi)<=150 for x in alt)
    axis='concordant_transition' if concord else ('not_tested_colinear' if e.kind=='cis_colinear_intergenic' else 'not_recovered')
    flags=[]
    if e.qhi-e.qlo < -20:flags.append('overlapping_arms')
    if e.qhi-e.qlo>500:flags.append('long_unanchored_gap')
    if total>1:flags.append('multiple_transitions')
    if len(lg)!=1 or len(rg)!=1:flags.append('unlabelled_or_ambiguous')
    values=[name,zmw(name),e.kind,contigs[abs(a.c)],'+' if a.c>0 else '-',','.join(lg) or '.',len(e.l),e.l[0].q,e.qlo,a.p+(K if a.c>0 else 0),contigs[abs(b.c)],'+' if b.c>0 else '-',','.join(rg) or '.',len(e.r),e.qhi,e.r[-1].q+K,b.p+(0 if b.c>0 else K),e.qhi-e.qlo,axis,','.join(flags) or '.']
    return dict(zip(EDGE_COLS,values,strict=True))


def pair_key(r):
    def arm(side):
        gs=r[side+'_genes']; p=r[side+'_path'].split('#')[-1]
        return f'{p}:{gs}' if gs!='.' else f'{p}:bin100k_{r[side+"_ref_edge0"]//100000}'
    a,b=arm('left'),arm('right'); s,t=r['left_strand'],r['right_strand']; flip={'+':'-','-':'+'}
    return (r['class'], *min((a,s,b,t),(b,flip[t],a,flip[s])))


def run(walk,gff,out):
    out.mkdir(exist_ok=False);ref=walk/'contigs.tsv'
    with ref.open() as f:ctg={int(r['id']):r['path'] for r in csv.DictReader(f,delimiter='\t')}
    exons=Exons(gff,ctg);status=Counter();edges=Counter();counts=defaultdict(set);mols=set();nom=set();both=set()
    with (walk/'CHM13.tsv').open() as ch,(walk/'GRCh38.tsv').open() as gr,(out/'nominations.tsv').open('w') as n,gzip.open(out/'sample-flow.tsv.gz','wt',compresslevel=1) as flow:
        nw=writer(n,EDGE_COLS);print('path\tzmw\tbases\tsteps\tunique_chm\trepeat_chm\tunplaced_chm\tstrong_arms\tweak_runs\ttransitions\tstatus',file=flow)
        for c,g in zip_longest(csv.DictReader(ch,delimiter='\t'),csv.DictReader(gr,delimiter='\t')):
            assert c and g and c['path']==g['path'];name=c['path'];z=zmw(name);mols.add(z)
            obs,arms,weak=segment(c,exons); num=len(obs)
            if num:
                label='nominated';nom.add(z);alt,_,_=segment(g)
                for e in obs:
                    r=as_row(e,alt,ctg,name,num);nw.writerow(r);edges[e.kind]+=1;counts[pair_key(r)].add(z)
                    if r['axis_check']=='concordant_transition':both.add(z)
            elif int(c['steps'])==0:label='seed_free'
            elif int(c['unique'])==0:label='no_unique_reference_anchor'
            elif not arms:label='no_strong_arm'
            elif weak:label='single_chain_plus_weak'
            else:label='single_chain'
            status[label]+=1
            print(name,z,c['bases'],c['steps'],c['unique'],c['repeat'],c['unplaced'],arms,weak,num,label,sep='\t',file=flow)
    with (out/'locus-pairs.tsv').open('w') as f:
        print('class\tlocus_A\torient_A\tlocus_B\torient_B\tnominated_ZMW_not_junction_support',file=f)
        for key,s in sorted(counts.items(),key=lambda item:(-len(item[1]),item[0])):print(*key,len(s),sep='\t',file=f)
    doc=dict(stage='blind anchor nominations; not base-resolved fusions',sample_paths=sum(status.values()),sample_ZMW=len(mols),nominated_ZMW=len(nom),both_reference_transition_ZMW=len(both),status_paths=dict(status),edges_by_class=dict(edges),locus_pairs=len(counts),thresholds=dict(k=K,min_nodes=2,min_arm_span=MIN_SPAN,max_intron=MAX_INTRON,backtrack_tolerance=BACKTRACK))
    assert doc['sample_paths']==json.loads((walk/'walk.json').read_text())['sample_paths'];(out/'summary.json').write_text(json.dumps(doc,indent=2)+'\n');print(json.dumps(doc,indent=2),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('walk',type=Path);p.add_argument('gff',type=Path);p.add_argument('out',type=Path);a=p.parse_args();run(a.walk,a.gff,a.out)
