#!/usr/bin/env python3
"""Independent splice-aware comparison on *all* pilot reads, including graph rejects.
The mapping/physical split pass takes no graph nominations, gene models or probe sequences.
Secondary/supplementary alignments emitted by mappy are retained in the PAFs.
"""
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
from dataclasses import dataclass
import gzip
from itertools import combinations, groupby, islice
import json
from pathlib import Path
import re
import sys
import threading
import time
import mappy
from census_refine import fasta

Q=20
MIN_ARM=100
IDENTITY=.88
MAX_GAP=500
SLOP=150
PHYS={'trans','cis_strand_switch','cis_backtrack','same_gene_backtrack','cis_long_gap'}
EDGE_COLS='path class left_path left_strand left_q0 left_q1 left_r0 left_r1 left_mapq right_path right_strand right_q0 right_q1 right_r0 right_r1 right_mapq'.split()

@dataclass(frozen=True,slots=True)
class Aln:
    c:str;s:str;q0:int;q1:int;r0:int;r1:int;mq:int;mlen:int;blen:int;cigar:str
    @property
    def qualified(self):return self.mq>=Q and self.q1-self.q0>=MIN_ARM and self.mlen>=self.blen*IDENTITY
    def project(self,q):
        if not self.q0<=q<self.q1:return None
        offset=q-self.q0 if self.s=='+' else self.q1-1-q
        p=self.r0
        for n,op in re.findall(r'(\d+)([MIDNSHP=X])',self.cigar):
            n=int(n)
            if op in 'M=X':
                if offset<n:return p+offset
                p+=n;offset-=n
            elif op=='I':
                if offset<n:return None
                offset-=n
            elif op in 'DN':p+=n
            else:raise ValueError(f'Unexpected clip/op in alignment core: {op}')
        raise ValueError('Inconsistent query span/CIGAR')
    def fields(self):return (self.c,self.s,self.q0,self.q1,self.r0,self.r1,self.mq)


def pairs(alns):
    h=sorted((x for x in alns if x.qualified),key=lambda x:(x.q0,x.q1))
    for l,r in combinations(h,2):
        gap=r.q0-l.q1
        if not -min(60,(l.q1-l.q0)//5,(r.q1-r.q0)//5)<=gap<=MAX_GAP:continue
        if any(min(x.q1,r.q0)-max(x.q0,l.q1)>=MIN_ARM for x in h):continue
        dr=r.r0-l.r1 if l.s=='+' else l.r0-r.r1
        if l.c!=r.c:k='trans'
        elif l.s!=r.s:k='cis_strand_switch'
        elif dr<min(0,gap)-20:k='cis_backtrack'
        elif dr>500000+gap:k='cis_long_gap'
        else:k='same_axis_forward_split'
        yield k,l,r


def scan(idx,reads,out,threads):
    start=time.perf_counter();out.mkdir();mm=mappy.Aligner(str(idx),preset='splice:hq',best_n=5,n_threads=threads)
    if not mm:raise ValueError(f'Cannot load {idx}')
    tls=threading.local()
    def mapper(item):
        name,seq=item
        if not hasattr(tls,'buf'):tls.buf=mappy.ThreadBuffer()
        alns=[];paf=[]
        for h in mm.map(seq,buf=tls.buf):
            alns.append(Aln(h.ctg,'+' if h.strand==1 else '-',h.q_st,h.q_en,h.r_st,h.r_en,h.mapq,h.mlen,h.blen,h.cigar_str))
            paf.append(f'{name}\t{len(seq)}\t{h}\tNM:i:{h.NM}\n')
        return name,len(seq),alns,paf,list(pairs(alns))
    counts=Counter();classes=Counter();start_t=time.monotonic()
    with gzip.open(out/'hits.paf.gz','wt',compresslevel=1) as pa,gzip.open(out/'flow.tsv.gz','wt',compresslevel=1) as fl,(out/'split-pairs.tsv').open('w') as ef,ThreadPoolExecutor(max_workers=threads) as pool:
        ew=csv.writer(ef,delimiter='\t',lineterminator='\n');ew.writerow(EDGE_COLS);print('path\tbases\thits\thq_hits\tadjacent_pairs\tphysical_pairs',file=fl)
        it=fasta(reads)
        while batch:=list(islice(it,512)):
            for name,n,alns,paf,ps in pool.map(mapper,batch):
                pa.writelines(paf);hq=sum(x.qualified for x in alns);phys=0
                for k,l,r in ps:ew.writerow([name,k,*l.fields(),*r.fields()]);classes[k]+=1;phys+=k in PHYS
                print(name,n,len(alns),hq,len(ps),phys,sep='\t',file=fl);counts.update(dict(paths=1,bases=n,hits=len(alns),mapped=int(bool(alns)),HQ=int(hq>0),physical_split=int(phys>0)))
            if time.monotonic()-start_t>120:print('Splice-mapped',counts['paths'],idx.name,flush=True);start_t=time.monotonic()
    report=dict(mapper='mappy '+mappy.__version__,preset='splice:hq',best_n=5,threads=threads,min_mapq=Q,min_query_span=MIN_ARM,min_mlen_over_blen=IDENTITY,max_gap=MAX_GAP,counts=dict(counts),edge_classes=dict(classes),seconds=round(time.perf_counter()-start,2));(out/'mapping.json').write_text(json.dumps(report,indent=2)+'\n');print('Splice comparison mapped',idx.name,counts['paths'],flush=True)


def read_alns(rows):
    for _,group in groupby(rows,key=lambda l:l.split('\t',1)[0]):
        hits=[]
        for line in group:
            f=line.rstrip('\n').split('\t');cigar=next(v[5:] for v in f[12:] if v.startswith('cg:Z:'))
            hits.append(Aln(f[5],f[4],int(f[2]),int(f[3]),int(f[7]),int(f[8]),int(f[11]),int(f[9]),int(f[10]),cigar))
        yield f[0],hits


def centres(r):
    le,re=int(r['left_ref_edge0']),int(r['right_ref_edge0']);ls,rs=r['left_strand'],r['right_strand']
    return ((int(r['left_q_end0'])-32,r['left_path'],ls,le-32 if ls=='+' else le+31),(int(r['right_q_start0'])+31,r['right_path'],rs,re+31 if rs=='+' else re-32))

def near(r,l_end,r_start):
    a,b=sorted((int(r['left_q_end0']),int(r['right_q_start0'])))
    return all(a-SLOP<=x<=b+SLOP for x in (l_end,r_start))

def centre_status(r,alns):
    hi=[a for a in alns if a.qualified]; sets=[];coords=centres(r)
    for q,c,s,p in coords:
        sets.append({a for a in hi if a.c==c and a.s==s and (pos:=a.project(q)) is not None and abs(pos-p)<=8})
    l,rgt=sets;over=bool(l&rgt);split=any(x in l and y in rgt and near(r,x.q1,y.q0) for _,x,y in pairs(hi));c1,c2=sorted(q for q,*_ in coords)
    spanning=any(a.q0<=c1<=c2<a.q1 for a in hi)
    if split:status='two_HQ_placements_with_spanning_competitor' if spanning else 'two_HQ_split_placements'
    elif over:status='one_HQ_alignment_places_both_centres'
    elif spanning:status='HQ_query_spanning_competitor'
    elif l and rgt:status='HQ_placements_but_no_eligible_pair'
    elif l or rgt:status='one_HQ_centre'
    elif alns:status='no_matching_HQ_centres'
    else:status='unmapped'
    return status,len(l),len(rgt)


def compare(pilot,stage):
    by=defaultdict(list)
    with (pilot/'nominations/nominations.tsv').open() as f:
        for r in csv.DictReader(f,delimiter='\t'):by[r['path']].append(r)
    graph={n for n,rows in by.items() if any(r['class'] in PHYS for r in rows)};eligible_n=json.loads((pilot/'walk/walk.json').read_text())['sample_paths'];axes={};found={}
    for axis in ('CHM13','GRCh38'):
        d=stage/axis;doc=json.loads((d/'mapping.json').read_text());assert doc['counts']['paths']==eligible_n
        with (d/'split-pairs.tsv').open() as f:
            for r in csv.DictReader(f,delimiter='\t'):
                if r['class'] in PHYS:found.setdefault((axis,r['path']),[]).append(r)
        mapper={n for ax,n in found if ax==axis};matched=set()
        for n in graph&mapper:
            for g in by[n]:
                if g['class'] not in PHYS:continue
                for m in found[axis,n]:
                    if all(g[s+'_path'].split('#')[-1]==m[s+'_path'].split('#')[-1] and g[s+'_strand']==m[s+'_strand'] for s in ('left','right')) and near(g,int(m['left_q1']),int(m['right_q0'])):matched.add(n)
        axes[axis]=dict(graph_physical_paths=len(graph),mapper_physical_paths=len(mapper),both_same_path=len(graph&mapper),both_oriented_contigs_near_query_bounds=len(matched),graph_only=len(graph-mapper),mapper_only=len(mapper-graph),neither=eligible_n-len(graph|mapper))
        with (d/'mapper-only.tsv').open('w') as f:
            w=csv.DictWriter(f,EDGE_COLS,delimiter='\t',lineterminator='\n');w.writeheader()
            for n in sorted(mapper-graph):w.writerows(found[axis,n])
    classified=Counter();classified_by=defaultdict(Counter);seen=set()
    with gzip.open(stage/'CHM13/hits.paf.gz','rt') as f,gzip.open(stage/'nomination-review.tsv.gz','wt',compresslevel=1) as out:
        w=csv.writer(out,delimiter='\t',lineterminator='\n');w.writerow('path edge0 anchor_class left_genes right_genes left_centre_HQ right_centre_HQ splice_status'.split())
        def record(n,hits):
            for i,r in enumerate(by[n]):
                st,l,rgt=centre_status(r,hits);w.writerow([n,i,r['class'],r['left_genes'],r['right_genes'],l,rgt,st]);classified[st]+=1;classified_by[r['class']][st]+=1
        for n,hits in read_alns(f):
            if n in by:record(n,hits);seen.add(n)
        for n in sorted(by.keys()-seen):record(n,[])
    report=dict(unit='pilot paths (deduplicated movie/hole in this pilot)',sample_paths=eligible_n,axes=axes,CHM13_nomination_edges_by_status=dict(classified),status_by_class=dict(classified_by),note='Agreement is not a biological truth set; single spanning alignments can include introns, long deletions or competing loci.')
    (stage/'comparison.json').write_text(json.dumps(report,indent=2)+'\n');print('PILOT SPLICE COMPARISON COMPLETE',json.dumps(axes),flush=True)


def gate(fixture,out):
    out.mkdir();index=out/'CHM13.fa';index.write_text(''.join(f'>{n}\n{s}\n' for n,s in fasta(fixture/'ref.fa') if n.startswith('CHM13#')));scan(index,fixture/'reads.fa',out/'mapping',2)
    truth=json.loads((fixture/'truth.json').read_text());found=defaultdict(list)
    with (out/'mapping/split-pairs.tsv').open() as f:
        for r in csv.DictReader(f,delimiter='\t'):
            if r['class'] in PHYS:found[r['path']].append(r)
    failures=[];report={}
    for n,t in truth['truth'].items():
        expected=[e for e in t if e[0] in PHYS];obs=found[n]
        ok=len(obs)==len(expected) and all((r['class'],r['left_path'].split('#')[-1],r['left_strand'],r['right_path'].split('#')[-1],r['right_strand'])==tuple(e[:5]) and all(min(e[5:])-SLOP<=p<=max(e[5:])+SLOP for p in (int(r['left_q1']),int(r['right_q0']))) for r,e in zip(obs,expected));report[truth['labels'][n]]=dict(passed=ok,expected=len(expected),found=len(obs))
        if not ok:failures.append(truth['labels'][n])
    (out/'gate.json').write_text(json.dumps(report,indent=2)+'\n')
    if failures:raise ValueError(f'Splice comparator fixture failures: {failures}')
    print('SPLICE FIXTURE GATE PASSED',flush=True)

if __name__=='__main__':
    cmd,*paths=sys.argv[1:];args=[Path(x).resolve() for x in paths];{'scan':lambda i,r,o:scan(i,r,o,12),'compare':compare,'gate':gate}[cmd](*args)
