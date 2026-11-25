#!/usr/bin/env python3
"""Exact local parent-template decompositions of frozen anchor nominations, not SV calls.

Coordinates are native 0-based interbase cuts. Consider both continuous genome and
annotated exon paths; retain *all* minimum-unassigned-base representations. A base
not assigned by this model is not necessarily a biological insertion (SNPs/errors).
"""
import argparse
import csv
from collections import Counter, defaultdict
from functools import lru_cache
import gzip
import hashlib
import json
from pathlib import Path
from urllib.parse import unquote

K=63
MAX_WINDOW=1024
MIN_PARENT=15
FLIP={'+':'-','-':'+'}
TRANS=str.maketrans('ACGTN','TGCAN')
def rc(s):return s.translate(TRANS)[::-1]

def fasta(path):
    name=None;s=[]
    with path.open() as f:
        for line in f:
            if line.startswith('>'):
                if name is not None:yield name,''.join(s).upper()
                name=line[1:].split()[0];s=[]
            else:s.append(line.strip())
    if name is not None:yield name,''.join(s).upper()


class Genome:
    block=16384
    def __init__(self,fa,fai):
        self.f=fa.open('rb');self.ix={}
        with fai.open() as f:
            for r in csv.reader(f,delimiter='\t'):self.ix[r[0]]=tuple(map(int,r[1:5]))
    @lru_cache(maxsize=4096)
    def tile(self,c,t):
        n,offset,line,width=self.ix[c];s=t*self.block;e=min(s+self.block,n)
        start=offset+s//line*width+s%line;last=offset+(e-1)//line*width+(e-1)%line
        self.f.seek(start);seq=b''.join(self.f.read(last+1-start).split()).decode().upper();assert len(seq)==e-s;return seq
    def get(self,c,s,e):
        assert 0<=s<e<=self.ix[c][0]
        return ''.join(self.tile(c,t)[max(s-t*self.block,0):min(e-t*self.block,self.block)] for t in range(s//self.block,(e-1)//self.block+1))
    def close(self):self.tile.cache_clear();self.f.close()


def splice_models(gff,needs):
    """Fetch whole exon chains for *all* nominated labels. Annotation is not required."""
    tx=defaultdict(lambda:defaultdict(set));rejected=0
    with (gzip.open if gff.suffix=='.gz' else open)(gff,'rt') as f:
        for line in f:
            if '\texon\t' not in line or line.startswith('#'):continue
            c,_,typ,a,b,_,_,_,attr=line.rstrip('\n').split('\t')
            if typ!='exon':continue
            kv=dict(x.split('=',1) for x in attr.split(';') if '=' in x);key=unquote(c),unquote(kv.get('gene',''))
            if key in needs:
                for parent in kv.get('Parent','').split(','):
                    if parent:tx[key][parent].add((int(a)-1,int(b)))
    result={}
    for key,models in tx.items():
        chains=set()
        for spans in models.values():
            chain=tuple(sorted(spans))
            if any(l[1]>r[0] for l,r in zip(chain,chain[1:])):rejected+=1;continue
            chains.add(chain)
        result[key]=chains
    return result,rejected


def matches(ref,models,c,sgn,origin,genes,query):
    """Exact prefix walks on each legal oriented exon path from the bounding genomic seed."""
    n=len(query);step=1 if sgn=='+' else -1; gen_end=ref.ix[c][0]
    end=origin+(K-1)*step;lo,hi=min(origin,end),max(origin,end)+1
    chains={((0,gen_end),)}
    for g in genes.split(','):chains.update(models.get((c,g),()))
    walks=set()
    for chain in chains:
        initial=next((i for i,(s,e) in enumerate(chain) if s<=lo and hi<=e),None)
        if initial is None:continue
        coords=[];ok=True
        for i in range(initial,len(chain) if step==1 else -1,step):
            s,e=chain[i];left=n-len(coords)
            if step==1:
                if i==initial:s=origin
                e=min(s+left,e);seg=ref.get(c,s,e);indices=range(s,e)
            else:
                if i==initial:e=origin+1
                s=max(s,e-left);seg=rc(ref.get(c,s,e));indices=range(e-1,s-1,-1)
            for x,b in zip(indices,seg):
                if b not in 'ACGT' or b!=query[len(coords)]:ok=False;break
                coords.append(x)
            if not ok or len(coords)==n:break
        walks.add(tuple(coords))
    assert walks and min(map(len,walks))>=K,'bounding stored anchor failed original-base/reference check'
    return walks


def canonical(left,ls,lc,right,rs,rcut,ins):
    return min((left,ls,lc,right,rs,rcut,ins),(right,FLIP[rs],rcut,left,FLIP[ls],lc,rc(ins)))


def resolve(r,seq,genome,models):
    start=int(r['left_q_end0'])-K;end=int(r['right_q_start0'])+K
    n=end-start
    if not (0<=start<end<=len(seq)) or n<K:return 'crossed_anchors',[],None
    if n>MAX_WINDOW:return 'long_gap_not_modelled',[],None
    q=seq[start:end];lp,ls=r['left_path'],r['left_strand'];rp,rs=r['right_path'],r['right_strand']
    le,re=int(r['left_ref_edge0']),int(r['right_ref_edge0'])
    l=matches(genome,models,lp,ls,le-K if ls=='+' else le+K-1,r['left_genes'],q)
    a=matches(genome,models,rp,FLIP[rs],re+K-1 if rs=='+' else re-K,r['right_genes'],rc(q))
    L,R=max(map(len,l)),max(map(len,a));stats=[start,end,L,R]
    if max(L,R)==n:return 'single_template_covers_window',[],stats
    if L+R<n:splits=[(L,n-R)]
    else:splits=[(i,i) for i in range(max(MIN_PARENT,n-R),min(L,n-MIN_PARENT)+1)]
    # local, native query and reference positions; no collapse by gene pair or spatial bin
    alternatives=set();native=[]
    for i,j in splits:
        left={w[i-1]+(ls=='+') for w in l if len(w)>=i}
        right={w[n-j-1]+(rs=='-') for w in a if len(w)>=n-j}
        for lc in sorted(left):
            for c in sorted(right):
                ins=q[i:j];alternatives.add(canonical(lp,ls,lc,rp,rs,c,ins));native.append([start+i,start+j,lc,c,ins])
    assert alternatives
    return 'local_exact_model',sorted(alternatives),[stats,native]


def compact(obj):return json.dumps(obj,separators=(',',':'),ensure_ascii=True)

def run(nominations,reads,ref,fai,gff,out):
    out.mkdir();by_read=defaultdict(list);needs=set();totals=Counter();all_paths=set()
    with nominations.open() as f:
        for r in csv.DictReader(f,delimiter='\t'):
            by_read[r['path']].append(r)
            for side in ('left','right'):
                needs.update((r[side+'_path'],g) for g in r[side+'_genes'].split(',') if g!='.')
    models,invalid=splice_models(gff,needs);genome=Genome(ref,fai);events={};support=defaultdict(set);passed_pairs=defaultdict(set)
    with gzip.open(out/'local-model-evidence.tsv.gz','wt',compresslevel=1) as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow('path zmw edge0 class left_genes right_genes axis_check anchor_flags status local_model_id native_query_bounds_matches_and_equivalent_cuts'.split())
        for name,seq in fasta(reads):
            if name not in by_read:continue
            assert name not in all_paths;all_paths.add(name)
            for i,r in enumerate(by_read[name]):
                status,alts,stats=resolve(r,seq,genome,models);mid='.'
                if alts:
                    allele=compact(alts);mid='M'+hashlib.sha256(allele.encode()).hexdigest()[:24]
                    assert mid not in events or events[mid]==allele;events[mid]=allele;support[mid].add(r['zmw'])
                    if r['axis_check']=='concordant_transition':passed_pairs[mid].add(r['zmw'])
                w.writerow((name,r['zmw'],i,r['class'],r['left_genes'],r['right_genes'],r['axis_check'],r['flags'],status,mid,compact(stats)));totals[status]+=1
    genome.close();assert all_paths==set(by_read)
    with (out/'local-models.tsv').open('w') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow('local_model_id nominated_ZMW concordant_transition_ZMW n_representations unassigned_nt equivalent_models_CHM13_interbase0_JSON'.split())
        for mid,allele in sorted(events.items(),key=lambda x:(-len(support[x[0]]),x[0])):
            a=json.loads(allele);w.writerow([mid,len(support[mid]),len(passed_pairs[mid]),len(a),len(a[0][-1]),allele])
    report=dict(stage='exact-from-anchor local models, not called fusions or N_walk',nominated_paths=len(all_paths),edges=sum(totals.values()),status=dict(totals),different_models=len(events),models_with_two_or_more_ZMW=sum(len(v)>=2 for v in support.values()),skipped_overlapping_exon_transcript_models=invalid,max_window=MAX_WINDOW,min_parent=MIN_PARENT)
    (out/'summary.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for n in ('nominations','reads','ref','fai','gff','out'):p.add_argument(n,type=Path)
    run(**vars(p.parse_args()))
