#!/usr/bin/env python3
"""Coding-frame compatibility from CDS annotation only (one GFF pass; no sequence, no protein claim).

For each frozen recurrent RNA model with a supported-DNA link, take the representative paired cut,
find every annotated CDS whose transcript covers the retained base on each arm, and compute that
base's offset in the transcript's CDS. Translation could continue across the junction only when
(donor offset + 1) mod 3 equals (acceptor offset) mod 3, for a donor and acceptor from different
genes. Exon coverage is reported separately so "not coding here" is distinguished from "not exonic".
"""
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
import csv
import fcntl
import gzip
import json
import os
from pathlib import Path
import sqlite3
import sys
from urllib.parse import unquote

HERE=Path(__file__).resolve().parent; REPO=HERE.parents[1]
sys.path.insert(0,str(HERE));sys.path.insert(0,str(REPO/'scripts'))
from splice_atlas.build import H,NAME,O,R,checked,j,put,sha,unit

GFF=R/'results/syng-flnc-v1/annotation/chm13.graph-path.gff3.gz'


def models(db):
    return list(db.execute('''SELECT DISTINCT c.id,c.unique_exonic_sense_pair_all_cuts,c.possible_exonic_sense_pairs
        FROM candidate c JOIN link l ON l.RNA=c.id JOIN dna d ON d.id=l.DNA
        WHERE c.RNA_evidence='recurrent_physical_split' AND d.tier IN ('paired_DNA_supported','split_supported_pair_geometry_not_testable')
        AND (l.same_cuts_and_insert=1 OR l.transcript_span=1) ORDER BY c.id'''))


def arms(db,mid):
    """Retained base adjacent to each cut: the upstream arm keeps the left side on '+', the
    downstream arm keeps the right side on '+'. Mirrors describe_rna.ends()."""
    chr1,s1,c1,chr2,s2,c2=db.execute('SELECT chr1,strand1,cut1_0,chr2,strand2,cut2_0 FROM representation WHERE model=? ORDER BY cut_no',(mid,)).fetchone()
    return [(chr1,(c1-1 if s1=='+' else c1),s1),(chr2,(c2 if s2=='+' else c2-1),s2)]


def scan(queries):
    """queries: {(chrom,base): key}. Returns CDS chains and exon gene sets for exactly those bases."""
    want=defaultdict(list)
    for c,b in queries:want[c].append(b)
    for c in want:want[c].sort()
    segs=defaultdict(list);meta={};exon=defaultdict(set)
    with gzip.open(GFF,'rt') as f:
        for line in f:
            if line[0]=='#':continue
            c,_,typ,a,b,_,st,_,attr=line.rstrip('\n').split('\t')
            if typ not in ('CDS','exon'):continue
            c=unquote(c).split('#')[-1];xs=want.get(c)
            if not xs:continue
            a0=int(a)-1;b0=int(b)
            i=bisect_left(xs,a0);k=bisect_right(xs,b0)
            if i==k:continue
            kv=dict(x.split('=',1) for x in attr.split(';') if '=' in x)
            if typ=='exon':
                gene=kv.get('gene')
                if gene and st in ('+','-'):
                    for x in xs[i:k]:exon[c,x].add(f'{gene}:{st}')
                continue
            parent=kv.get('Parent');gene=kv.get('gene')
            if not parent or not gene:continue
            for p in parent.split(','):
                segs[p].append((a0,b0,st,gene));meta.setdefault(p,gene)
    chains={}
    for parent,ss in segs.items():
        strand=ss[0][2]
        if any(s[2]!=strand for s in ss):continue
        ss.sort(key=lambda s:s[0] if strand=='+' else -s[1]);cum=0;chain=[]
        for a,b,st,g in ss:chain.append((a,b,st,cum));cum+=b-a
        chains[parent]={'gene':ss[0][3],'strand':strand,'chain':chain,'cds_len':cum}
    return chains,exon


FLIP={'+':'-','-':'+'}


def offset(chain,base):
    for a,b,st,cum in chain:
        if a<=base<b:return cum+((base-a) if st=='+' else (b-1-base))
    return None


def analyse(db):
    rows=models(db);q={}
    detail=[]
    for mid,label,possible in rows:
        ends=arms(db,mid)
        for i,(c,b,st) in enumerate(ends):q[c,b]=f'{mid}:{i}'
        detail.append((mid,label or possible,ends))
    chains,exon=scan(q)
    out=[]
    for mid,label,ends in detail:
        per={}
        # Orientation 0 keeps the read's 5'->3' order; orientation 1 is the reverse-complement
        # reading, so the downstream arm becomes the donor. Only the ordered pair is biological.
        for orient in (0,1):
            sts=[st if not orient else FLIP[st] for _,_,st in ends]
            hits=[]
            for i,(c,b,_) in enumerate(ends):
                for tid,info in chains.items():
                    o=offset(info['chain'],b)
                    if o is not None and info['strand']==sts[i]:hits.append((i,tid,info['gene'],o))
            a1=[h for h in hits if h[0]==0];a2=[h for h in hits if h[0]==1]
            donor,acceptor=(a1,a2) if orient==0 else (a2,a1);ok=[];tested=0
            for _,t1,g1,o1 in donor:
                for _,t2,g2,o2 in acceptor:
                    if g1==g2:continue
                    tested+=1
                    if (o1+1)%3==o2%3:ok.append(f'{g1}->{g2}')
            per[orient]=(len(a1),len(a2),tested,ok)
        a1,a2,tested,ok=per[0];b1,b2,bt,bok=per[1]
        tested+=bt;ok=ok+bok
        e1=exon.get((ends[0][0],ends[0][1]),());e2=exon.get((ends[1][0],ends[1][1]),())
        sense=lambda e,st:{g for g,ss in (x.rsplit(':',1) for x in e) if ss==st}
        out.append({'model':mid,'label':label,'arm1_CDS_transcripts':a1,'arm2_CDS_transcripts':a2,'arm1_CDS_transcripts_flipped':b1,'arm2_CDS_transcripts_flipped':b2,'arm1_exon_genes':len(e1),'arm2_exon_genes':len(e2),'arm1_sense_exon_genes':len(sense(e1,ends[0][2])),'arm2_sense_exon_genes':len(sense(e2,ends[1][2])),'arm1_antisense_exon_genes':len(sense(e1,FLIP[ends[0][2]])),'arm2_antisense_exon_genes':len(sense(e2,FLIP[ends[1][2]])),'label_pairs_tested':tested,'frame_compatible_pairs':len(ok),'frame_compatible_labels':';'.join(sorted(set(ok))) or '.'})
    return out


def main():
    assert __debug__ and os.environ['TMPDIR']==str(H);os.umask(0o077)
    lock=(H/'splice-search-coding-frame.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    seal=j(O/'splice-search-atlas.json');root=H/NAME;s=j(checked(root/'seal.json',seal['private_seal_sha256']));checked(root/'atlas.sqlite',s['files']['atlas.sqlite'])
    cfg={'atlas':s['files']['atlas.sqlite'],'gff':sha(GFF),'code':sha(__file__),'scope':'CDS-offset frame compatibility between annotated RefSeq transcripts on the two arms; representative cut only; annotation is not a protein measurement'}
    launch=O/('splice-search-coding-frame-launch-'+cfg['code'][:16]+'.json');put(launch,cfg,0o644)
    def work(d):
        db=sqlite3.connect('file:'+str(root/'atlas.sqlite')+'?mode=ro&immutable=1',uri=True);res=analyse(db);db.close()
        with (d/'frame.tsv').open('w') as f:
            w=csv.DictWriter(f,fieldnames=list(res[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(res)
        return {'models':len(res),'with_CDS_both_arms':sum(r['arm1_CDS_transcripts']>0 and r['arm2_CDS_transcripts']>0 for r in res),'with_exon_genes_both_arms':sum(r['arm1_exon_genes']>0 and r['arm2_exon_genes']>0 for r in res),'with_sense_exon_both_arms':sum(r['arm1_sense_exon_genes']>0 and r['arm2_sense_exon_genes']>0 for r in res),'with_CDS_both_arms_flipped':sum(r['arm1_CDS_transcripts_flipped']>0 and r['arm2_CDS_transcripts_flipped']>0 for r in res),'models_with_CDS_on_either_arm':sum(max(r['arm1_CDS_transcripts'],r['arm1_CDS_transcripts_flipped'])>0 or max(r['arm2_CDS_transcripts'],r['arm2_CDS_transcripts_flipped'])>0 for r in res),'models_frame_compatible':sum(r['frame_compatible_pairs']>0 for r in res),'label_pairs_tested':sum(r['label_pairs_tested'] for r in res),'frame_compatible_pairs':sum(r['frame_compatible_pairs'] for r in res)}
    u=unit('splice-search-coding-frame-v1',cfg,work);put(O/'splice-search-coding-frame.json',{'configuration':sha(launch),'private_seal_sha256':sha(H/'splice-search-coding-frame-v1'/'seal.json'),'tables':u['files'],**u['checks']},0o644);print('CDS FRAME COMPATIBILITY SEALED',u['checks'],flush=True)


if __name__=='__main__':main()
