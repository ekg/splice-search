#!/usr/bin/env python3
"""A conservative, splice-alignment-seeded RNA rescue. Inputs contain no DNA/known fusion targets.
This is an opportunity test, not a fusion caller: distinguish a mapper pair, a base model,
a reference-screened crossing word, and recurrence on separate ZMWs.
"""
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess

from heldout_inputs import S, sha
from census_nominate import Exons, zmw
from census_refine import Genome, canonical, compact, fasta, rc, resolve, splice_models
from census_splice_compare import PHYS, pairs, read_alns
from census_pilot_review import same_boundary

K=63
AXES=('CHM13','GRCh38')
BIN=('100-149','150-249','250+')

def aset(name):return name.split('#',1)[0]
def canon(seq):return min(seq,rc(seq))
def arm_bin(n):return BIN[0] if n<150 else BIN[1] if n<250 else BIN[2]

def blocks(h):
    """Contiguous aligned M/=/X runs in native query and forward-reference coordinates."""
    fw=h.s=='+'; q=h.q0 if fw else h.q1;r=h.r0
    for n,op in re.findall(r'(\d+)([MIDNSHP=X])',h.cigar):
        n=int(n)
        if op in 'M=X':
            yield (q if fw else q-n, q+n if fw else q, r,r+n)
        if op in 'M=XI':q+=n if fw else -n
        if op in 'M=XND':r+=n
        if op not in 'MIDN=X':raise ValueError('unexpected clip in mapper core')
    assert q==(h.q1 if fw else h.q0) and r==h.r1

def anchor(h,seq,ref,edge,left):
    """Closest exact contiguous 63 bases, within 96 bp of the inner *exclusive* boundary."""
    options=[]
    for q0,q1,r0,r1 in blocks(h):
        begin=max(q0,edge-K-96 if left else edge);end=min(q1-K,edge-K if left else edge+96)
        for i in range(begin,end+1):
            ref0=r0+i-q0 if h.s=='+' else r1-(i-q0)-K
            options.append((abs(edge-(i+K if left else i)),i,ref0))
    for _,i,p in sorted(options):
        s=seq[i:i+K]
        if set(s)<=set('ACGT') and ref.get(h.c,p,p+K)==(s if h.s=='+' else rc(s)):
            return i,p,s
    return None

def compatible(l,r,x,y):
    return (l.c.rsplit('#',1)[-1],l.s,r.c.rsplit('#',1)[-1],r.s)==(x.c.rsplit('#',1)[-1],x.s,y.c.rsplit('#',1)[-1],y.s) and abs(l.q1-x.q1)<=30 and abs(r.q0-y.q0)<=30

def path_hits(p,names):
    with gzip.open(p,'rt') as f:return {name:hits for name,hits in read_alns(f) if name in names}

def literal(binary,patterns,reference,out,lengths):
    """All overlapping starts, both strands and non-ACGT resets; check every assessed reference path."""
    out.mkdir();ws=sorted({canon(w) for w in patterns});counts=defaultdict(Counter)
    if not ws:return counts
    inp=out/'words';inp.write_text(''.join(w+'\n' for w in ws));dst=out/'counts';plen=out/'lengths'
    subprocess.run([binary,inp,reference,dst,plen],check=True)
    with plen.open() as f:rows=[(k,int(n)) for k,n in csv.reader(f,delimiter='\t')]
    assert len(rows)==len(lengths) and dict(rows)==lengths
    with dst.open() as f:
        for i,axis,n in csv.reader(f,delimiter='\t'):counts[ws[int(i)]][axis]=int(n)
    return counts

def transcript_fasta(src,dst):
    """Transform to synthetic, unique path headers for the exact counter; no joining transcript entries."""
    lengths={};name=None
    with (gzip.open if src.suffix=='.gz' else open)(src,'rt') as f,dst.open('w') as o:
        for row in f:
            if row.startswith('>'):
                name=f'PC#0#{len(lengths)}';lengths[name]=0;print('>'+name,file=o)
            else:
                assert name is not None;s=row.strip();lengths[name]+=len(s);print(s,file=o)
    assert lengths and min(lengths.values())>0;return lengths

def evaluate(reads,refpath,fai,gff,pc,align,nominations,binary,out):
    out.mkdir(); ref=Genome(refpath,fai); lengths={k:v[0] for k,v in ref.ix.items()}; names=set()
    with (align['CHM13']/'split-pairs.tsv').open() as f:
        for m in csv.DictReader(f,delimiter='\t'):
            if m['class'] in PHYS:names.add(m['path'])
    by=defaultdict(list)
    with nominations.open() as f:
        for g in csv.DictReader(f,delimiter='\t'):
            if g['path'] in names and g['class'] in PHYS:by[g['path']].append(g)
    paf={a:path_hits(align[a]/'hits.paf.gz',names) for a in AXES};seqs={n:s for n,s in fasta(reads) if n in names};assert set(seqs)==names==set(paf['CHM13'])
    paths={i:n for i,n in enumerate(lengths,1)};idx={n:i for i,n in paths.items()};ex=Exons(gff,paths);needs=set();rows=[];pending=[]
    for n,seq in seqs.items():
        ch=paf['CHM13'][n]; gr=paf['GRCh38'].get(n,[]); gp=list(pairs(gr))
        for kind,l,r in pairs(ch):
            if kind not in PHYS:continue
            a,b=l.q1,r.q0; m={'left_path':l.c,'right_path':r.c,'left_strand':l.s,'right_strand':r.s,'left_q1':a,'right_q0':b}
            matched=any(same_boundary(g,m) for g in by[n]); short=min(l.q1-l.q0,r.q1-r.q0)
            row={'path':n,'zmw':zmw(n),'class':kind,'shorter_mapped_arm':short,'bin':arm_bin(short),'graph_compatible':bool(matched),'status':'no_other_axis_pair'};rows.append(row)
            alt=[(x,y) for k,x,y in gp if k in PHYS and compatible(l,r,x,y)]
            if not alt:continue
            la=anchor(l,seq,ref,min(a,b),True);ra=anchor(r,seq,ref,max(a,b),False)
            if not la or not ra:row['status']='no_close_exact_anchors';continue
            i,p,wl=la;j,q,wr=ra;cl=i+K//2;cr=j+K//2
            if any(h.qualified and h.q0<=cl<=cr<h.q1 for h in ch+gr):row['status']='single_alignment_competes';continue
            if not any(x.project(cl) is not None and y.project(cr) is not None for x,y in alt):row['status']='alternate_axis_does_not_place_query_centres';continue
            gl=ex.at(idx[l.c],p+K//2); grr=ex.at(idx[r.c],q+K//2);needs.update((l.c,g) for g in gl);needs.update((r.c,g) for g in grr)
            g={'left_q_end0':i+K,'right_q_start0':j,'left_path':l.c,'left_strand':l.s,'left_ref_edge0':p+(K if l.s=='+' else 0),'right_path':r.c,'right_strand':r.s,'right_ref_edge0':q+(0 if r.s=='+' else K),'left_genes':','.join(gl) or '.','right_genes':','.join(grr) or '.'}
            pending.append((row,g,wl,wr));row['status']='anchors_pending'
    models,_=splice_models(gff,needs); projected=[]; words={w for _,_,l,r in pending for w in (l,r)}
    for row,g,wl,wr in pending:
        seq=seqs[row['path']];status,alts,detail=resolve(g,seq,ref,models);window=None
        if alts:
            rep=alts[0];key=compact(alts);row['model']='M'+hashlib.sha256(key.encode()).hexdigest()[:24];row['equivalent_cuts']=alts
            for i,j,lc,rcut,ins in detail[1]:
                t=g['left_path'],g['left_strand'],lc,g['right_path'],g['right_strand'],rcut,ins
                if canonical(*t)!=rep:continue
                assert seq[i:j]==ins
                if i>=31 and len(seq)-j>=31 and len(ins)<=30:
                    w=seq[i-31:j+31];window=canon(w) if set(w)<=set('ACGT') else None
                break
        if window:words.add(window)
        projected.append((row,status,wl,wr,window))
    ref.close();gen=literal(binary,words,refpath,out/'genomic',lengths);windows={w for *_,w in projected if w};pcs=transcript_fasta(pc,out/'transcripts.fa');trans=literal(binary,windows,out/'transcripts.fa',out/'spliced',pcs)
    for row,st,wl,wr,w in projected:
        if any(gen[canon(s)]['CHM13#0']!=1 for s in (wl,wr)):row['status']='nonunique_genome_anchor';continue
        if st!='local_exact_model':row['status']=st;continue
        if not w:row['status']='window_unassessable_or_long_insert';continue
        row['word']=w
        if sum(trans[w].values()):row['status']='ordinary_spliced_word';continue
        if sum(gen[w].values()):row['status']='ordinary_genomic_word';continue
        row['status']='source_checked_split_for_review'
    bins={k:Counter() for k in BIN}; reasons=Counter(); obs=defaultdict(set); new=defaultdict(set)
    for r in rows:
        b=bins[r['bin']];b['mapper_pairs']+=1;b['graph_compatible']+=int(r['graph_compatible']);passed=r['status']=='source_checked_split_for_review';b['graph_or_checked_rescue']+=int(r['graph_compatible'] or passed);b['additional_checked_pairs']+=int(not r['graph_compatible'] and passed);reasons[r['status']]+=1
        if passed:
            obs[r['model']].add(r['zmw'])
            if not r['graph_compatible']:new[r['model']].add(r['zmw'])
    assert sum(reasons.values())==len(rows) and all(v['graph_or_checked_rescue']==v['graph_compatible']+v['additional_checked_pairs']<=v['mapper_pairs'] for v in bins.values() if v)
    with gzip.open(out/'private-pair-evidence.jsonl.gz','wt',compresslevel=1) as f:
        for r in rows:f.write(json.dumps(r,separators=(',',':'))+'\n')
    report={'unit':'physical mapper pairs on individual RNA paths; baseline is graph nomination compatibility, not a validated call','shorter_mapped_arm_bins':{k:dict(v) for k,v in bins.items()},'status_pairs':dict(reasons),'mapper_physical_paths':len(names),'qualified_exact_models':len(obs),'qualified_models_with_2plus_ZMW':sum(len(z)>=2 for z in obs.values()),'models_with_additional_qualified_observation':len(new),'additional_distinct_ZMW':len(set().union(*new.values())),'reference_path_counts':dict(Counter(aset(n) for n in lengths)),'spliced_reference_entries':len(pcs),'reference_scope':'CHM13 and GRCh38 contiguous paths and supplied transcript entries, not all ordinary RNAs or cDNA artefact exclusion'}
    (out/'report.json').write_text(json.dumps(report,sort_keys=True,indent=2)+'\n');return rows,report
