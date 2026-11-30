#!/usr/bin/env python3
"""Scan the two 10x Multiome 3' GEX libraries for the frozen junction families.

Same assay as the eight-library WTS survey: the sealed family words, exact both-strand match,
every matching base Q20, one vote per fragment. Different library chemistry, but the same two
lung nodules that Personalis sequenced, so this tests the sequences rather than new material.
"""
from collections import defaultdict
import csv
import fcntl
import gzip
import json
import os
from pathlib import Path
import sqlite3
import subprocess
import sys

HERE=Path(__file__).resolve().parent; REPO=HERE.parents[1]
sys.path.insert(0,str(HERE));sys.path.insert(0,str(REPO/'scripts'))
from splice_atlas.build import H,O,R,j,put,sha,unit

GEX=R/"raw/Ulmert Lab UCLA 10x Multiome ATAC + GEX – lung nodules A + B/3' GEX"
LIBS={'10x_nodule_A':'lung-nodule-A_S5_L001','10x_nodule_B':'lung-nodule-B_S6_L001'}
PAIRS={'10x_nodule_A':'PER_S10','10x_nodule_B':'PER_S11'}
SCAN=R/'tools/rna-discovery-v2/signature-scan-v1/scan'
WTS=H/'full-short-RNA-series-v1/model-by-library.tsv.gz'
ATLAS=H/'splice-search-atlas-v1'
NFAM=109791


def files(prefix):return GEX/(prefix+'_R1_001.fastq.gz'),GEX/(prefix+'_R2_001.fastq.gz')


def labelcounts(p):
    out={}
    with p.open() as f:
        for line in f:
            k,v=line.rstrip('\n').split('\t');out[k]=int(v)
    return out


def main():
    assert __debug__ and os.environ['TMPDIR']==str(H);os.umask(0o077)
    lock=(H/'splice-search-10x.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    cfg={'inputs':{k:[str(x.relative_to(R)),x.stat().st_size] for k,v in LIBS.items() for x in files(v)},
         'families':NFAM,'scanner':sha(SCAN),'wts_matrix':sha(WTS),'atlas':j(O/'splice-search-atlas.json')['private_seal_sha256'],
         'code':sha(__file__),
         'assay':'exact both-strand family word within one mate, all matching bases Q20, one vote per fragment (union across mates)',
         'scope':'platform/preparation replication of frozen families in the two lung nodules; not independent material and not de novo discovery'}
    launch=O/('splice-search-10x-launch-'+cfg['code'][:16]+'.json');put(launch,cfg,0o644)

    def work(d):
        db=sqlite3.connect('file:'+str(ATLAS/'atlas.sqlite')+'?mode=ro&immutable=1',uri=True)
        words=d/'family-words.tsv';n=0
        with words.open('w') as f:
            f.write('label\tword\n')
            for fid,w in db.execute('SELECT family_id,word FROM family_word ORDER BY family_id'):
                assert len(w)>=15 and set(w)<=set('ACGT');f.write(f'{fid}\t{w}\n');n+=1
        assert n==NFAM,n
        ctx=defaultdict(set)
        with gzip.open(ATLAS/'family_contexts.tsv.gz','rt') as f:
            for r in csv.DictReader(f,delimiter='\t'):
                if r['proposing']=='1':ctx[r['model']].add(r['family_id'])
        cand=[r[0] for r in db.execute("SELECT id FROM candidate WHERE unique_exonic_sense_pair_all_cuts=? AND RNA_evidence='recurrent_physical_split'",('C19orf47|ZNF227',))]
        assert cand
        db.close()
        wts={}
        with gzip.open(WTS,'rt') as f:
            for r in csv.DictReader(f,delimiter='\t'):wts[r['id']]=r
        res={};detail={}
        for lib,prefix in LIBS.items():
            r1,r2=files(prefix);out=d/('scan-'+lib)
            subprocess.run([str(SCAN),'fq',str(words),str(r1),str(r2),str(out)],check=True)
            frag,qc,pos,b1,b2,q1,q2=map(int,(out/'counts.tsv').read_text().split())
            c=labelcounts(out/'label-counts.tsv')
            models={m:sum(c.get(fid,0) for fid in fs) for m,fs in ctx.items()}
            hit={m:v for m,v in models.items() if v}
            w=PAIRS[lib];whit={m for m,r in wts.items() if r.get(w+'_Q20_fragments','0') not in ('0','NA')}
            res[lib]={'fragments':frag,'qc_fragments':qc,'mate_bases':[b1,b2],'families_hit':sum(1 for k,v in c.items() if v),
                      'models_hit':len(hit),'models_hit_in_'+w:len(set(hit)&whit),'models_hit_in_'+w+'_only':len(whit-set(hit)),
                      'models_hit_here_only':len(set(hit)-whit)}
            detail[lib]={m:{'families_hit':sum(1 for fid in ctx.get(m,()) if c.get(fid,0)),'fragments':sum(c.get(fid,0) for fid in ctx.get(m,()))} for m in cand}
            print(f'{lib}: fragments={frag} qc={qc} families_hit={res[lib]["families_hit"]} models_hit={len(hit)}',flush=True)
        with (d/'counts.json').open('w') as f:json.dump({k:v for k,v in res.items()},f,indent=1)
        return {'libraries':res,'candidate_models':detail,'words':n,'models_with_proposing_family':len(ctx)}
    u=unit('splice-search-10x-v1',cfg,work)
    put(O/'splice-search-10x.json',{'configuration':sha(launch),'private_seal_sha256':sha(H/'splice-search-10x-v1'/'seal.json'),'tables':u['files'],**u['checks']},0o644)
    print('10x JUNCTION SCAN SEALED',json.dumps(u['checks'])[:700],flush=True)


if __name__=='__main__':main()
