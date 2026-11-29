#!/usr/bin/env python3
"""Read-level ORF test for frozen junction candidates. Private per-molecule rows stay on the host.

For each molecule that supported a frozen candidate, locate the bridge in the original block FASTA,
take the read's own 5'->3' orientation, and ask whether an open reading frame runs downstream of the
junction and whether an in-frame ATG survives upstream. A random-offset null inside the same read
gives the chance baseline for that sequence. No peptide, no ribosome, no protein claim.
"""
from collections import Counter, defaultdict
import csv
import fcntl
import gzip
import hashlib
import json
import os
from pathlib import Path
import random
import sqlite3
import sys

HERE=Path(__file__).resolve().parent; REPO=HERE.parents[1]
sys.path.insert(0,str(HERE));sys.path.insert(0,str(REPO/'scripts'))
from splice_atlas.build import H,NAME,O,checked,j,put,sha,unit
from census_refine import rc

ORDER='TCAG'; AA=('FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG')
assert len(AA)==64
CODON={ORDER[a]+ORDER[b]+ORDER[c]:AA[16*a+4*b+c] for a in range(4) for b in range(4) for c in range(4)}
assert len(CODON)==64 and CODON['ATG']=='M' and {k for k,v in CODON.items() if v=='*'}=={'TAA','TAG','TGA'}
STOPS={'TAA','TAG','TGA'}; RANDOM_OFFSETS=60; MIN_OPEN=30; LONG_OPEN=50


def translate(s):
    return ''.join(CODON.get(s[3*i:3*i+3],'X') for i in range(len(s)//3))


def downstream_open(seq,junction):
    """Codons translated before the first in-frame stop, counting from the junction's codon."""
    start=junction-junction%3
    if start<0:return 0
    a=translate(seq[start:]);k=a.find('*')
    return len(a) if k<0 else k


def upstream_atg(seq,junction,max_codons=400):
    """Distance in codons to the nearest upstream in-frame ATG with no stop in between, else 0."""
    s=junction-junction%3
    for k in range(1,max_codons+1):
        p=s-3*k
        if p<0:break
        cod=seq[p:p+3]
        if cod in STOPS:break
        if cod=='ATG':return k
    return 0


def junction_in_read(seq,word):
    """(offset,strand) when the bridge occurs exactly once in either orientation."""
    hits=sorted([(i,1) for i in _all(seq,word)]+[(i,-1) for i in _all(seq,rc(word))])
    return hits[0] if len(hits)==1 else None


def _all(seq,w):
    i=seq.find(w);out=[]
    while i>=0:out.append(i);i=seq.find(w,i+1)
    return out


def acceptor_start(offset,word):
    """0-based read index of the first base after the bridge's second arm (insert included)."""
    return offset+31+len(word)-62


def best_of_three(seq,junction):
    """Longest open run from the junction over the three possible phases."""
    return max(downstream_open(seq,junction+p) for p in range(3) if junction+p<len(seq))


def null_rate(seq,junction,rng):
    """Same-read baseline: random offsets, both the arbitrary phase and best-of-three."""
    k=t=k30=k50=t3=0
    for _ in range(RANDOM_OFFSETS):
        jj=rng.randrange(0,max(1,len(seq)-90))
        if jj==junction:continue
        t+=1;k+=downstream_open(seq,jj)>=MIN_OPEN
        b=best_of_three(seq,jj);t3+=1;k30+=b>=MIN_OPEN;k50+=b>=LONG_OPEN
    return k,t,k30,k50,t3


def read_fasta(p):
    name=None;chunks=[]
    with p.open() as f:
        for line in f:
            if line[0]=='>':
                if name is not None:yield name,''.join(chunks)
                name=line[1:].split()[0]
                if '#' in name:name=name.split('#',2)[-1]
                if name.endswith('/ccs'):name=name[:-4]
                chunks=[]
            else:chunks.append(line.strip())
    if name is not None:yield name,''.join(chunks)


def find_blocks(names):
    """name -> block tag, from the per-block flow tables; the FASTA is never scanned twice."""
    want=set(names);out={};cin=j(H/'full-v1/input/complete.json');seen=0
    for c in cin['chunks']:
        p=H/'full-v1/CHM13'/c['tag']/'flow.tsv.gz';assert sha(p)==j(H/'full-v1/CHM13'/c['tag']/'seal.json')['files']['flow.tsv.gz']
        with gzip.open(p,'rt') as f:
            for row in csv.DictReader(f,delimiter='\t'):
                name=row['path'].split('#',2)[-1]
                if name.endswith('/ccs'):name=name[:-4]
                seen+=1
                if name in want:assert out.setdefault(name,c['tag'])==c['tag']
    assert seen==cin['paths']==15112246
    return out


def candidates(db):
    rows=list(db.execute('''SELECT DISTINCT c.id,c.unique_exonic_sense_pair_all_cuts,c.geometry,c.N_split_ZMW,
        group_concat(DISTINCT d.tier) FROM candidate c JOIN link l ON l.RNA=c.id LEFT JOIN dna d ON d.id=l.DNA
        WHERE c.RNA_evidence='recurrent_physical_split' AND (l.same_cuts_and_insert=1 OR l.transcript_span=1) GROUP BY c.id'''))
    ids={r[0] for r in rows}
    direct={r[0] for r in db.execute("SELECT DISTINCT RNA FROM link WHERE same_cuts_and_insert=1 AND transcript_span=0")}&ids
    span={r[0] for r in db.execute("SELECT DISTINCT RNA FROM link WHERE transcript_span=1 AND same_cuts_and_insert=0")}&ids
    assert len(direct|span)==len(ids)==len(direct)+len(span)
    return [(mid,label,geom,n,tier,'direct_genomic' if mid in direct else 'splice_compatible') for mid,label,geom,n,tier in rows]


def jl(p):
    with gzip.open(p,'rt') as f:
        for line in f:yield json.loads(line)


def run(d,rows,words,support):
    counts=Counter();by=defaultdict(list)
    for mid,label,geom,n,tier,rule in rows:
        for zmw,wl in support.get(mid,()):by[mid].append((zmw,wl))
    blocks=find_blocks({z for v in by.values() for z,_ in v})
    todo=defaultdict(list)
    for mid,items in by.items():
        for zmw,wl in items:todo[blocks[zmw]].append((zmw,mid,wl))
    out=[]
    for tag in sorted(todo):
        need={z:(m,w) for z,m,w in todo[tag]};p=H/'full-v1/input'/(tag+'.fa');assert p.exists()
        for name,seq in read_fasta(p):
            if name not in need:continue
            mid,wl=need.pop(name);w=words[wl];hit=junction_in_read(seq,w)
            rec={'model':mid,'zmw':name,'read_bases':len(seq),'word_id':wl}
            if hit is None:
                counts['bridge_not_unique_in_read']+=1;out.append({**rec,'status':'bridge_not_unique_in_read'});continue
            off,sign=hit;junction=acceptor_start(off,w)
            op=downstream_open(seq,junction);atg=upstream_atg(seq,junction);best=best_of_three(seq,junction)
            k,t,nb30,nb50,nb3=null_rate(seq,junction,random.Random(int(hashlib.sha256(name.encode()).hexdigest()[:16],16)))
            rsq=rc(seq);junction_rc=len(seq)-junction
            oprc=downstream_open(rsq,junction_rc);atgrc=upstream_atg(rsq,junction_rc)
            assert 0<=op<=len(seq)//3 and 0<=oprc<=len(seq)//3 and junction+1<=len(seq)
            out.append({**rec,'status':'ok','acceptor_start_0':junction,'read_strand':sign,'open_codons_downstream':op,'upstream_ATG_codons':atg,'open_codons_downstream_other_strand':oprc,'upstream_ATG_other_strand':atgrc,'open_codons_best_of_three':best,'null_open30':k,'null_trials':t,'null_best30':nb30,'null_best50':nb50,'null_best_trials':nb3})
            counts['analysed']+=1
            if not need:break
        counts['names_missing_from_block']+=len(need)
    with (d/'per-molecule.tsv').open('w') as f:
        cols=sorted({k for r in out for k in r});w=csv.DictWriter(f,fieldnames=cols,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(out)
    summary=[]
    for mid,label,geom,n,tier,rule in rows:
        xs=[r for r in out if r['model']==mid and r['status']=='ok'];miss=[r for r in out if r['model']==mid and r['status']!='ok']
        ok=[r for r in xs if r['open_codons_downstream']>=MIN_OPEN];long=[r for r in xs if r['open_codons_downstream']>=LONG_OPEN];atg=[r for r in xs if r['upstream_ATG_codons'] and r['open_codons_downstream']>=MIN_OPEN]
        bok=[r for r in xs if r['open_codons_best_of_three']>=MIN_OPEN];blong=[r for r in xs if r['open_codons_best_of_three']>=LONG_OPEN]
        rcok=[r for r in xs if r['open_codons_downstream_other_strand']>=MIN_OPEN];rclong=[r for r in xs if r['open_codons_downstream_other_strand']>=LONG_OPEN]
        summary.append({'model':mid,'label':label,'geometry':geom,'DNA_tier':tier,'DNA_link_rule':rule,'supporting_molecules_declared':n,'supporting_molecules':len({z for z,_ in by[mid]}),'sequences_recovered':len(xs),'bridge_not_unique':len(miss),'open_downstream_ge30aa':len(ok),'open_downstream_ge50aa':len(long),'upstream_ATG_and_open_ge30aa':len(atg),'median_open_codons_downstream':sorted(r['open_codons_downstream'] for r in xs)[len(xs)//2] if xs else 'NA','open_best_of_three_ge30aa':len(bok),'open_best_of_three_ge50aa':len(blong),'null_best30':sum(r['null_best30'] for r in xs),'null_best50':sum(r['null_best50'] for r in xs),'null_best_trials':sum(r['null_best_trials'] for r in xs),'open_downstream_ge30aa_other_strand':len(rcok),'open_downstream_ge50aa_other_strand':len(rclong),'null_open30':sum(r['null_open30'] for r in xs),'null_trials':sum(r['null_trials'] for r in xs)})
    with (d/'model-summary.tsv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(summary[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(summary)
    assert len(summary)==len(rows) and sum(r['supporting_molecules'] for r in summary)==sum(len({z for z,_ in v}) for v in by.values())
    return {'models':len(summary),'supporting_molecules':sum(r['supporting_molecules'] for r in summary),'sequences_recovered':sum(r['sequences_recovered'] for r in summary),'open_downstream_ge30aa':sum(r['open_downstream_ge30aa'] for r in summary),'open_downstream_ge50aa':sum(r['open_downstream_ge50aa'] for r in summary),'upstream_ATG_and_open_ge30aa':sum(r['upstream_ATG_and_open_ge30aa'] for r in summary),'null_open30':sum(r['null_open30'] for r in summary),'null_trials':sum(r['null_trials'] for r in summary),'open_downstream_ge30aa_other_strand':sum(r['open_downstream_ge30aa_other_strand'] for r in summary),'open_downstream_ge50aa_other_strand':sum(r['open_downstream_ge50aa_other_strand'] for r in summary),'open_best_of_three_ge30aa':sum(r['open_best_of_three_ge30aa'] for r in summary),'open_best_of_three_ge50aa':sum(r['open_best_of_three_ge50aa'] for r in summary),'null_best30':sum(r['null_best30'] for r in summary),'null_best50':sum(r['null_best50'] for r in summary),'null_best_trials':sum(r['null_best_trials'] for r in summary),'models_with_any_open50':sum(r['open_downstream_ge50aa']>0 for r in summary),'models_with_any_open50_other_strand':sum(r['open_downstream_ge50aa_other_strand']>0 for r in summary),**dict(counts)}


def main():
    assert __debug__ and os.environ['TMPDIR']==str(H);os.umask(0o077)
    lock=(H/'splice-search-coding-v1.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    seal=j(O/'splice-search-atlas.json');root=H/NAME;s=j(checked(root/'seal.json',seal['private_seal_sha256']));checked(root/'atlas.sqlite',s['files']['atlas.sqlite'])
    db=sqlite3.connect('file:'+str(root/'atlas.sqlite')+'?mode=ro&immutable=1',uri=True);rows=candidates(db);db.close()
    words={};support=defaultdict(list)
    for a in jl(H/'full-postfreeze-assays-v2/assays.jsonl.gz'):
        if a.get('roles') and 'bridge' in a['roles']:assert words.setdefault(a['id'],a['word'])==a['word']
    for mid,z,wl,route,reasons in jl(H/'full-RNA-catalogue-v1/screened-observations.jsonl.gz'):
        if not reasons:support[mid].append((z,wl))
    cfg={'atlas_private_seal':seal['private_seal_sha256'],'code':sha(__file__),'scope':'read-level ORF geometry for frozen recurrent RNA models with a compatible supported-DNA link; per-read random-offset null','random_offsets':RANDOM_OFFSETS,'min_open_codons':MIN_OPEN}
    launch=O/('splice-search-coding-launch-'+cfg['code'][:16]+'.json');put(launch,cfg,0o644);u=unit('splice-search-coding-v1',cfg,lambda d:run(d,rows,words,support))
    put(O/'splice-search-coding.json',{'configuration':sha(launch),'private_seal_sha256':sha(H/'splice-search-coding-v1'/'seal.json'),'tables':u['files'],**u['checks']},0o644);print('READ-LEVEL ORF ANALYSIS SEALED',flush=True)


def self_test():
    acgt=lambda n,seed:''.join(random.Random(seed+i).choice('ACGT') for i in range(n))
    coding='ATG'+'GCT'*120;pre=acgt(30,1);seq=pre+coding
    assert downstream_open(seq,36)==(len(seq)-36)//3
    assert best_of_three(seq,36)>=downstream_open(seq,36)
    assert downstream_open(acgt(30,3)+'ATG'+'TAA'+'GCT'*30,33)==0
    assert downstream_open(coding,0)==len(coding)//3==121
    assert 'X' not in translate(acgt(30,5))
    w=acgt(31,6)+'GGG'+acgt(31,7)
    assert junction_in_read('TTTT'+w+'CCCC',w)==(4,1) and junction_in_read('TTTT'+rc(w)+'CCCC',w)==(4,-1)
    assert junction_in_read('T'*10,w) is None and junction_in_read(w+w,w) is None
    assert acceptor_start(4,w)==4+31+3
    assert upstream_atg(acgt(30,8)+'ATG'+'GCT'*20,93)==21
    assert upstream_atg('TAA'+'GCT'*20,63)==0
    assert 0<=downstream_open(acgt(200,11),97)<=34
    print('coding self-test: ok')


if __name__=='__main__':
    if '--self-test' in sys.argv:self_test()
    else:main()
