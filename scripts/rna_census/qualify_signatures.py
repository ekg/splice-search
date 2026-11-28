#!/usr/bin/env python3
"""Compile generic scanners separately from impg; exhaustively compare on small synthetic inputs."""
from collections import Counter
import fcntl
import gzip
import os
from pathlib import Path
import random
import subprocess
import tempfile
from heldout_inputs import H,O,R,S,put,j,sha,unit
from census_refine import rc

SRC=Path(__file__).with_name('signature_scan.cpp');PAR=S/'longitudinal/fragment_scan.cpp';T=R/'tools/rna-discovery-v2/signature-scan-v1'

def build():
    cfg={'source':sha(SRC),'parser':sha(PAR),'compiler':subprocess.check_output(['g++','--version'],text=True).splitlines()[0],'flags':['-std=c++17','-O3','-DNDEBUG','-lz']};lock=(T.parent/'signature-build.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    if not T.exists():
        d=Path(tempfile.mkdtemp(dir=T.parent,prefix='.signature-scan-'));subprocess.run(['g++',*cfg['flags'][:-1],str(SRC),'-o',d/'scan','-lz'],check=True);put(d/'complete.json',{'configuration':cfg,'binary_sha256':sha(d/'scan')},0o644);d.chmod(0o755);d.rename(T)
    r=j(T/'complete.json');assert r['configuration']==cfg and sha(T/'scan')==r['binary_sha256'];return r

def run(*args,yes=True):
    p=subprocess.run([T/'scan',*args],stdout=subprocess.PIPE,stderr=subprocess.PIPE,check=False);assert (p.returncode==0)==yes, str(p.stderr) if yes else 'accepted corrupt fixture'

def fixture(d):
    rng=random.Random(321906);random_word=lambda k:''.join(rng.choices('ACGT',k=k));s=random_word(63);s=min(s,rc(s));j1=random_word(62);j2=random_word(73);p=random_word(30);pal=j1[:31]+rc(j1[:31]);words={'J0':(j1,),'J1':(j2,),'J2':(pal,),'J3':(j1,j2),'P0':(p,)};fl=d/'words';fl.write_text('label\tword\n'+''.join(f'{k}\t{v}\n' for k,vs in words.items() for v in vs));arr=[p+j1,j1+j1,j2,rc(j2),j1[:31]+'N'+j1[31:],pal,rc(pal),p,j1[:30],j1[30:]];fa=d/'sample.fa';fa.write_text(''.join(f'>r{i}\n'+v[:11]+'\n'+v[11:]+'\n' for i,v in enumerate(arr)));run('fa',fl,fa,d/'fa');expect=lambda x:{k for k,vs in words.items() if any(v in x or rc(v) in x for v in vs)};expected={('r'+str(i)):expect(v) for i,v in enumerate(arr) if expect(v)};hits={n:set(v.split(',')) for _,n,v in (l.split('\t') for l in (d/'fa/hits.tsv').read_text().splitlines())};assert hits==expected;assert list(map(int,(d/'fa/counts.tsv').read_text().split()))==[len(arr),sum(map(len,arr)),len(hits)]
    seqs=[(j1,j1),(rc(j2),p),(j1[:31],j1[31:]),(j1,p),(j1+j2,j2),(pal,rc(pal))];qmask=[('I'*len(a),'I'*len(b)) for a,b in seqs];qmask[3]=('I'*12+'!'+'I'*(len(j1)-13),'I'*len(p));fps=[]
    for k in (0,1):
        fp=d/f'mate{k}.gz';fps.append(fp)
        with gzip.open(fp,'wt') as f:
            for i,(a,b) in enumerate(seqs):print(f'@test{i}/{k+1}',(a,b)[k],'+',qmask[i][k],sep='\n',file=f)
    run('fq',fl,*fps,d/'fq');cc=Counter();positive={}
    for i,seq in enumerate(seqs):
        h=set().union(*(expect(''.join(b if ord(q)>=53 else 'N' for b,q in zip(v,qual))) for v,qual in zip(seq,qmask[i])));cc.update(h)
        if any(k.startswith('J') for k in h):positive[i+1]=h
    rr={int(l.split('\t',1)[0]):set(l.split('\t')[-1].split(',')) for l in (d/'fq/positive.tsv').read_text().splitlines()};assert rr==positive;assert {k:int(v) for k,v in (l.split('\t') for l in (d/'fq/label-counts.tsv').read_text().splitlines())}=={k:cc[k] for k in words};assert list(map(int,(d/'fq/counts.tsv').read_text().split()))[:3]==[6,6,len(positive)];bad=d/'corrupt.gz';bad.write_bytes(fps[0].read_bytes()[:-7]);run('fq',fl,bad,fps[1],d/'bad',yes=False)
    other=random_word(63);other=min(other,rc(other));t=d/'tiles';t.write_text(s+'\n'+other+'\n');node=lambda v:int(''.join(str('ACGT'.index(b)) for b in v),4).to_bytes(16,'little');bn=d/'nodes';bn.write_bytes(bytes(16)+node(rc(s))+node(random_word(63)));run('tiles',t,bn,d/'found');assert (d/'found').read_text()=='1\t-1\n';return {'dual_strand_exact_FA_agreed':True,'multiword_model_and_both_mates_once':True,'no_mate_splicing_or_low_Q_bridge':True,'corrupt_gzip_rejected':True,'signed_dictionary_round_trip':True}

def main():
    assert __debug__ and os.environ['TMPDIR']==str(H);os.umask(0o022);b=build();os.umask(0o077);bind={'build':sha(T/'complete.json'),'fixture':sha(__file__)};u=unit('signature-scan-fixture-v1',bind,fixture);put(O/'signature-scan-fixture.json',{'binding':bind,'seal_sha256':sha(H/'signature-scan-fixture-v1/seal.json'),'binary_sha256':b['binary_sha256'],**u['checks']},0o644);print('RNA SIGNATURE EXACT-SCAN FIXTURE PASS',flush=True)

if __name__=='__main__':main()
