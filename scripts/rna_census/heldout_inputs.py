#!/usr/bin/env python3
"""Prepare and seal the blinded non-overlapping RNA bucket. No DNA/caller/probe inputs."""
import csv
import fcntl
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time

REPO=Path(__file__).resolve().parents[2]; S=REPO/'scripts'; sys.path.insert(0,str(S))
from census_refine import fasta
from census_nominate import zmw
R=Path('/moosefs/erikg/fgfr3-tacc3'); H=R/'scratch/longitudinal-v1/host-private/rna-discovery-v2'; O=R/'results/rna-discovery-v2'
W=R/'indexes/syng/chm13-grch38-flnc-v1'; I=R/'indexes/fusion-census-v1/splice-hq-v1'; A=R/'results/syng-flnc-v1/annotation'; T=R/'tools/fusion-census-v1/census-walk'
REF=W/'inputs/references.fa'; FLNC=W/'inputs/flnc.fa'; GFF=A/'chm13.graph-path.gff3.gz'; FAI=A/'references.fa.fai'
PLAN=REPO/'notes/rna-first-heldout.md'; PY=sys.executable

def sha(p):
    with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

def j(p):return json.loads(Path(p).read_bytes())

def put(p,v,mode=0o600):
    text=(json.dumps(v,sort_keys=True,indent=2)+'\n').encode()
    if p.exists():assert p.read_bytes()==text,'sealed receipt conflict';return
    fd,name=tempfile.mkstemp(dir=p.parent)
    with os.fdopen(fd,'wb') as f:f.write(text);f.flush();os.fsync(f.fileno())
    os.chmod(name,mode);os.replace(name,p)

def digest_tree(d):return {str(p.relative_to(d)):sha(p) for p in sorted(d.rglob('*')) if p.is_file() and p!=d/'seal.json'}

def verify(d,bind):
    z=j(d/'seal.json');assert z['binding']==bind and digest_tree(d)==z['files'];return z

def unit(tag,bind,work):
    d=H/tag
    if d.exists():return verify(d,bind)
    tmp=Path(tempfile.mkdtemp(prefix='.'+tag+'-',dir=H));start=time.monotonic();info=work(tmp) or {}
    z={'binding':bind,'files':digest_tree(tmp),'seconds':round(time.monotonic()-start,2),'checks':info};put(tmp/'seal.json',z);tmp.rename(d);print('SEALED',tag,flush=True);return z

def command(tmp,name,*args):
    with (tmp/(name+'.log')).open('wb') as f:
        r=subprocess.run(['/usr/bin/time','-f','%e %M','-o',str(tmp/(name+'.time')),'--',*map(str,args)],stdout=f,stderr=f)
    if r.returncode:raise RuntimeError(f'{name} exit {r.returncode}; inspect private unit log')

def bucket(identifier):
    h=0xcbf29ce484222325
    for b in ('fusion-census-v1:'+identifier).encode('ascii'):h=((h^b)*1099511628211)&0xffffffffffffffff
    return h%100

def stat(p):
    s=p.stat();return s.st_dev,s.st_ino,s.st_size,s.st_mtime_ns

def main():
    assert __debug__ and subprocess.check_output(['findmnt','-n','-T',R,'-o','TARGET'],text=True).strip()=='/moosefs'
    os.umask(0o077);assert H.parent.stat().st_mode&0o077==0 and H.is_dir() and H.stat().st_mode&0o077==0
    assert len(os.sched_getaffinity(0))<=16 and os.environ['TMPDIR']==str(H) and os.statvfs(H).f_bavail*os.statvfs(H).f_frsize>50*1024**3
    lock=(H/'input.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    assert sha(T)=='9664cf01e1d9b1996f799ad76de9dc62796d0f5d63018ac8d748cb8c3fe5f5a0'
    assert sha(I/'manifest.json')=='3bd9c8eeed96c479e4a9615b0e8cbd427810cedecf11c0055c3b6a58dc961f52'
    import mappy
    m=j(I/'manifest.json');assert 'mappy '+mappy.__version__==m['mapper']
    paths=[T,FLNC,REF,GFF,FAI,I/'manifest.json',A/'gencode.v37.pc_transcripts.fa.gz',*sorted((W/'graph').glob('pan.*')),*(I/(a+'.mmi') for a in ('CHM13','GRCh38'))]
    assert len(list((W/'graph').glob('pan.*')))==6
    methods=[Path(__file__),PLAN,*[S/('census_'+k+'.py') for k in ('nominate','refine','splice_compare')]]
    before={p:stat(p) for p in paths+methods};hashes={str(p.relative_to(R)):sha(p) for p in paths}
    assert sha(FAI)==m['fai_sha256']
    for a in ('CHM13','GRCh38'):assert hashes[str((I/(a+'.mmi')).relative_to(R))]==m['assemblies'][a]['mmi_sha256']
    cfg={'stage':'unselected long RNA reads, hash bucket 1/100, no known targets','input_sha256':hashes,'methods_sha256':{str(p.relative_to(REPO)):sha(p) for p in methods},'prior_pilot_bucket':0,'wall_clock_deadline':None,'affinity':sorted(os.sched_getaffinity(0)),'phase_workers':12}
    put(O/'heldout-inputs.json',cfg,0o644);bind=sha(O/'heldout-inputs.json');print('INPUT IDENTITIES BOUND',flush=True)
    def walk(t):
        command(t,'walk',T,W/'graph/pan',REF,FLNC,t/'walk',100,1,12);w=j(t/'walk/walk.json');assert (w['mod'],w['bucket'],w['input_paths'],w['reference_paths'])==(100,1,15112246,220)
        z=set();bases=0
        for name,seq in fasta(t/'walk/sample.fa'):
            ident=zmw(name);assert ident not in z and bucket(ident)==1;z.add(ident);bases+=len(seq)
        assert len(z)==w['sample_paths'];return dict(molecules=len(z),bases=bases,checked_bucket=1,disjoint_from_bucket0=True)
    a=unit('b01-walk',bind,walk); wdir=H/'b01-walk/walk';n=a['checks']['molecules']
    def nominate(t):
        command(t,'nominate',PY,'-B',S/'census_nominate.py',wdir,GFF,t/'nominations');q=j(t/'nominations/summary.json');assert q['sample_ZMW']==q['sample_paths']==n
        return {'sample_paths':n,'nominated_molecules':q['nominated_ZMW']}
    wb=sha(H/'b01-walk/seal.json');unit('b01-graph',wb,nominate)
    for a in ('CHM13','GRCh38'):
        def mapping(t):
            command(t,'map',PY,'-B',S/'census_splice_compare.py','scan',I/(a+'.mmi'),wdir/'sample.fa',t/'align');q=j(t/'align/mapping.json');assert q['counts']['paths']==n and q['counts']['bases']==j(H/'b01-walk/seal.json')['checks']['bases']
            return q['counts']
        unit('b01-'+a,wb,mapping)
    assert before=={p:stat(p) for p in paths+methods},'input changed during run'
    units={k:sha(H/k/'seal.json') for k in ('b01-walk','b01-graph','b01-CHM13','b01-GRCh38')}
    put(O/'heldout-observations.json',{'inputs_sha256':bind,'sealed_units':units,'bucket_1_molecules':n,'full_reference_paths':220,'complete_library_discovery':False,'scope':'observations for blinded rescue test, not fusion counts'},0o644);print('HELDOUT OBSERVATIONS SEALED',n,flush=True)

if __name__=='__main__':main()
