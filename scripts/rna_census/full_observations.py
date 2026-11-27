#!/usr/bin/env python3
"""Splice-aware discovery observations for *all* original FLNC reads. No seed, gene or DNA shortlist.
Spool contiguous input blocks once. Load each immutable splice index once per uninterrupted run.
An observed mapper split, a graph nomination and a verified RNA junction are different units.
"""
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
import fcntl
import gc
import gzip
import hashlib
from itertools import islice, groupby
import os
from pathlib import Path
import shutil
import tempfile
import threading
import time

import mappy
from heldout_inputs import FLNC,H,I,O,R,S,PLAN,sha,j,put,stat,digest_tree,verify,fasta
from census_splice_compare import Aln,pairs,PHYS,EDGE_COLS

F=H/'full-v1'; BLOCK=150000; TOTAL=15112246; THREADS=12

def check_previous():
    accepted=O/'heldout-acceptance.json';assert sha(accepted)=='58c4047e7372c9779e9b7fe6adf3ecfc55aaf56559447a7d8ce2f739144774c1'
    a=j(accepted);assert a['synthetic_and_increment_passed'] and a['control_recovered_on_heldout'] and a['rescue_sha256']==sha(O/'heldout-rescue.json') and a['observations_sha256']==sha(O/'heldout-observations.json');return a

def make_chunks(config):
    d=F/'input';d.mkdir(exist_ok=True);before=stat(FLNC);original=j(O/'heldout-inputs.json')['input_sha256'][str(FLNC.relative_to(R))]
    if (d/'complete.json').exists():
        z=j(d/'complete.json');assert z['config']==config and z['input_sha256']==original==sha(FLNC) and z['paths']==TOTAL;return z
    assert shutil.disk_usage(F).free>200*1024**3
    chunks=[];total=bases=0;all_bytes=hashlib.sha256();movies={}
    with FLNC.open('rb') as f:
        while True:
            tag=f'S{len(chunks):04d}';target=d/(tag+'.fa')
            # Never overwrite an existing block on resume; re-read the original and compare its byte hash.
            exists=target.exists();out=None if exists else tempfile.NamedTemporaryFile(mode='wb',dir=d,prefix='.'+tag+'-',delete=False)
            n=b=0;digest=hashlib.sha256()
            try:
                for _ in range(BLOCK):
                    hdr=f.readline()
                    if not hdr:break
                    seq=f.readline();assert hdr.startswith(b'>CDC001_AprFemur_FLNC#0#') and hdr.endswith(b'\n') and seq.endswith(b'\n') and not seq.startswith(b'>')
                    s=seq.rstrip(b'\r\n');assert s and not (b' ' in s or b'\t' in s)
                    movie,hole,_=hdr.rstrip().split(b'#0#',1)[1].split(b'/',2);assert movie and hole.isdigit();i=int(hole);assert 0<=i<2**30
                    arr=movies.setdefault(movie,bytearray());k=i>>3;mask=1<<(i&7)
                    if k>=len(arr):arr.extend(b'\0'*(k+1-len(arr)))
                    assert not arr[k]&mask,'duplicate source molecule';arr[k]|=mask
                    for v in (hdr,seq):
                        digest.update(v);all_bytes.update(v)
                        if out:out.write(v)
                    n+=1;b+=len(s)
            finally:
                if out:out.flush();os.fsync(out.fileno());out.close()
            if n==0:
                if out:Path(out.name).unlink()
                assert not exists;break
            h=digest.hexdigest()
            if out:os.rename(out.name,target)
            assert sha(target)==h;chunks.append(dict(tag=tag,first_path0=total,paths=n,bases=b,sha256=h));total+=n;bases+=b
    assert total==TOTAL==sum(int.from_bytes(a,'little').bit_count() for a in movies.values()) and original==all_bytes.hexdigest() and before==stat(FLNC)
    assert all(c['first_path0']==i*BLOCK and (i==len(chunks)-1 or c['paths']==BLOCK) for i,c in enumerate(chunks))
    z={'config':config,'input_sha256':original,'paths':total,'bases':bases,'zero_duplicate_movie_holes':True,'chunks':chunks};put(d/'complete.json',z);return z

def records(a,name,seq,buf):
    hs=[]; lines=[]
    for h in a.map(seq,buf=buf):
        hs.append(Aln(h.ctg,'+' if h.strand==1 else '-',h.q_st,h.q_en,h.r_st,h.r_en,h.mapq,h.mlen,h.blen,h.cigar_str));lines.append(f'{name}\t{len(seq)}\t{h}\tNM:i:{h.NM}\n')
    return name,len(seq),hs,''.join(lines),list(pairs(hs))

def heldout(axis):
    # Only a regression oracle AFTER mapping a read; no exclusion by membership.
    d=H/('b01-'+axis)/'align';pool={}
    with gzip.open(d/'flow.tsv.gz','rt') as f:
        for r in csv.DictReader(f,delimiter='\t'):pool[r['path']]=hashlib.sha256(b'').digest()
    with gzip.open(d/'hits.paf.gz','rb') as f:
        for key,ls in groupby(f,key=lambda l:l.split(b'\t',1)[0]):
            k=key.decode();assert k in pool;h=hashlib.sha256();h.update(b''.join(ls));pool[k]=h.digest()
    assert len(pool)==j(O/'heldout-observations.json')['bucket_1_molecules'];return pool

def map_axis(axis,z,config):
    mpath=I/(axis+'.mmi');before=stat(mpath);assert sha(mpath)==j(I/'manifest.json')['assemblies'][axis]['mmi_sha256']
    root=F/axis;root.mkdir(exist_ok=True);mm=mappy.Aligner(str(mpath),preset='splice:hq',best_n=5,n_threads=THREADS);assert mm and len(mm.seq_names)==j(I/'manifest.json')['assemblies'][axis]['paths']
    oracle=heldout(axis);tls=threading.local();sums=Counter();seals={}
    def mapper(item):
        if not hasattr(tls,'buf'):tls.buf=mappy.ThreadBuffer()
        return records(mm,*item,tls.buf)
    with ThreadPoolExecutor(max_workers=THREADS) as pool:
        for c in z['chunks']:
            tag=c['tag'];src=F/'input'/(tag+'.fa');dest=root/tag;bind={'config':config,'axis':axis,'input':c};assert sha(src)==c['sha256']
            if dest.exists():unit=verify(dest,bind)
            else:
                t=Path(tempfile.mkdtemp(dir=root,prefix='.'+tag+'-'));stats=Counter(paths=0,bases=0,physical_pairs=0,physical_paths=0,hits=0,heldout_reproduced=0);start=time.monotonic();stamp=stat(src)
                with gzip.open(t/'hits.paf.gz','wt',compresslevel=1) as pa,gzip.open(t/'flow.tsv.gz','wt',compresslevel=1) as fl,(t/'split-pairs.tsv').open('w') as ef:
                    ew=csv.writer(ef,delimiter='\t',lineterminator='\n');ew.writerow(EDGE_COLS);print('path\tbases\thits\thq_hits\tadjacent_pairs\tphysical_pairs',file=fl)
                    it=fasta(src)
                    while batch:=list(islice(it,512)):
                        for name,n,hs,paf,ps in pool.map(mapper,batch):
                            pa.write(paf);np=0
                            for k,l,r in ps:ew.writerow([name,k,*l.fields(),*r.fields()]);np+=k in PHYS
                            print(name,n,len(hs),sum(x.qualified for x in hs),len(ps),np,sep='\t',file=fl);stats.update(dict(paths=1,bases=n,hits=len(hs),physical_pairs=np,physical_paths=int(np>0)))
                            if name in oracle:
                                assert hashlib.sha256(paf.encode()).digest()==oracle[name],'HOLD: held-out alignment mismatch';stats['heldout_reproduced']+=1
                assert stamp==stat(src) and stats['paths']==c['paths'] and stats['bases']==c['bases'] and before==stat(mpath)
                unit={'binding':bind,'files':digest_tree(t),'counts':dict(stats),'seconds':round(time.monotonic()-start,2)};put(t/'seal.json',unit);t.rename(dest)
            assert unit['counts']['paths']==c['paths'] and unit['counts']['bases']==c['bases'];sums.update(unit['counts']);seals[tag]=sha(dest/'seal.json')
            if len(seals) in (1,len(z['chunks'])) or len(seals)%10==0:print(axis,'SEALED',len(seals),'of',len(z['chunks']),flush=True)
    assert before==stat(mpath) and sums['paths']==TOTAL and sums['bases']==z['bases'] and sums['heldout_reproduced']==len(oracle)
    q={'axis':axis,'config':config,'counts':dict(sums),'sealed_chunks':seals};put(root/'complete.json',q);del mm;gc.collect();return q

def main():
    assert __debug__ and os.environ['TMPDIR']==str(H) and H.stat().st_mode & 0o077==0 and len(os.sched_getaffinity(0))<=16;os.umask(0o077);check_previous()
    F.mkdir(exist_ok=True,mode=0o700);assert F.stat().st_mode&0o077==0
    lock=(F/'mapping.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    params={'stage':'blind full April FLNC splice discovery observations, before junction classification','controls':sha(O/'heldout-acceptance.json'),'source_config':sha(O/'heldout-inputs.json'),'mmi_manifest':sha(I/'manifest.json'),'threads':THREADS,'block_size':BLOCK,'thread_affinity':sorted(os.sched_getaffinity(0)),'method_sha256':{p.name:sha(p) for p in [Path(__file__),Path(__file__).with_name('heldout_inputs.py'),S/'census_splice_compare.py',S/'census_refine.py',Path(mappy.__file__)]},'deadline':None,'assay':'RNA only; no gene/DNA recruitment'}
    assert params['mmi_manifest']=='3bd9c8eeed96c479e4a9615b0e8cbd427810cedecf11c0055c3b6a58dc961f52';put(O/'full-observations-launch.json',params,0o644);cfg=sha(O/'full-observations-launch.json');z=make_chunks(cfg);put(O/'full-inputs.json',{k:v for k,v in z.items() if k!='chunks'}|{'chunk_count':len(z['chunks']),'input_manifest_sha256':sha(F/'input/complete.json')},0o644);print('FULL RNA SOURCE VERIFIED',z['paths'],len(z['chunks']),flush=True)
    axes={a:map_axis(a,z,cfg)['counts'] for a in ('CHM13','GRCh38')};put(O/'full-splice-observations.json',{'config':cfg,'source':sha(O/'full-inputs.json'),'axes':axes,'axis_receipt_sha256':{a:sha(F/a/'complete.json') for a in axes},'semantics':'All molecules mapped, not a junction callset. Two axes are comparator references, not independent specimens.'},0o644);print('BOTH FULL RNA SPLICE AXES COMPLETE',TOTAL,flush=True)

if __name__=='__main__':main()
