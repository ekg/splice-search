#!/usr/bin/env python3
"""Whole-library paired SYNG discovery; all original pairs to both EOFs. No patient IDs in public receipts.
Private shards are NOT sample completions. A role additionally needs checked full-file MD5s and CRCs.
Restart streams/rehashes original inputs; never rescans a verified sealed shard or overwrites an inconsistent run.
"""
import concurrent.futures, fcntl, hashlib, json, os, shutil, subprocess as sp, sys, tempfile
from pathlib import Path
from preflight import H,J,O,R,W,put,st
import test_pair_stream
D=Path(__file__).resolve().parent
CHUNK=2_000_000; PREFIX=250_000; THREADS=8; FLOOR=100*(1<<30)
def lock(where):
    # Use an exclusive lock on the actual MooseFS receipt lane; never break or replace another owner's lock.
    l=where.open('a');fcntl.flock(l,fcntl.LOCK_EX|fcntl.LOCK_NB);return l

def build_reader():
    code=D/'pair_stream.cpp';compiler=shutil.which('g++');version=sp.check_output([compiler,'--version']).splitlines()[0].decode();key=hashlib.sha256((st.sha(code)+version+'-O3 -std=c++17 -lz -lcrypto').encode()).hexdigest()[:24];td=R/'tools/dna-census-v1'/key;td.mkdir(parents=True,exist_ok=True);binary=td/'pair-stream';receipt=td/'build.json'
    for directory in (td.parent,td):directory.chmod(0o755)
    if receipt.exists():
        j=J(receipt);assert j['binary']==st.sha(binary) and j['code']==st.sha(code)
    else:
        stage=Path(tempfile.mkdtemp(dir=H,prefix='reader-build-'));exe=stage/'pair-stream';sp.run([compiler,'-std=c++17','-Wall','-Wextra','-O3',str(code),'-o',str(exe),'-lz','-lcrypto'],check=True);test_pair_stream.exercise(exe,H);shutil.copy2(exe,binary);binary.chmod(0o755);put(receipt,{'compiler':version,'code':st.sha(code),'binary':st.sha(binary),'fixture_code':st.sha(test_pair_stream.__file__)},0o644)
    return binary

def controller(binary,atlas,source,role,base,rd,bind,*,first=PREFIX,chunk=CHUNK,threads=THREADS,floor=FLOOR):
    base.mkdir(mode=0o700,exist_ok=True);held=lock(base/'controller.lock'); rd=Path(rd); sources=[Path(x) for x in source['fastqs']];ids=source['receipts']['original_fastq_receipt_md5'];assert [[p.stat().st_size,p.stat().st_mtime_ns] for p in sources]==source['file_stats'];assert len(set(sources))==2
    def verify(unit,r):
        assert r['configuration_sha256']==bind and r['role']==role and r['name']==unit.name and all(st.sha(unit/k)==v for k,v in r['outputs'].items());return st.sha(unit/'receipt.json')
    final=base/'role.json';chunks={p.name for p in base.glob('chunk-*') if p.is_dir()};seals=[]; agg={}; pos=0
    if final.exists():
        j=J(final);assert j['configuration_sha256']==bind and {u['name'] for u in j['shards']}==chunks and j['stream']['compressed_md5']==ids and j['stream']['pairs']==j['totals']['complete_pairs'];
        for u in j['shards']:
            unit=base/u['name'];r=J(unit/'receipt.json');assert verify(unit,r)==u['receipt_sha256'];
        print(f'GENOME {role}: verified sealed whole role; no rescan',flush=True);return j
    work=Path(tempfile.mkdtemp(prefix='stream-session-',dir=base));stream=work/'stream.json';producer=sp.Popen([rd,*sources,*ids,stream],stdout=sp.PIPE,bufsize=2<<20);buf=b'';eof=False;idx=0
    try:
        while True:
            if not buf and not eof:buf=producer.stdout.read(1<<20);eof=not buf
            if not buf:break
            if shutil.disk_usage(base).free<floor:raise ValueError('shared MooseFS headroom below minimum, hold at last sealed shard')
            unit=base/f'chunk-{idx:05d}';size=first if not idx else chunk;exists=unit.exists();tmp=proc=None;r=None
            if exists:r=J(unit/'receipt.json');verify(unit,r);assert r['start_pair0']==pos
            else:
                tmp=Path(tempfile.mkdtemp(prefix=f'part-{idx:05d}-',dir=base));env=dict(os.environ,RAYON_NUM_THREADS=str(threads));proc=sp.Popen([binary,atlas,tmp/'run'],stdin=sp.PIPE,bufsize=1<<20,env=env)
            n=0;h=hashlib.sha256()
            try:
                while n<size and (buf or not eof):
                    if not buf:buf=producer.stdout.read(1<<20);eof=not buf
                    if not buf:break
                    m=buf.count(b'\n');part=buf;buf=b''
                    if m>size-n or (m==size-n and not part.endswith(b'\n')):
                        # Find the boundary without millions of single-line Python iterations.
                        left=size-n;lo=-1
                        if left>m//2:
                            last=part.rfind(b'\n');lo=last
                            for _ in range(m-left):lo=part.rfind(b'\n',0,lo)
                        else:
                            for _ in range(left):lo=part.find(b'\n',lo+1)
                        assert lo>=0;buf=part[lo+1:];part=part[:lo+1];m=left
                    n+=m;h.update(part)
                    if proc:proc.stdin.write(part)
                if proc:proc.stdin.close();assert proc.wait()==0,'graph scanner failed'
            finally:
                if proc and proc.poll() is None:proc.kill();proc.wait()
            assert n>0 and (n==size or eof);digest=h.hexdigest()
            if not exists:
                qc={k:int(v) for k,v in (l.split('\t') for l in (tmp/'run/counts.tsv').read_text().splitlines())};assert n==qc['complete_pairs']==qc['fragments_or_single_records'] and 2*n==qc['mates'];out={f'run/{k}':st.sha(tmp/'run'/k) for k in ('counts.tsv','observations.tsv')}
                if idx==0:assert digest==source['prefix_P_sha256'] and out==source['prefix_outputs'],'first-stream mismatch to accepted frozen prefix'
                r={'role':role,'name':unit.name,'start_pair0':pos,'end_pair0':pos+n,'P_sha256':digest,'counts':qc,'configuration_sha256':bind,'outputs':out};put(tmp/'receipt.json',r,0o600);tmp.rename(unit)
            assert r['start_pair0']==pos and r['end_pair0']==pos+n and r['P_sha256']==digest and r['counts']['complete_pairs']==n
            seals.append({'name':unit.name,'receipt_sha256':st.sha(unit/'receipt.json')});pos+=n
            for k,v in r['counts'].items():agg[k]=agg.get(k,0)+v
            if idx==0 or idx%25==0:print(f'GENOME {role} sealed through {pos:,} intact pairs; shard {idx:05d}; coverage in progress, not a callset',flush=True)
            idx+=1
        assert producer.wait()==0 and stream.exists(),'raw reader failed (both CRC/MD5 and EOF required)';raw=J(stream);assert raw['pairs']==pos==agg['complete_pairs'] and raw['compressed_bytes']==[p.stat().st_size for p in sources] and raw['compressed_md5']==ids;assert chunks<={u['name'] for u in seals};assert [[p.stat().st_size,p.stat().st_mtime_ns] for p in sources]==source['file_stats'];j={'role':role,'configuration_sha256':bind,'stream':raw,'shards':seals,'totals':agg};put(final,j,0o600);print(f'GENOME {role} WHOLE ROLE EOF VERIFIED: {pos:,} pairs, both compressed-file MD5s matched',flush=True);return j
    finally:
        producer.stdout.close();
        if producer.poll() is None:producer.kill();producer.wait()
        held.close()

def main():
    os.umask(0o077);assert os.environ['TMPDIR']==str(st.PRIVATE) and st.gate() and not os.getenv('IMPG_PANEL_LEGACY_V1_OK') and len(os.sched_getaffinity(0))<=24 and not sys.flags.optimize
    gate=J(O/'preflight.json');assert gate['private_source_manifest_sha256']==st.sha(H/'sources.json');src=J(H/'sources.json');m=st.PUBLIC/'methods';fx=J(m/'fixture.json');binary=Path((m/'scan-path.txt').read_text().strip());assert st.sha(binary)==fx['scan_binary_sha256'];assert all(st.sha(W/k/'files.sha256')==v for k,v in gate['graph_pins'].items());rd=build_reader();test_pair_stream.exercise(rd,H)
    cfg={'preflight_sha256':st.sha(O/'preflight.json'),'code':{p.name:st.sha(p) for p in (D/'scan_all.py',D/'pair_stream.cpp',D/'test_pair_stream.py',D/'preflight.py')},'scan_binary':st.sha(binary),'reader_binary':st.sha(rd),'fixture':st.sha(m/'fixture.json'),'seed_gate':'unchanged pilot scanner in paired mode; full R1+R2 to gzip EOF and publisher MD5 for both roles','first_pairs':PREFIX,'subsequent_pairs':CHUNK,'threads_per_scanner_Rayon':THREADS,'shared_disk_floor_GiB':FLOOR>>30};put(O/'scan-configuration.json',cfg,0o644);bind=st.sha(O/'scan-configuration.json')
    runlock=lock(H/'scan-owner.lock');print('GENOME PAIRED STREAM DISPATCH: T and N in parallel; no chromosome, gene, BAM or RNA recruitment',flush=True)
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        tasks={r:pool.submit(controller,binary,W/'atlas',src[r],r,H/f'scan-{r}',rd,bind) for r in 'TN'};res={r:t.result() for r,t in tasks.items()}
    output={'configuration_sha256':bind,'roles':{r:{'stream':j['stream'],'counts':j['totals'],'shards':len(j['shards']),'private_role_sha256':st.sha(H/f'scan-{r}/role.json')} for r,j in res.items()},'stage':'whole read discovery complete; not yet a paired event census'};put(O/'scanned-pair.json',output,0o644);print('GENOME T AND N RAW SCAN COMPLETE: proceed to joint model reconciliation',flush=True);runlock.close()
if __name__=='__main__':main()
