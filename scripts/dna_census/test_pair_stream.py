#!/usr/bin/env python3
"""Synthetic reader gates: original bytes/roles; multi-member gzip, CRC and SHA/MD5 failures are never EOF."""
import gzip, hashlib, json, subprocess as sp, sys, tempfile
from pathlib import Path

def exercise(binary,root):
    with tempfile.TemporaryDirectory(dir=root,prefix='pair-reader-fixture-') as d:
        d=Path(d);paths=[d/'a',d/'b'];dest=d/'ok';encode=lambda role,ids: b''.join(gzip.compress((f'@{k}/{role} {role}:N:0:AA\r\nACGT\r\n+\r\n5555\r\n').encode(),mtime=0) for k in ids)+gzip.compress(b'',mtime=0)
        def run(a,b,ok,wrong_md=False):
            dest.unlink(missing_ok=True)
            for p,v in zip(paths,(a,b)):p.write_bytes(v)
            md=[hashlib.md5(p.read_bytes()).hexdigest() for p in paths];md[0]='0'*32 if wrong_md else md[0]
            r=sp.run([binary,*paths,*md,dest],capture_output=True);assert (r.returncode==0)==ok and dest.exists()==ok
            if ok:
                j=json.loads(dest.read_bytes());assert j['pairs']==2 and j['compressed_md5']==md and j['compressed_bytes']==[len(a),len(b)] and j['gzip_members_crc_checked']==[3,3] and r.stdout==b'P\tsynthA\tACGT\t5555\tACGT\t5555\nP\tsynthB\tACGT\t5555\tACGT\t5555\n'
        a,b=[encode(i,['synthA','synthB']) for i in (1,2)];run(a,b,True);run(a,b,False,True);run(a,b[:-3],False);run(a,b+b'garbage',False);run(a,a,False);run(a,encode(2,['synthA']),False);run(a,encode(2,['synthA','synthC']),False);bad=bytearray(b);bad[-8]^=1;run(a,bad,False);run(a,gzip.compress(b'@synthA/2 1:N:0:NN\nACGT\n+\n5555\n'),False);print('PAIRED STREAM SYNTHETIC GATES PASS',flush=True)
if __name__=='__main__':exercise(Path(sys.argv[1]),Path(sys.argv[2]))
