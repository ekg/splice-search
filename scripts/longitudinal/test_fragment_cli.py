#!/usr/bin/env python3
"""Independent zlib FASTQ fixture for the compiled scanner; no patient data."""
import csv, gzip, json, random, subprocess, sys, tempfile
from pathlib import Path

def check(binary):
    rng=random.Random(1813); mk=lambda n: ''.join(rng.choices('ACGT',k=n)); rc=lambda w:w.translate(str.maketrans('ACGT','TGCA'))[::-1]
    full,lf,rf,wt,alt=mk(112),mk(31),mk(31),mk(63),mk(63); j=full[17:80]
    with tempfile.TemporaryDirectory() as d:
        p=Path(d); w=p/'words';w.write_text('label\tword\n'+''.join(f'{k}\t{s}\n' for k,s in [('J',j),('JANY',j),('JANY',full[6:69]),('JANY',full[42:105]),('JFULL',full),('LF',lf),('RF',rf),('WT5',wt),('ALT583',alt)]));
        def record(i,k,s,q=None,role=None):return f'@fixture{i} {role or k}:N:0:1\n{s}\n+\n{q or "I"*len(s)}\n'.encode()
        pairs=[(full,rc(full)),(lf,rf),(full[:51],full[51:]),(j,wt),(rc(full),mk(40)),(lc:=j.lower(),mk(31)),(j,mk(31)),('A'*19,'C'*13)]
        raw=[[record(i,k,s,('!'*len(s) if k==1 and i==6 else None)) for i,x in enumerate(pairs) for s in [x[k-1]]] for k in (1,2)]
        def pack(rows):return gzip.compress(b''.join(rows[:3]))+gzip.compress(b''.join(rows[3:]))+gzip.compress(b'')
        r1,r2=p/'R1.gz',p/'R2.gz';r1.write_bytes(pack(raw[0]));r2.write_bytes(pack(raw[1]));out=p/'ok'; cmd=[binary,w,r1,r2,out];subprocess.run(cmd,check=True);o=json.loads(out.read_text());c=o['label_counts'];assert (o['fragments'],o['qc_fragments'],o['pair_only_flanks'],o['J_competing_fragments'],o['J_clean'],o['limit_requested'])==(8,7,1,1,3,0),o;assert (c['J'],c['JFULL'],c['JANY'])==(4,2,4),c;assert o['spike']['trials']==1
        for desc,broken in [('truncated',pack(raw[1])[:-2]),('extra',pack(raw[1]+[record(8,2,mk(45))])),('damaged',pack(raw[1])+b'junk'),('wrong_mate',pack([record(0,1,full)]+raw[1][1:]))]:
            out.unlink(missing_ok=True);r2.write_bytes(broken);q=subprocess.run(cmd,capture_output=True);assert q.returncode and not out.exists(),desc
        print('synthetic paired CLI, reverse/overlapping hits, multi-member CRC, mate mismatch and truncation: PASS')
if __name__=='__main__':check(sys.argv[1])
