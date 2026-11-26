#!/usr/bin/env python3
"""Run sharding, replay, failure and reconciliation against a data-blind tiny scanner fixture."""
import gzip,hashlib,os,shutil,tempfile
from pathlib import Path
import scan_all as run

def check():
    H=run.H
    with tempfile.TemporaryDirectory(dir=H,prefix='split-replay-fixture-') as tmp:
        d=Path(tmp);binary=run.build_reader();scan=d/'scan';scan.write_text('''#!/usr/bin/env python3
import sys,pathlib
p=pathlib.Path(sys.argv[2]);p.mkdir();lines=sys.stdin.buffer.readlines();assert all(x.startswith(b'P\\t') and x.count(b'\\t')==5 and x.endswith(b'\\n') for x in lines)
(p/'observations.tsv').write_bytes(b''.join(lines));(p/'counts.tsv').write_text(f'complete_pairs\\t{len(lines)}\\nfragments_or_single_records\\t{len(lines)}\\nmates\\t{2*len(lines)}\\n')
''');scan.chmod(0o700);n=3501;paths=[];md=[];reader=[]
        for side in (1,2):
            p=d/f'm{side}';data=''.join(f'@synthetic{i}/{side}\n'+('ACGT'*38)+'\n+\n'+'I'*152+'\n' for i in range(n)).encode();p.write_bytes(gzip.compress(data,mtime=0));md.append(hashlib.md5(p.read_bytes()).hexdigest());paths.append(p)
        lines=[('P\tsynthetic'+str(i)+'\t'+'\t'.join(['ACGT'*38,'I'*152]*2)+'\n').encode() for i in range(n)];h=lambda s:hashlib.sha256(s).hexdigest();m=1101;dig=h(b''.join(lines[:m]));src={'fastqs':paths,'fastq_bytes':[p.stat().st_size for p in paths],'file_stats':[[p.stat().st_size,p.stat().st_mtime_ns] for p in paths],'receipts':{'original_fastq_receipt_md5':md},'prefix_P_sha256':dig,'prefix_outputs':{'run/observations.tsv':dig,'run/counts.tsv':h(f'complete_pairs\t{m}\nfragments_or_single_records\t{m}\nmates\t{2*m}\n'.encode())}};base=d/'role';invoke=lambda s:run.controller(scan,d,s,'synthetic',base,binary,'fixture',first=m,chunk=900,threads=1,floor=0);res=invoke(src);assert [q['name'] for q in res['shards']]==[f'chunk-{i:05d}' for i in range(4)];assert b''.join((base/u['name']/'run/observations.tsv').read_bytes() for u in res['shards'])==b''.join(lines);assert invoke(src)==res;(base/'role.json').unlink();last=base/res['shards'][-1]['name'];shutil.rmtree(last);assert invoke(src)==res;(base/'role.json').unlink();bad={**src,'receipts':{'original_fastq_receipt_md5':['0'*32,md[1]]}}
        try:invoke(bad)
        except AssertionError:pass
        else:raise ValueError('accepted failed source checksum')
        assert not (base/'role.json').exists();p=base/'chunk-00000/run/counts.tsv';p.write_bytes(p.read_bytes()+b'!')
        try:invoke(src)
        except AssertionError:pass
        else:raise ValueError('accepted damaged shard')
    print('GENOME SHARD, REPLAY AND CORRUPTION GATES PASS',flush=True)
if __name__=='__main__':os.umask(0o077);check()
