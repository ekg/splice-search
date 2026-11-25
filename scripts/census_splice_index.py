#!/usr/bin/env python3
"""Build separate minimap2 splice:hq indexes from the actual two v1 reference sets."""
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time
import mappy

AXES=('CHM13','GRCh38')

def digest(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

def run(r):
    os.umask(0o022);assert subprocess.check_output(['findmnt','-n','-o','TARGET','-T',str(r)],text=True).strip()=='/moosefs'
    tmp=r/'scratch/fusion-census-v1';tmp.mkdir(parents=True,exist_ok=True);os.environ['TMPDIR']=str(tmp)
    d=r/'indexes/fusion-census-v1/splice-hq-v1';d.parent.mkdir(parents=True,exist_ok=True)
    if d.exists():raise FileExistsError(d)
    stage=Path(tempfile.mkdtemp(dir=tmp,prefix='mmi.'));stage.chmod(0o755)
    refs=r/'indexes/syng/chm13-grch38-flnc-v1/inputs/references.fa';fai=r/'results/syng-flnc-v1/annotation/references.fa.fai'
    with fai.open() as f:lengths={row[0]:int(row[1]) for row in csv.reader(f,delimiter='\t')}
    fs={axis:(stage/(axis+'.fa')).open('wb') for axis in AXES};observed={};target=None
    with refs.open('rb') as f:
        for line in f:
            if line.startswith(b'>'):
                name=line[1:].split()[0].decode();axis=name.split('#')[0];assert name in lengths and name not in observed;observed[name]=0;target=fs[axis]
            else:observed[name]+=len(line.rstrip())
            target.write(line)
    for f in fs.values():f.close()
    assert observed==lengths
    meta={'mapper':'mappy '+mappy.__version__,'preset':'splice:hq','index_threads':8,'source_fasta':str(refs),'fai_sha256':digest(fai),'assemblies':{}}
    for axis in AXES:
        t=time.perf_counter();fa=stage/(axis+'.fa');mmi=stage/(axis+'.mmi');a=mappy.Aligner(str(fa),fn_idx_out=str(mmi),preset='splice:hq',n_threads=8)
        assert a and set(a.seq_names)=={n for n in lengths if n.startswith(axis+'#')};del a
        meta['assemblies'][axis]=dict(paths=sum(n.startswith(axis+'#') for n in lengths),bases=sum(l for n,l in lengths.items() if n.startswith(axis+'#')),index_seconds=round(time.perf_counter()-t,2),fa_sha256=digest(fa),mmi_sha256=digest(mmi),mmi_bytes=mmi.stat().st_size);fa.unlink()
        print('Splice index validated',axis,flush=True)
    (stage/'manifest.json').write_text(json.dumps(meta,indent=2)+'\n');stage.rename(d)
    print('SPLICE INDEXES PUBLISHED',d)

if __name__=='__main__':run(Path(sys.argv[1]).resolve())
