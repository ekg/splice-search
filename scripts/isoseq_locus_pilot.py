#!/usr/bin/env python3
"""Small positive/control graph alongside, never instead of, the whole reference + FLNC build.

Includes the union of dual-anchor and exact-probe FLNC paths and two regional reference
slices. Inclusion is conditioned on those screens; never use it as a discovery denominator.
"""
import csv
import itertools
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import project_isoseq_fusions as pr
from prepare_chm13_annotation import gffseq


def pilot(r):
    os.umask(0o022); w=r/'indexes/syng/chm13-grch38-flnc-v1/inputs';out=r/'results/syng-flnc-v1';src=out/'annotation';j=out/'junction';dest=out/'locus-pilot'; tmp=r/'scratch/isoseq-syng';assert not dest.exists() and tmp.is_dir()
    assert subprocess.check_output(['findmnt','-n','-o','TARGET','-T',str(out)],text=True).strip()=='/moosefs'
    os.environ.update(TMPDIR=str(tmp),RAYON_NUM_THREADS='6',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1');tool=os.environ.get('IMPG') or shutil.which('impg'); d=Path(tempfile.mkdtemp(prefix='.locus-pilot-',dir=out));d.chmod(0o755);a=d/'annotation';i=d/'inputs';g=d/'graph'
    for p in (a,i,g):p.mkdir();
    (d/'junction').symlink_to(j, target_is_directory=True)
    features=pr.exons(src/'fusion-exons.bed'); left=min(x[1] for x in features.values())-25000;right=max(x[2] for x in features.values())+25000
    slices=[(pr.SRC,left,right),(pr.G38,1625000,1930000)]; names=[f'{p}:{s}-{e}' for p,s,e in slices]
    target=set(x['graph_path'] for x in pr.rows_in(j/'anchored-reads.tsv',True))|set(x['graph_path'] for x in pr.rows_in(j/'exact-probe-reads.tsv',True));lookup={n.encode() for n in target}|{pr.SRC.encode(),pr.G38.encode()};ix={}
    with (w/'paths.fa.fai').open('rb') as f:
        for line in f:
            nm,_,rest=line.partition(b'\t');
            if nm in lookup: ix[nm.decode()]=list(map(int,rest.split()[:4]))
    assert len(ix)==len(lookup)
    with (w/'paths.fa').open('rb') as srcfa,(i/'references.fa').open('w') as ref,(i/'paths.fa').open('w') as combined:
        for (p,s,e),n in zip(slices,names):
            seq=pr.getseq(srcfa,ix,p,s,e);row=f'>{n}\n{seq}\n';ref.write(row);combined.write(row)
        for n in sorted(target):print('>'+n,pr.getseq(srcfa,ix,n,0,ix[n][0]),sep='\n',file=combined)
    subprocess.run(['samtools','faidx',str(i/'paths.fa')],check=True);subprocess.run(['samtools','faidx','--fai-idx',str(a/'references.fa.fai'),str(i/'references.fa')],check=True)
    with (a/'fusion-exons.bed').open('w') as b:
        for k,(p,s,e,_,st) in features.items():print(names[0],s-left,e-left,k,0,st,sep='\t',file=b)
    with (src/'fusion-loci.gff3').open() as f,(a/'fusion-loci.gff3').open('w') as outg:
        for l in f:
            if l.startswith('##sequence-region'):print(f'##sequence-region {gffseq(names[0])} 1 {right-left}',file=outg)
            elif l.startswith('#'):outg.write(l)
            else:
                z=l.rstrip('\n').split('\t');z[0]=gffseq(names[0]);z[3]=str(int(z[3])-left);z[4]=str(int(z[4])-left);print(*z,sep='\t',file=outg)
    (a/'annotation.json').write_text(json.dumps(dict(distinct_query_exons=len(features),source_path=names[0],source_offset0=left))+'\n');(i/'path-counts.json').write_text(json.dumps(dict(ref_contigs=2,flnc_paths=len(target)))+'\n')
    scope='locus pilot: two reference slices + FLNC paths selected by paired anchors or an exact probe (not independent discovery)'
    (d/'selection.json').write_text(json.dumps(dict(scope=scope,reference_slices_0based=slices,selected_FLNC=len(target),binary=tool,impg_sha256=hashlib.sha256(Path(tool).read_bytes()).hexdigest()),indent=2)+'\n')
    subprocess.run([tool,'syng','-t','6','-v','0','--syncmer-length','63','--smer-length','8','--syncmer-seed','7','--position-sample-rate','256','-f',str(i/'paths.fa'),'-o',str(g/'pan')],check=True,cwd=d)
    rows=0
    with (i/'paths.fa.fai').open() as f,(g/'pan.syng.names').open() as h:
        for ix,(l,m) in enumerate(itertools.zip_longest(f,h)):
            assert l and m and m.split('\t')[1:3]==l.split('\t')[:2] and int(m.split('\t',1)[0])==ix;rows+=1
    assert rows==len(target)+2;(g/'validation.json').write_text(json.dumps(dict(paths_checked_in_input_order=rows))+'\n')
    pr.run(r,d,d,*names,scope);d.rename(dest);print('LOCUS PILOT COMPLETE:',dest,flush=True)

if __name__=='__main__':pilot(Path(sys.argv[1]).resolve())
