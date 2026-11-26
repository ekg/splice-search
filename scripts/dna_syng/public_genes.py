#!/usr/bin/env python3
"""Download a whole public annotation, not a query containing specimen coordinates."""
import collections,gzip,hashlib,os,subprocess,tempfile
from pathlib import Path
R=Path('/moosefs/erikg/fgfr3-tacc3'); O=R/'results/dna-syng-v1/public-gencode37'; URL='https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/wgEncodeGencodeCompV37.txt.gz';SRC='ad58c411b78a113aba68509cf4cba569815d17617dc902d768c0f3283be2e9ad';GENES='6a7a877bff54efbdcb33fe0f36672f68805de64e9fb1aca656768adeef761506'
def main():
    os.umask(0o022);o=O.parent;o.mkdir(parents=True,exist_ok=True);sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
    if O.exists():assert sha(O/'comp.gz')==SRC and sha(O/'genes.tsv')==GENES;return
    d=Path(tempfile.mkdtemp(prefix='.gtf-',dir=o));d.chmod(0o755);p=d/'comp.gz';subprocess.run(['wget','-q','--timeout=40','--tries=3','-O',p,URL],check=True);assert sha(p)==SRC
    g={}
    with gzip.open(p,'rt') as f:
        for row in f:
            x=row.rstrip('\n').split('\t');assert len(x)==16;k=x[2],x[12],x[3];a,b=int(x[4]),int(x[5]);lo,hi=g.get(k,(a,b));g[k]=min(lo,a),max(hi,b)
    with (d/'genes.tsv').open('w') as f:
        f.write('chr\tstart0\tend0\tstrand\tgene\n');
        for (c,n,s),(a,b) in sorted(g.items(),key=lambda x:(x[0][0],x[1][0],x[1][1],x[0][1])):f.write(f'{c}\t{a}\t{b}\t{s}\t{n}\n')
    assert sha(d/'genes.tsv')==GENES;(d/'source-url').write_text(URL+'\n');(d/'files.sha256').write_text(''.join(f'{sha(d/n)}  {n}\n' for n in ('comp.gz','genes.tsv','source-url')));d.rename(O)
if __name__=='__main__':main()
