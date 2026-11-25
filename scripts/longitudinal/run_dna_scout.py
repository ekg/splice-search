#!/usr/bin/env python3
"""Freeze both-BAM scout only on success. Two joint fixtures must pass first."""
import hashlib,json,os,subprocess as sp,sys,tempfile
from pathlib import Path
from prepare_cd import prepare
from test_sv_cli import run as check_cli

def main():
    os.umask(0o077);r=Path('/moosefs/erikg/fgfr3-tacc3');s=r/'scratch/longitudinal-v1/host-private';assert Path(os.environ['TMPDIR']).resolve()==s
    prog=Path(__file__).with_name('paired_sv.py').resolve();sp.run([sys.executable,'-B',prog,'--self-test'],stdout=sp.DEVNULL,check=True);check_cli(prog)
    assert prepare()['dna']=='run';regions=r/'results/longitudinal-v1/controls-v1/regions.json';x=json.loads(regions.read_text());sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();assert x['source_sha256']==sha(regions.with_name('hg38-gencode37-locus.json'));wgs=json.loads((s/'inputs.json').read_text())['wgs'];root=s/'dna-v1';done=root/'scout';assert not done.exists(),'do not repeat completed scout';stage=Path(tempfile.mkdtemp(dir=root,prefix='part-'));sp.run([sys.executable,'-B','-u',prog,wgs['T']['bam'],wgs['N']['bam'],regions,stage],check=True);j=json.loads((stage/'qc.json').read_text());assert not j['clusters']['cluster_member_cap_drops'] and all(v['records_streamed']>0 and v['status']=='ok' and not v['junction_storage_truncated'] for v in j['samples'].values());(stage/'receipt.json').write_text(json.dumps(dict(intake=prepare()['checkpoint'],runner_sha256=sha(prog),bam_source_MD5=[wgs[t]['receipt'] for t in ('T','N')],regions_sha256=sha(regions),outputs={p.name:sha(p) for p in stage.iterdir()}),indent=2)+'\n');stage.rename(done);print('PAIRED SCOUT COMPLETE')
if __name__=='__main__':main()
