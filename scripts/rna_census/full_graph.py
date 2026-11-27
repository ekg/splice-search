#!/usr/bin/env python3
"""Exact reference placement once per existing RNA graph dictionary; then stream every original path.
Reproduce the earlier per-read sparse implementation on the complete fresh bucket before full discovery.
"""
import argparse
from collections import Counter
from contextlib import contextmanager
import fcntl
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import time
from heldout_inputs import FAI,GFF,H,O,PY,R,REF,S,W,command,digest_tree,j,put,sha,stat,unit,verify
from full_observations import F,TOTAL,check_previous

T=R/'tools/rna-discovery-v2/full-walk';BUILD=T.parent/'build.sha256';PREFIX=W/'graph/pan';FX=R/'results/fusion-census-v1/pilot-01/fixture';AXES=('CHM13','GRCh38')

@contextmanager
def server(prefix,atlas,log):
    with log.open('ab') as f:
        p=subprocess.Popen([T,'serve',prefix,atlas],stdin=subprocess.PIPE,stdout=subprocess.PIPE,stderr=f,text=True)
        try:
            def run(first,source,out):
                p.stdin.write(f'{first}\t{source}\t{out}\n');p.stdin.flush();bits=p.stdout.readline().strip().split('\t')
                if len(bits)!=4 or bits[0]!='OK':raise RuntimeError('native stored-walk certification failed; see private log')
                return tuple(map(int,bits[1:]))
            yield run
        finally:
            p.stdin.close();p.stdout.close();code=p.wait()
            if code:raise RuntimeError(f'native walk server exited {code}')

def parity(source_dir,atlas,prefix,out):
    assert sha(source_dir/'contigs.tsv')==sha(atlas/'contigs.tsv')
    with server(prefix,atlas,out/'native.log') as emit:n,b,s=emit('sample',source_dir/'sample.fa',out)
    for a in AXES:assert sha(out/(a+'.tsv'))==sha(source_dir/(a+'.tsv')),'HOLD: per-read graph placement mismatch'
    assert n==j(source_dir/'walk.json')['sample_paths'];return {'matched_molecules_or_fixture_paths':n,'bases':b,'verified_signed_steps':s,'two_axis_tables_byte_identical':True}

def main(stage):
    assert __debug__ and os.environ['TMPDIR']==str(H) and H.stat().st_mode&0o077==0 and len(os.sched_getaffinity(0))<=14;os.umask(0o077);lock=(H/'full-graph.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB);check_previous()
    subprocess.run(['sha256sum','--quiet','-c','build.sha256'],cwd=T.parent,check=True)
    inputs=j(O/'heldout-inputs.json');assets=[*sorted((W/'graph').glob('pan.*')),REF,FAI,GFF,T,BUILD];before={p:stat(p) for p in assets}
    for p in assets[:-2]:assert inputs['input_sha256'][str(p.relative_to(R))]==sha(p)
    src=[Path(__file__),Path(__file__).with_name('full_observations.py'),Path(__file__).with_name('heldout_inputs.py'),Path(__file__).with_name('full_walk.rs'),Path(__file__).with_name('build_full_walk.sh'),S/'census_nominate.py',S/'census_refine.py']
    cfg={'input_sha256':sha(O/'heldout-inputs.json'),'heldout_acceptance':sha(O/'heldout-acceptance.json'),'adapter_sha256':sha(T),'verified_build':sha(BUILD),'code':{p.name:sha(p) for p in src},'scope':'RNA path graph nominations and base refinement only; verify single/multiple/absent placements by exhaustive matching on both reference assemblies','deadline':None,'native_atlas_threads':12}
    put(O/'full-graph-launch.json',cfg,0o644);binding=sha(O/'full-graph-launch.json')
    def fixture(d):
        a=d/'atlas';a.mkdir();command(d,'atlas',T,'atlas',FX/'graph/pan',FX/'ref.fa',a,2);w=d/'walk';w.mkdir();return parity(FX/'walk',a,FX/'graph/pan',w)
    f=unit('full-graph-fixture',binding,fixture);assert f['checks']['two_axis_tables_byte_identical'];print('NATIVE FULL-ROUTE SYNTHETIC PARITY PASS',flush=True)
    if stage=='fixture':return
    def compile_atlas(d):
        command(d,'atlas',T,'atlas',PREFIX,REF,d,12);n,paths,rna,b1,b2=map(int,(d/'dimensions.tsv').read_text().split());assert (paths,rna,b1,b2)==(220,TOTAL,3117292070,3099922541) and n>0
        return {'nodes':n,'reference_paths':paths,'RNA_paths':rna,'CHM13_bases':b1,'GRCh38_bases':b2}
    unit('full-k63-literal-positions',binding,compile_atlas);a=H/'full-k63-literal-positions';ab=sha(a/'seal.json')
    q=unit('full-graph-heldout-parity',ab,lambda d:parity(H/'b01-walk/walk',a,PREFIX,d));assert q['checks']['matched_molecules_or_fixture_paths']==151154
    put(O/'full-graph-parity.json',{'adapter_binding':binding,'atlas_sha256':ab,'synthetic':f['checks'],'heldout':q['checks'],'heldout_output_seal_sha256':sha(H/'full-graph-heldout-parity/seal.json')},0o644);print('FULL GRAPH HELDOUT PARITY PASS',flush=True)
    assert (O/'full-inputs.json').is_file();z=j(F/'input/complete.json');assert j(O/'full-inputs.json')['input_manifest_sha256']==sha(F/'input/complete.json') and z['paths']==TOTAL
    bind={'layout':sha(F/'input/complete.json'),'parity':sha(O/'full-graph-parity.json')};groot=F/'graph';groot.mkdir(exist_ok=True);units={};tot=Counter()
    with server(PREFIX,a,groot/'native.log') as emit:
        for c in z['chunks']:
            tag=c['tag'];dest=groot/tag;sb={**bind,'input':c};read=F/'input'/(tag+'.fa');assert sha(read)==c['sha256']
            if dest.exists():u=verify(dest,sb)
            else:
                d=Path(tempfile.mkdtemp(dir=groot,prefix='.'+tag+'-'));wd=d/'walk';wd.mkdir();ts=time.monotonic();n,b,s=emit(c['first_path0'],read,wd);assert (n,b)==(c['paths'],c['bases']);shutil.copyfile(a/'contigs.tsv',wd/'contigs.tsv');put(wd/'walk.json',{'sample_paths':n,'bases':b,'verified_signed_steps':s,'full_input_first_ordinal0':c['first_path0']});command(d,'nominate',PY,'-B',S/'census_nominate.py',wd,GFF,d/'nominations');nom=j(d/'nominations/summary.json');assert nom['sample_paths']==nom['sample_ZMW']==n;command(d,'refine',PY,'-B',S/'census_refine.py',d/'nominations/nominations.tsv',read,REF,FAI,GFF,d/'local');lo=j(d/'local/summary.json');assert lo['edges']==sum(nom['edges_by_class'].values()) and lo['nominated_paths']==nom['nominated_ZMW']
                u={'binding':sb,'files':digest_tree(d),'seconds':round(time.monotonic()-ts,2),'counts':dict(paths=n,bases=b,verified_signed_steps=s,nominated_ZMW=nom['nominated_ZMW'],graph_edges=lo['edges'],base_model_observations=lo['status'].get('local_exact_model',0))};put(d/'seal.json',u);d.rename(dest)
            units[tag]=sha(dest/'seal.json');tot.update(u['counts']);assert u['counts']['paths']==c['paths'];
            if len(units)==1 or len(units)%10==0 or len(units)==len(z['chunks']):print('FULL RNA GRAPH SEALED',len(units),'of',len(z['chunks']),flush=True)
    assert before=={p:stat(p) for p in assets} and tot['paths']==TOTAL and tot['bases']==z['bases'];put(groot/'complete.json',{'binding':bind,'sealed_chunks':units,'counts':dict(tot)});put(O/'full-graph-observations.json',{'binding':bind,'sealed_graph_sha256':sha(groot/'complete.json'),'counts':dict(tot),'scope':'raw graph nominations/local models, not numbers of expressed fusions'},0o644);print('FULL RNA GRAPH OBSERVATIONS COMPLETE',TOTAL,flush=True)

if __name__=='__main__':
    arg=argparse.ArgumentParser();arg.add_argument('stage',choices=['fixture','full']);main(arg.parse_args().stage)
