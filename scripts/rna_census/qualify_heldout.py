#!/usr/bin/env python3
"""Synthetic controls must pass before reading the held-out split observations. No automatic scaling."""
import argparse
from collections import defaultdict
import csv
import fcntl
import os
from pathlib import Path
import random
import subprocess

from heldout_inputs import H,O,R,A,I,S,REF,FAI,GFF,PLAN,sha,j,put,unit,verify
from rescue import evaluate,AXES,canonical,rc
from census_splice_compare import scan
from census_nominate import EDGE_COLS

BINARY=R/'tools/dna-census-v1/literal-0971ce6b022157b24a20/literal-panel'

def fixture(d):
    rng=random.Random(784231); seq=lambda n:''.join(rng.choices('ACGT',k=n));c={n:seq(36000) for n in ('chr1','chr2','chr3')};c['chr3']=c['chr3'][:2000]+c['chr2'][18000:18400]+c['chr3'][2400:]
    c['chr1']=c['chr1'][:23000]+'GT'+c['chr1'][23002:23998]+'AG'+c['chr1'][24000:]
    # Ordinary transcript can span this intron. Short positive arms are not required to carry two stored syncmers.
    a,b=c['chr1'][9000-112:9000],c['chr2'][14000:14700];v,y=c['chr1'][16000-720:16000],c['chr2'][20000:20205];tx1,tx2=c['chr1'][4000:4600],c['chr3'][12000:12140]
    reads={'short112':a+b,'reverse112':rc(a+b),'short205':v+y,'reverse205':rc(v+y),'ordinary_splice':c['chr1'][22400:23000]+c['chr1'][24000:24200],'separate1':a,'separate2':b,'duplicated_arm':v+c['chr2'][18100:18212],'transcript_competitor':tx1+tx2,'too_short':v+c['chr3'][4000:4031]}
    paths={k:f'SYN#0#sim/{i}/ccs' for i,k in enumerate(reads,1)}
    def emit(p,records):p.write_text(''.join(f'>{n}\n{s}\n' for n,s in records))
    ref=d/'ref.fa';emit(ref,[(axis+'#0#'+n,s) for axis in AXES for n,s in c.items()]);fai=d/'ref.fa.fai';subprocess.run(['samtools','faidx','--fai-idx',fai,ref],check=True)
    fa=d/'reads.fa';emit(fa,[(paths[n],s) for n,s in reads.items()]);pc=d/'ordinary.fa';emit(pc,[('spliced',reads['ordinary_splice']),('known_transcript',reads['transcript_competitor'])]);gff=d/'features.gff3';gff.write_text('##gff-version 3\nCHM13%230%23chr1\ttest\texon\t22001\t23000\t.\t+\t.\tgene=A;Parent=t\nCHM13%230%23chr1\ttest\texon\t24001\t25000\t.\t+\t.\tgene=A;Parent=t\n');noms=d/'nominations.tsv';noms.write_text('\t'.join(EDGE_COLS)+'\n') # exercise secondary route without graph votes
    align={}
    for axis in AXES:
        p=d/(axis+'.fa');emit(p,[(axis+'#0#'+n,s) for n,s in c.items()]);align[axis]=d/axis;scan(p,fa,align[axis],2)
    rows,r=evaluate(fa,ref,fai,gff,pc,align,noms,BINARY,d/'result');by=defaultdict(list)
    for x in rows:by[x['path']].append(x)
    positives=('short112','reverse112','short205','reverse205');truth=[canonical('CHM13#0#chr1','+',a,'CHM13#0#chr2','+',b,'') for a,b in ((9000,14000),(16000,20000))]; positive_ids=[]
    for i,n in enumerate(positives):
        passed=[x for x in by[paths[n]] if x['status']=='source_checked_split_for_review'];assert len(passed)==1 and truth[i//2] in passed[0]['equivalent_cuts'],f'fixture missed planted {n}';positive_ids.append(passed[0]['model'])
    assert positive_ids[0]==positive_ids[1]!=positive_ids[2]==positive_ids[3]
    for n in reads.keys()-set(positives):assert not any(x['status']=='source_checked_split_for_review' for x in by[paths[n]]),f'fixture false promotion {n}'
    assert any(x['status']=='ordinary_spliced_word' for x in by[paths['transcript_competitor']]),'missing spliced-reference control'
    return {'passed':True,'planted_100_149_orientations':2,'planted_150_249_orientations':2,'negative_or_not_testable_reads':6,'spliced_reference_veto_exercised':True,'reverse_complement_model_id_recovers':True}

def main(mode):
    assert __debug__ and os.environ['TMPDIR']==str(H) and H.stat().st_mode&0o077==0
    os.umask(0o077);lock=(H/'rescue.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    assert sha(BINARY)=='b411b9e3ab09456730618add91123a957867921f0f9737c395c15e51cbd7481a' and sha(S/'dna_census/literal_panel.cpp')=='0971ce6b022157b24a209e5bd9793c54db7eebf72a43c9a5bb0d710252ab2b11'
    src=[Path(__file__),Path(__file__).with_name('rescue.py'),Path(__file__).with_name('heldout_inputs.py'),S/'census_pilot_review.py',S/'census_splice_compare.py',S/'census_nominate.py',S/'census_refine.py',S/'dna_census/literal_panel.cpp',PLAN]
    cfg={'method_sha256':{p.name:sha(p) for p in src},'exact_counter_sha256':sha(BINARY),'qualification':'frozen procedure and controls before outcome inspection; only a held-out method gate, not a specimen callset','cpu_cap':16,'wall_clock_deadline':None}
    put(O/'rescue-method.json',cfg,0o644);bind=sha(O/'rescue-method.json');f=unit('rescue-public-fixture',bind,fixture);assert f['checks']['passed']
    put(O/'synthetic-gate.json',{'method_sha256':bind,'seal_sha256':sha(H/'rescue-public-fixture/seal.json'),**f['checks']},0o644);print('FROZEN RNA RESCUE FIXTURE PASSED',flush=True)
    if mode=='fixture':return
    done=j(O/'heldout-observations.json');assert done['inputs_sha256']==sha(O/'heldout-inputs.json');inputs=j(O/'heldout-inputs.json');assert inputs['methods_sha256'][str(PLAN.relative_to(S.parent))]==sha(PLAN)
    for p in (REF,FAI,GFF,A/'gencode.v37.pc_transcripts.fa.gz'):
        assert sha(p)==inputs['input_sha256'][str(p.relative_to(R))]
    for tag,v in done['sealed_units'].items():
        assert sha(H/tag/'seal.json')==v;verify(H/tag,done['inputs_sha256'] if tag=='b01-walk' else done['sealed_units']['b01-walk'])
    config={'method_sha256':bind,'fixture_sha256':sha(O/'synthetic-gate.json'),'observations_sha256':sha(O/'heldout-observations.json')};put(O/'rescue-binding.json',config,0o644)
    def work(t):
        reads=H/'b01-walk/walk/sample.fa';align={a:H/('b01-'+a)/'align' for a in AXES};rows,report=evaluate(reads,REF,FAI,GFF,A/'gencode.v37.pc_transcripts.fa.gz',align,H/'b01-graph/nominations/nominations.tsv',BINARY,t/'review');assert report['spliced_reference_entries']==104760 and report['reference_path_counts']=={'CHM13':25,'GRCh38':195}
        # Count split pairs at source, not just successfully resolved pairs; per-path counts can exceed one.
        with (align['CHM13']/'split-pairs.tsv').open() as f0:q=sum(r['class'] in ('trans','cis_backtrack','same_gene_backtrack','cis_strand_switch','cis_long_gap') for r in csv.DictReader(f0,delimiter='\t'))
        assert q==len(rows)==sum(report['status_pairs'].values()) and report['mapper_physical_paths']==j(align['CHM13']/'mapping.json')['counts']['physical_split'];return report
    final=unit('b01-rescue',sha(O/'rescue-binding.json'),work);report=final['checks'];passed=report['shorter_mapped_arm_bins']['100-149'].get('additional_checked_pairs',0)>0
    put(O/'heldout-rescue.json',{**config,'result_seal_sha256':sha(H/'b01-rescue/seal.json'),'bucket_1_molecules':done['bucket_1_molecules'],'short_arm_increment_gate':passed,'observations':report,'limits':'New observations may remain singletons or library chimeras. No full-library discovery or raw short-read recount here.'},0o644)
    print('HELDOUT SHORT-ARM INCREMENT GATE', 'PASS' if passed else 'HOLD', flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('stage',choices=('fixture','heldout'));main(p.parse_args().stage)
