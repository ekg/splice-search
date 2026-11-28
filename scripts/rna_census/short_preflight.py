#!/usr/bin/env python3
"""Verify parsing/group-vs-model accounting and bind existing raw-library receipts. No real RNA FASTQ scan here."""
import gzip
import os
from pathlib import Path
import random
import subprocess
from unittest.mock import patch
from heldout_inputs import H,O,j,put,sha,unit
import short_recount as sr
from qualify_signatures import T
from census_refine import rc

def fixture(d):
    rng=random.Random(909678);seq=lambda n:''.join(rng.choices('ACGT',k=n));w=[seq(n) for n in (62,66,67,92)];families={};patterns={}
    for i,s in enumerate(w):
        label=f'J{i}';l,r=f'P{i}L',f'P{i}R';families[label]={'family':f'F{i}','model':('M1' if i<2 else 'M4' if i==3 else None),'shared':i==2,'nt':len(s),'left':l,'right':r};patterns[label]={s};patterns[l]={s[:31]};patterns[r]={s[-31:]}
    pd=d/'words.tsv';pd.write_text('label\tword\n'+''.join(f'{k}\t{s}\n' for k,v in patterns.items() for s in v));pairs=[(w[0],w[1]),(w[0],w[1]),(rc(w[1]),w[2]),(w[3][:46],w[3][46:]),(w[0],rc(w[2]))];paths=[]
    for mate in range(2):
        p=d/f'R{mate+1}.gz';paths.append(p)
        with gzip.open(p,'wt') as f:
            for i,pair in enumerate(pairs):
                s=pair[mate];q='I'*len(s)
                if i==4 and mate==0:q=q[:31]+'!'+q[32:]
                print(f'@a{i}/{mate+1}',s,'+',q,sep='\n',file=f)
    lr=d/'fake/L/lane-1';lr.mkdir(parents=True);subprocess.run([T/'scan','fq',pd,*paths,lr/'scan'],check=True);n,counts,ctrl=sr.evidence(lr/'scan/positive.tsv',patterns,families,lr/'validated.jsonl.gz');assert n==4 and [counts[f'J{i}'] for i in range(4)]==[2,3,2,0];put(lr/'seal.json',{'binding':{'configuration':'synthetic'},'checks':{'original_pairs':5,'usable_pairs':5,'compressed_inputs':[{'publisher_md5_verified':False}]*2}});old=d/'fake-old/C-rna-v1';old.mkdir(parents=True);put(old/'L.json',{'sequenced_pairs':5,'qc_fragments':5,'distinct_clean_paired_sequences':0,'J_clean':0,'release_state':'fixture','identity':{'state':'fixture'}})
    with patch.object(sr,'D',d/'fake'),patch.object(sr,'OLD',d/'fake-old'):result=sr.summarize('L',[(1,)],'synthetic',d,families)
    m={r['model']:r for r in sr.load(lr.parent/'models.tsv')};f={r['sequence_family']:r for r in sr.load(lr.parent/'families.tsv')};assert result['families_by_status']=={'one_pair_sequence':1,'two_distinct_pair_sequences':2,'unmeasurable_read_length':1};assert set(m)=={'M1','M4'} and int(m['M1']['Q20_union_fragments'])==3 and int(m['M1']['distinct_paired_sequences'])==2 and m['M4']['status']=='unmeasurable_read_length' and int(f['F2']['shared_model_context'])==1;return {'synthetic_union_fixture_passed':True,'family_counts_and_nonadditive_model_union':True,'shared_family_not_credited_to_model':True,'insufficient_length_not_called_absent':True}

def main():
    assert __debug__ and os.environ['TMPDIR']==str(H);os.umask(0o077);jobs=sr.sources();original=usable=md=ns=0
    for tasks in jobs.values():
        for _,files,hashes,prev,_ in tasks:
            z=j(prev/'scan.json');original+=z['fragments'];usable+=z['qc_fragments'];md+=sum(h is not None for h in hashes);ns+=len(files)
    assert (ns,original,usable,md)==(42,sr.TEMPLATES,sr.USABLE,20);cfg={'runner_sha256':sha(sr.__file__),'fixture_source':sha(__file__),'matcher_sha256':sha(T/'scan'),'previous_targeted_intake':sr.prepare()['checkpoint']};assert cfg['matcher_sha256']==j(O/'signature-scan-fixture.json')['binary_sha256'];u=unit('short-RNA-preflight-v1',cfg,fixture);put(O/'short-RNA-preflight.json',{**cfg,**u['checks'],'fixture_seal_sha256':sha(H/'short-RNA-preflight-v1/seal.json'),'historical_bound_pairs':original,'historical_usable_pairs':usable,'lane_counts':{k:len(v) for k,v in jobs.items()},'raw_inputs_with_publisher_md5_available':md,'raw_inputs_with_only_size_intake':ns-md,'limits':'Previous receipts and synthetic arithmetic only, no new short-read evidence. Verify paired EOF, Q20 totals, physical re-check, publisher MD5 if present, local SHA256 for all and April control before accepting the real benchmark.'},0o644);print('RNA SHORT-READ FIXTURE AND INPUT-RECEIPT PREFLIGHT PASS',flush=True)

if __name__=='__main__':main()
