#!/usr/bin/env python3
"""Check local allele models against independently planted base coordinates in the fixture."""
import csv
import gzip
import json
from pathlib import Path
import subprocess
import sys
from census_refine import canonical, fasta, rc, run


def gate(fixture,out):
    out.mkdir();fa=fixture/'ref.fa';fai=out/'ref.fa.fai';subprocess.run(['samtools','faidx','--fai-idx',str(fai),str(fa)],check=True)
    run(fixture/'nominations/nominations.tsv',fixture/'reads.fa',fa,fai,fixture/'features.gff3',out/'local')
    # Interbase coordinates from the generator, not learned from graph hits.
    c1,c2,c3=('CHM13#0#chr'+x for x in '123');trans=canonical(c1,'+',1700,c2,'+',2500,'');back=canonical(c1,'+',9650,c1,'+',1050,'CGTAGAC');labels=json.loads((fixture/'truth.json').read_text())['labels']
    truth={'trans':[trans],'duplicate':[trans],'stagger':[trans],'reverse_complement':[trans],'inserted_cis':[back],'reverse_cis':[back],'orientation':[canonical(c1,'+',1700,c2,'-',3150,'')],'colinear':[canonical(c1,'+',1700,c1,'+',9000,'')],'three_arms':[canonical(c1,'+',9650,c2,'+',2500,''),canonical(c2,'+',3150,c3,'+',7670,'')],'microhomology':[canonical(c1,'+',1800,c2,'+',4006,'')],'cis_flip':[canonical(c1,'+',1700,c1,'-',9650,'')]}
    seqs=dict(fasta(fa))
    def allele(t,dl=0,dr=0):
        c,s,l,d,u,r,ins=t;a=seqs[c];b=seqs[d];L=40+dl;R=40-dr
        return (a[l-L:l] if s=='+' else rc(a[l:l+L]))+ins+(b[r:r+R] if u=='+' else rc(b[r-R:r]))
    def equivalent(t,o):
        if (t[0],t[1],t[3],t[4])!=(o[0],o[1],o[3],o[4]):return False
        dl=(o[2]-t[2])*(1 if t[1]=='+' else -1);dr=(o[5]-t[5])*(1 if t[4]=='+' else -1)
        return max(abs(dl),abs(dr))<=12 and allele(t)==allele(o,dl,dr)
    with (out/'local/local-models.tsv').open() as f:models={r['local_model_id']:json.loads(r['equivalent_models_CHM13_interbase0_JSON']) for r in csv.DictReader(f,delimiter='\t')}
    calls={}
    with gzip.open(out/'local/local-model-evidence.tsv.gz','rt') as f:
        for r in csv.DictReader(f,delimiter='\t'):calls.setdefault(labels[r['path']],[]).append(r['local_model_id'])
    report={}
    for label in labels.values():
        actual=calls.get(label,[]);expected=truth.get(label,[])
        ok=len(actual)==len(expected) and all(mid in models and all(equivalent(t,o) for o in models[mid]) for t,mid in zip(expected,actual))
        report[label]={'pass':ok,'expected':len(expected),'observed':actual}
    assert calls['trans']==calls['duplicate']==calls['reverse_complement']==calls['stagger'];assert calls['inserted_cis']==calls['reverse_cis']
    (out/'gate.json').write_text(json.dumps(report,indent=2)+'\n');errors=[k for k,v in report.items() if not v['pass']]
    if errors:raise ValueError(f'Base-equivalence gate failed: {errors}')
    print('BASE MODEL FIXTURE GATE PASSED',flush=True)

if __name__=='__main__':gate(*(Path(x) for x in sys.argv[1:]))
