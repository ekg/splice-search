#!/usr/bin/env python3
"""Actual indexed-BAM fixture for the paired SA scout; no patient data."""
import csv, json, subprocess as sp, sys, tempfile
from pathlib import Path

def run(prog):
    with tempfile.TemporaryDirectory() as d:
        p=Path(d);rg={'contig':'4','start0':500,'end0':3000,'arm1':[1850,2200],'arm2':[800,1200]};(p/'r').write_text(json.dumps(rg));
        def record(name,flag,pos,cig,other='',n=100):return '\t'.join(map(str,[name,flag,'4',pos,60,cig,'*',0,0,'A'*n,'I'*n]))+('\t'+other if other else '')+'\n'
        for role in ('T','N'):
            rows=[record('plain',0,951,'100M'),record('one',0,1951,'50M50S','SA:Z:4,1001,+,50H50M,60,0;')];
            if role=='T':rows += [record('second',16,1951,'50M50S','SA:Z:4,1001,-,50S50M,60,0;'),record('flagged',1024,1951,'50M50S','SA:Z:4,1001,+,50S50M,60,0;')]
            f=p/(role+'.bam');sp.run(['samtools','view','-b','-o',f,'-'],input='@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:4\tLN:5000\n'+''.join(rows),text=True,check=True);sp.run(['samtools','index',f],check=True)
        cmd=[sys.executable,'-B',prog,p/'T.bam',p/'N.bam',p/'r',p/'out'];sp.run(cmd,stdout=sp.DEVNULL,check=True);v,=csv.DictReader((p/'out/clusters.tsv').open(),delimiter='\t');assert (v['pos1'],v['side1'],v['pos2'],v['side2'],v['tumour_templates'],v['normal_templates'],v['locus_label'])==('1000','higher','2000','lower','2','1','inter_arm'),v;depth=list(csv.DictReader((p/'out/depth-by-end.tsv').open(),delimiter='\t'));assert len(depth)==4 and all(x['status']=='assayed' for x in depth) and {x['sample'] for x in depth}=={'T','N'}
        cmd[4]=p/'missing.bam';cmd[-1]=p/'bad';assert sp.run(cmd,stdout=sp.DEVNULL,stderr=sp.DEVNULL).returncode and not (p/'bad/clusters.tsv').exists();print('actual indexed paired BAM, hard clips, reversed cut, flagged duplicate, joint evidence and missing input: PASS')
if __name__=='__main__':run(sys.argv[1])
