#!/usr/bin/env python3
"""Build and gate a tiny labelled graph independent of the patient's genes/sequences."""
import csv
import json
import os
from pathlib import Path
import random
import subprocess
import sys

PREFIX='CDC001_AprFemur_FLNC#0#'
RC=str.maketrans('ACGT','TGCA')
def rc(s):return s.translate(RC)[::-1]

def run(base, impg, scanner):
    base.mkdir(); refdir=base/'graph';refdir.mkdir();rng=random.Random(987345)
    c1,c2,c3=(''.join(rng.choices('ACGT',k=18000)) for _ in range(3))
    # Exact paralog and six bases compatible with either side of a different junction.
    c3=c3[:2000]+c2[8500:9100]+c3[2600:];c2=c2[:4000]+c1[1794:1800]+c2[4006:]
    dna={'chr1':c1,'chr2':c2,'chr3':c3}
    refs=''.join(f'>{asm}#0#{ch}\n{s}\n' for asm in ('CHM13','GRCh38') for ch,s in dna.items());(base/'ref.fa').write_text(refs)
    exons={'A':('chr1',[(800,2000),(2400,3600)]),'D':('chr1',[(8200,11000)]),'B':('chr2',[(1700,5000)]),'C':('chr3',[(7400,9600)]),'P1':('chr2',[(8500,9100)]),'P2':('chr3',[(2000,2600)])}
    with (base/'features.gff3').open('w') as f:
        print('##gff-version 3',file=f)
        for g,(ch,intervals) in exons.items():
            for j,(l,r) in enumerate(intervals):print('CHM13%230%23'+ch,'fixture','exon',l+1,r,'.','+','.',f'ID=e{g}{j};Parent=tx{g};gene={g}',sep='\t',file=f)
    # Expected classes/orientations in native read order. Bounds must include the truth
    # (up to the local base-equivalence interval); no patient probes go into this fixture.
    reads={};truth={};labels={}
    def add(id,tag,s,*edges):
        name=PREFIX+'sim/'+id;reads[name]=s;truth[name]=list(edges);labels[name]=tag
    def edge(kind,ch,s,ch2,t,lo,hi):return [kind,ch,s,ch2,t,lo,hi]
    a=c1[1050:1700];b=c2[2500:3150];d=c1[9000:9650];c=c3[7670:8320];ins='CGTAGAC'
    trans=edge('trans','chr1','+','chr2','+',650,650); back=edge('cis_backtrack','chr1','+','chr1','+',650,657)
    add('1/ccs','trans',a+b,trans);add('1/reissued','duplicate',a+b,trans)
    add('2/ccs','stagger',a[60:]+b,edge('trans','chr1','+','chr2','+',590,590))
    add('3/ccs','reverse_complement',rc(a+b),edge('trans','chr2','-','chr1','-',650,650))
    add('4/ccs','inserted_cis',d+ins+a,back);add('5/ccs','reverse_cis',rc(d+ins+a),edge('cis_backtrack','chr1','-','chr1','-',650,657))
    add('6/ccs','orientation',a+rc(b),edge('trans','chr1','+','chr2','-',650,650))
    add('7/ccs','colinear',a+d,edge('cis_colinear_intergenic','chr1','+','chr1','+',650,650))
    add('8/ccs','three_arms',d+b+c,edge('trans','chr1','+','chr2','+',650,650),edge('trans','chr2','+','chr3','+',1300,1300))
    add('9/ccs','microhomology',c1[1150:1800]+c2[4006:4656],edge('trans','chr1','+','chr2','+',644,650))
    add('10/ccs','cis_flip',a+rc(d),edge('cis_strand_switch','chr1','+','chr1','-',650,650))
    add('11/ccs','ordinary_splice',c1[1200:2000]+c1[2400:2890]);add('12/ccs','separate_A',a);add('13/ccs','separate_B',b)
    add('14/ccs','paralog_not_unique',a+c2[8510:9080]);add('15/ccs','short_arm_not_strong',a+c3[8000:8031]);add('16/ccs','seed_free',c3[8000:8040]);
    (base/'reads.fa').write_text(''.join(f'>{n}\n{s}\n' for n,s in reads.items()));(base/'paths.fa').write_text(refs+(base/'reads.fa').read_text());(base/'truth.json').write_text(json.dumps(dict(truth=truth,labels=labels),indent=2)+'\n')
    subprocess.run([str(impg),'syng','-t','2','-v','0','--syncmer-length','63','--smer-length','8','--syncmer-seed','7','--position-sample-rate','256','-f',str(base/'paths.fa'),'-o',str(refdir/'pan')],cwd=refdir,check=True)
    subprocess.run([str(scanner),str(refdir/'pan'),str(base/'ref.fa'),str(base/'reads.fa'),str(base/'walk'),'1','0','2'],check=True)
    import census_nominate
    census_nominate.run(base/'walk',base/'features.gff3',base/'nominations')
    with (base/'nominations/nominations.tsv').open() as f:obs=list(csv.DictReader(f,delimiter='\t'))
    results=[];errors=[]
    for name,expect in truth.items():
        rows=[r for r in obs if r['path']==name]; found=[]
        for r in rows:found.append([r['class'],r['left_path'].split('#')[-1],r['left_strand'],r['right_path'].split('#')[-1],r['right_strand'],int(r['left_q_end0']),int(r['right_q_start0'])]);
        passed=len(expect)==len(found) and all(e[:5]==o[:5] and o[5]<=e[6]+3 and o[6]>=e[5]-3 for e,o in zip(expect,found))
        results.append(dict(case=labels[name],expected=expect,observed_anchor_bounds=found,passed=passed));
        if not passed:errors.append(labels[name])
    summary=json.loads((base/'nominations/summary.json').read_text()); assert summary['sample_ZMW']==len(reads)-1
    with (base/'nominations/locus-pairs.tsv').open() as f: pairs=list(csv.DictReader(f,delimiter='\t'))
    ab,=[r for r in pairs if (r['class'],r['locus_A'],r['orient_A'],r['locus_B'],r['orient_B'])==('trans','chr1:A','+','chr2:B','+')];assert int(ab['nominated_ZMW_not_junction_support'])==4 # incl. different microhomology join; duplicate not counted
    (base/'gate.json').write_text(json.dumps(dict(errors=errors,cases=results,passes=len(results)-len(errors)),indent=2)+'\n')
    if errors:raise ValueError(f'Control failures (see gate.json): {errors}')
    print(f'CENSUS FIXTURE GATE PASSED ({len(results)} paths; {summary["sample_ZMW"]} molecules)',flush=True)

if __name__=='__main__':
    run(*(Path(x).resolve() for x in sys.argv[1:]))
