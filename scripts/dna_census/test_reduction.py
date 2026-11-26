#!/usr/bin/env python3
"""Synthetic across-shard collapse and unit separation; no specimen inputs."""
from pathlib import Path
import tempfile
import reconcile as r

def exercise(root):
    key=lambda pos:r.compact([['GRCh38#0#chr1',pos,'L'],['GRCh38#0#chr2',800,'R'],'A']);cell=r.compact([['GRCh38#0#chr1',0,'L'],['GRCh38#0#chr2',0,'R']]);lines=[]
    def row(k,role,name,seq,start,kind='S'):
        lines.append('\t'.join([kind,k,role,name,seq,start,'1' if kind=='S' else '0','trans' if kind=='S' else 'pair_trans'])+'\n')
    for i in range(3):
        row(key(80),'T',f's{i}',f'SEQ{i}',f'proxy{i}');row(key(81),'T',f's{i}',f'SEQ{i}',f'proxy{i}');row(cell,'T',f's{i}','.',f'pairproxy{i}','P')
    row(key(80),'T','s0','SEQ0','proxy0');row(key(80),'N','n1','SEQ1','proxy3');row(key(82),'N','n2','SEQ1','proxy1');row(key(83),'T','s0','SEQ1','dup');row(key(83),'T','s1','SEQ1','dup');row(key(83),'T','s2','SEQ1','dup');row(cell,'T','s0','.','pairproxy0','P')
    with tempfile.TemporaryDirectory(dir=root,prefix='joint-fixture-') as d:
        p=Path(d);q,t,c,o=r.merge_sorted(sorted(lines),p);assert q['S:T_only']==2 and q['S:both']==q['S:N_only']==1 and q['P:T_only']==1 and q['S:recurrent_T_T_only:primary_True']==q['S:recurrent_T_both:primary_True']==1;assert not c and not o and t=={'T':{'S':10,'P':4},'N':{'S':2,'P':0}};s=[r.json.loads(z) for z in (p/'recurrent-split.jsonl').read_text().splitlines()];assert len(s)==2 and s[0]['support']['T']['names']==3 and s[0]['support']['T']['rows']==4 and s[0]['normal_seen'] and not s[1]['normal_seen'];assert len((p/'qualified-graph-names.tsv').read_text().splitlines())==3;assert len((p/'recurrent-pair-cells.jsonl').read_text().splitlines())==1
    print('GENOME SYNTHETIC JOINT REDUCTION PASS',flush=True)
if __name__=='__main__':exercise(r.H)
