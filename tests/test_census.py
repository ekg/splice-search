"""Target-independent controls; reference/reads synthesized in memory."""
import os
import random
import tempfile
from pathlib import Path
import sys
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import census_nominate as n
import census_refine as r


class Genome:
    def __init__(self,seqs):self.s=seqs;self.ix={k:(len(v),) for k,v in seqs.items()}
    def get(self,c,s,e):return self.s[c][s:e]


class CensusTests(unittest.TestCase):
    def test_reverse_order_and_weak_arm(self):
        anchor='0:1:800,30:1:830,130:1:60,170:1:100';row={'unique':4,'anchors_q_signedContig_ref0':anchor}
        edges,arms,weak=n.segment(row);self.assertEqual(([e.kind for e in edges],arms,weak),(['cis_backtrack'],2,0))
        row={'unique':3,'anchors_q_signedContig_ref0':anchor.rsplit(',',1)[0]};self.assertEqual(n.segment(row),([],1,1))

    def test_minimum_gap_and_microhomology_not_one_cut(self):
        rng=random.Random(23);l=''.join(rng.choices('ACGT',k=800));t=''.join(rng.choices('ACGT',k=800));t=t[:300]+l[295:300]+t[305:]
        g=Genome({'L':l,'R':t});q=l[150:300]+t[305:511];row=dict(left_q_end0=144,right_q_start0=165,left_path='L',right_path='R',left_strand='+',right_strand='+',left_ref_edge0=294,right_ref_edge0=320,left_genes='.',right_genes='.')
        status,alts,_=r.resolve(row,q,g,{});self.assertEqual(status,'local_exact_model');self.assertIn(r.canonical('L','+',300,'R','+',305,''),alts);self.assertIn(r.canonical('L','+',295,'R','+',300,''),alts)
        back=dict(left_q_end0=len(q)-165,right_q_start0=len(q)-144,left_path='R',right_path='L',left_strand='-',right_strand='-',left_ref_edge0=320,right_ref_edge0=294,left_genes='.',right_genes='.')
        self.assertEqual(r.resolve(back,r.rc(q),g,{})[:2],(status,alts))

    def test_short_exon_rescue(self):
        rand=random.Random(39);l=''.join(rand.choices('ACGT',k=1000));t=''.join(rand.choices('ACGT',k=1000));l=l[:400]+'A'+l[401:];t=t[:109]+'C'+t[110:599]+'A'+t[600:]
        # Only four bases of exon 1 survive on this path; no graph node can fit there.
        g=Genome({'L':l,'T':t});q=l[200:400]+'GGG'+t[110:114]+t[600:800];row=dict(left_q_end0=195,right_q_start0=207,left_ref_edge0=395,right_ref_edge0=600,left_path='L',right_path='T',left_strand='+',right_strand='+',left_genes='a',right_genes='b')
        mod={('T','b'):{((100,114),(600,850))}};status,alts,_=r.resolve(row,q,g,mod)
        self.assertEqual(status,'local_exact_model');self.assertIn(r.canonical('L','+',400,'T','+',110,'GGG'),alts)
        self.assertNotIn(r.canonical('L','+',400,'T','+',110,'GGG'),r.resolve(row,q,g,{})[1])

    def test_continuous_template_not_resolved_as_junction(self):
        rng=random.Random(7);s=''.join(rng.choices('ACGT',k=900));row=dict(left_q_end0=150,right_q_start0=154,left_ref_edge0=250,right_ref_edge0=254,left_path='S',right_path='S',left_strand='+',right_strand='+',left_genes='.',right_genes='.')
        self.assertEqual(r.resolve(row,s[100:500],Genome({'S':s}),{})[:2],('single_template_covers_window',[]))

    def test_splice_cigar_both_strands_and_insert(self):
        try:from census_splice_compare import Aln, pairs
        except ImportError:self.skipTest('optional mappy comparison')
        for st,expected in [('+',[500,509,None,None,510,515]),('-',[515,508,507,506,505,500])]:
            a=Aln('chrA',st,0,18,500,516,60,16,18,'10M2I6M')
            self.assertEqual([a.project(i) for i in (0,9,10,11,12,17)],expected)
        a=Aln('chrA','+',0,180,500,780,60,180,180,'80M100N100M')
        b=Aln('chrB','-',185,355,10,180,60,170,170,'170M')
        self.assertEqual(a.project(80),680);self.assertEqual([k for k,*_ in pairs([a,b])],['trans'])

    @unittest.skipUnless(all(os.environ.get(k) for k in ('CENSUS_SMOKE_ROOT','CENSUS_WALK','IMPG')), 'set CENSUS_SMOKE_ROOT, CENSUS_WALK and IMPG for the real-graph controls')
    def test_fixture_cli_and_base_gates(self):
        import census_base_gate as base_gate
        import census_fixture as fixture
        import census_splice_compare as splice
        with tempfile.TemporaryDirectory(dir=os.environ['CENSUS_SMOKE_ROOT']) as td:
            root=Path(td);fx=root/'fixture'
            fixture.run(fx,Path(os.environ['IMPG']),Path(os.environ['CENSUS_WALK']))
            base_gate.gate(fx,root/'base');splice.gate(fx,root/'splice')

if __name__=='__main__':unittest.main()
