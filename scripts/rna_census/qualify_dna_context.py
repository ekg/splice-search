#!/usr/bin/env python3
"""Test post-freeze registration on previously qualified PUBLIC synthetic panels. No RNA/DNA specimen lookup."""
import os
from pathlib import Path
import subprocess
from heldout_inputs import H,O,R,fasta,j,sha,unit,put
import compare_dna as c

FX=R/'scratch/impg-junction-landing-v1/installed-fixture-01'

def geometry():
    vs={('D',0):(('a',110,'L'),('b',400,'R'),'AG')};tx=[('a','+','ta',[(90,105),(109,120)]),('b','+','tb',[(392,405),(420,450)])];idx=c.MatchIndex(vs,tx);direct=['a','+',110,'b','+',400,'AG'];reverse=c.reverse(direct);assert 'same_coupled_cuts_and_insert'in idx.find([direct])['D'] and 'same_coupled_cuts_and_insert'in idx.find([reverse])['D'];assert 'same_coupled_cuts_and_insert' not in idx.find([[*direct[:-1],'CT']])['D'];spliced=['a','+',105,'b','+',420,''];found=idx.find([spliced])['D'];assert set(found)=={'transcript_span','both_RNA_exon_boundaries'} and set(idx.find([c.reverse(spliced)])['D'])==set(found)
    separate=c.MatchIndex(vs,[('a','+','one',[(90,105)]),('a','+','two',[(108,120)]),tx[1]]);assert not separate.find([spliced]);assert not idx.find([['a','+',118,'b','+',420,'']]);assert not idx.find([['a','+',105,'b','-',421,'']])
    m={'id':'test','end1':['a',10,'L'],'end2':['b',20,'R'],'insert':'','coupled':[[10,20],[11,21]]};trans={('a',10):('x',200,True),('b',20):('y',300,False),('a',11):('x',199,True),('b',21):('y',301,False)};variants,op=c.placed_variants([m],trans);assert op['test']==(2,2) and variants['test',0]==(('x',200,'R'),('y',300,'R'),'');ix=c.MatchIndex(variants,[]);assert 'same_coupled_cuts_and_insert'in ix.find([['x','-',200,'y','+',300,'']])['test'];assert not ix.find([['x','-',200,'y','+',301,'']]);none,op=c.placed_variants([m],{k:v for k,v in trans.items() if k in (('a',10),('b',21))});assert not none and op['test']==(0,2);return True

def oracle(d):
    assert geometry();pin=j(FX/'fixture.json');assert pin['passed'] and pin['tool_sha256']==sha(c.IMPG) and pin['AGC_sha256']==sha(FX/'panel.agc');ref='REF#0#one';target='E#1';cases={'forward':5300,'reverse':15300,'duplicate':20900,'no_context':1000,'edge':3,'masked':22900};ledger=d/'cuts.jsonl';ledger.write_text(''.join(c.compact({'id':k,'end1':[ref,p,'L'],'end2':[ref,p,'R'],'insert':'','coupled':[[p,p]]})+'\n' for k,p in cases.items()));out=d/'native'
    with (d/'native.log').open('wb') as f:subprocess.run([c.IMPG,'junction-query','--index',FX/'graph','--assemblies',FX/'panel.agc','--sets',target+',REF#0','--examples','2','--models',ledger,'--out',out,'-t','2','-v','0'],check=True,stdout=f,stderr=f)
    done=j(out/'complete.json');assert done['paths_assessed']==3 and done['models']==len(cases) and sha(out/'summary.jsonl')==done['summary_sha256'];ss=dict(fasta(FX/'panel.fa'));gr=next(n for n in ss if n.startswith(target+'#'));hits={w['id']:w for w in c.jl(out/'hits.jsonl') if w['set']==target and w['unique_flanks_in_reporting_and_target_set']};assert set(hits)=={'forward','reverse'}
    class Ref:
        def get(self,n,a,b):return ss[n][a:b]
    for z in c.jl(out/'summary.jsonl'):
        k=z['id'];eligible=c.unique_widths(z,'REF#0',target)
        if k in hits:
            p=cases[k];w=eligible[0];pos=c.check_witness(hits[k],ref,p,w,Ref(),target);word=ss[ref][p-w:p+w];rev=k=='reverse';needle=c.rc(word) if rev else word;assert ss[gr].count(needle)==1 and pos==(gr,ss[gr].index(needle)+w,'-' if rev else '+')
        else:
            assert not eligible
            if k=='duplicate':assert target in z['ambiguous_only_sets'] and z['literal']['joined96']['by_set'][target]==2
            if k=='no_context':assert target not in z['literal']['joined40']['by_set']
            if k in ['edge','masked']:assert z['literal']['joined40']['status']=='not_assessed'
    return {'public_toy_queries':len(cases),'two_reference_axis_orientations_verified':True,'duplicated_absent_masked_edge_not_assigned':True,'same_transcript_not_gene_envelope':True,'coupled_cut_pairs_not_Cartesian':True,'insert_and_reverse_complement_observed_in_order':True}

def main():
    assert __debug__ and os.environ['TMPDIR']==str(H);os.umask(0o077);b={'method_sha256':sha(c.__file__),'fixture_sha256':sha(__file__),'impg_sha256':sha(c.IMPG),'public_source':sha(FX/'fixture.json')};q=unit('post-RNA-DNA-public-fixture-v1',b,oracle);put(O/'RNA-DNA-context-fixture.json',{'passed':True,**b,'seal':sha(H/'post-RNA-DNA-public-fixture-v1/seal.json'),**q['checks']},0o644);print('POST-RNA DNA REFERENCE-REGISTRATION AND GEOMETRY FIXTURES PASS',flush=True)

if __name__=='__main__':main()
