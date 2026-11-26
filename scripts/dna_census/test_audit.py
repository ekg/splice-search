#!/usr/bin/env python3
"""Synthetic literal-search and evidence-tier checks for the whole-census follow-up."""
import copy, os, tempfile
from pathlib import Path
import audit_all as a

def check():
    with tempfile.TemporaryDirectory(dir=a.H,prefix='audit-controls-') as d:a.panel_tool(Path(d))
    ref={'flanks':[{'GRCh38#0':1},{'GRCh38#0':1}],'join':[{},{}]};q={'N':{'depth_20bp_by_end':[{'width':20,'min':21},{'width':20,'min':20}],'q20_exact_templates':[0,0]},'T':{m:[3,2] for m in ('q20_exact_templates','distinct_starts','distinct_mate_sequences')}};g={'N':{'local_union_unique_templates':0},'T':{'HQ_SA_split_templates':2,'graph_and_SA':1,'two_observed_mates_supporting_geometry':2}}
    tier=lambda rr,qq,gg,pt:a.classify(rr,qq,gg,pt)[0]
    assert tier(ref,q,g,True)=='paired_DNA_supported';v=copy.deepcopy(g);v['T']['two_observed_mates_supporting_geometry']=0;assert tier(ref,q,v,True)=='unresolved_graph_nomination' and tier(ref,q,v,False)=='split_supported_pair_geometry_not_testable';v=copy.deepcopy(q);v['N']['depth_20bp_by_end'][1]['min']=19;assert tier(ref,v,g,True)=='limited_normal_opportunity';v=copy.deepcopy(q);v['N']['q20_exact_templates'][0]=1;assert tier(ref,v,g,True)=='local_PBMC_support';v=copy.deepcopy(ref);v['flanks'][1]['GRCh38#0']=2;assert tier(v,q,g,True)=='ambiguous_or_ordinary_reference';v=copy.deepcopy(ref);v['join'][0]={'HG00097#1':1};assert tier(v,q,g,True)=='ambiguous_or_ordinary_reference';print('GENOME PUBLIC WORD COUNTER AND SV SUPPORT TIER FIXTURES PASS',flush=True)
if __name__=='__main__':os.umask(0o077);check()
