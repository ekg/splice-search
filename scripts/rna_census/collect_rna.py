#!/usr/bin/env python3
"""Join blind graph observations to complete splice placements on the SAME molecule, prior to a DNA comparison.
Keep single-chain intergenic/read-through candidates separate from physical splits. Unresolved rows retained.
Spool only the already enumerated mapper-pair paths for the previously qualified secondary route so its
whole-reference uniqueness/ordinary-splice check runs once, not once per block. No control/gene seeds.
"""
import argparse
from collections import Counter, defaultdict
from contextlib import ExitStack
import csv
import fcntl
import gzip
import hashlib
import json
import os
from pathlib import Path
from heldout_inputs import A, FAI, GFF, H, O, REF, R, S, bucket, fasta, j, put, sha, unit, verify, zmw
from full_observations import F, TOTAL, check_previous
from rescue import AXES, canon, evaluate
from qualify_heldout import BINARY
from census_pilot_review import load, same_boundary
from census_refine import canonical, compact, rc
from census_splice_compare import PHYS, centres, centre_status, pairs, read_alns

OK='source_checked_split_for_review';GOK='graph_split_two_axes';COL='colinear_single_placement_two_axes'
csv.field_size_limit(32*1024*1024)

def enc(x):return hashlib.sha256(compact(x).encode()).hexdigest()
def modelid(alts):return 'M'+enc(alts)[:24]
def jsonl(p):
    with gzip.open(p,'rt') as f:
        for line in f:yield json.loads(line)

def write_line(f,obj):f.write(compact(obj)+'\n')

def window(g,obs,seq,alts):
    rep=tuple(alts[0]);(a,b,_,_),native=json.loads(obs['native_query_bounds_matches_and_equivalent_cuts']);distance=None
    for i,jj,lc,cr,ins in native:
        t=(g['left_path'],g['left_strand'],lc,g['right_path'],g['right_strand'],cr,ins)
        if canonical(*t)!=rep:continue
        assert seq[i:jj]==ins and a<=i<=jj<=b;distance=min(i-a,b-jj)
        def get(n):
            if i<n or len(seq)-jj<n:return None
            s=seq[i-n:jj+n];return canon(s) if set(s)<=set('ACGT') else None
        return get(31),get(50),distance
    raise ValueError('model has no equivalent native cuts')

def spool_one(tag,reads,noms,local,axes,out,counters):
    # Same path (not same symbol/nearest chromosome) is compulsory. All inputs already closed and hashed.
    graph=defaultdict(list);chphys=defaultdict(list);models={};ledgers={};ww={}
    for g in load(noms):graph[g['path']].append(g)
    for m in load(axes['CHM13']/'split-pairs.tsv'):
        if m['class'] in PHYS:
            if 'cw' not in out:
                out['cw']=csv.DictWriter(out['splits'],m.keys(),delimiter='\t',lineterminator='\n');out['cw'].writeheader()
            out['cw'].writerow(m);chphys[m['path']].append(m)
    for n in chphys:
        for g in graph.get(n,[]):
            if 'gw' not in out:
                out['gw']=csv.DictWriter(out['nom'],g.keys(),delimiter='\t',lineterminator='\n');out['gw'].writeheader()
            out['gw'].writerow(g)
    wanted=graph.keys()|chphys.keys();qnames={n.encode() for n in wanted};candidates={n.encode() for n in chphys};pafs={}
    for ax in AXES:
        def select():
            with gzip.open(axes[ax]/'hits.paf.gz','rb') as f:
                for line in f:
                    name=line.split(b'\t',1)[0]
                    if name in qnames:
                        if name in candidates:out[ax].write(line)
                        yield line.decode()
        pafs[ax]=dict(read_alns(select()))
    assert chphys.keys()<=pafs['CHM13'].keys()
    for m in load(local/'local-models.tsv'):
        mid=m['local_model_id'];alts=json.loads(m['equivalent_models_CHM13_interbase0_JSON']);assert modelid(alts)==mid and mid not in models;models[mid]=alts
    for x in load(local/'local-model-evidence.tsv.gz'):
        key=x['path'],int(x['edge0']);assert key not in ledgers;ledgers[key]=x
    stats=Counter(inputs=0,bases=0,mapper_physical_paths=0,mapper_physical_pairs=0,graph_edges=0);seen=set()
    for name,s in fasta(reads):
        stats['inputs']+=1;stats['bases']+=len(s)
        if name not in wanted:continue
        assert name not in seen;seen.add(name)
        if name in chphys:print('>'+name,s,sep='\n',file=out['reads']);stats['mapper_physical_paths']+=1;stats['mapper_physical_pairs']+=len(chphys[name])
        ch,gr=(pafs[ax].get(name,[]) for ax in AXES);gh=[h for h in gr if h.qualified];alt=list(pairs(gh));identifier=zmw(name)
        for k,g in enumerate(graph.get(name,[])):
            x=ledgers.pop((name,k));assert x['zmw']==g['zmw']==identifier and x['class']==g['class'];mid=x['local_model_id'];st=x['status'];graph_axis=g['axis_check'];physical=g['class'] in PHYS;assert physical or g['class']=='cis_colinear_intergenic';obs=dict(path=name,zmw=identifier,model=mid,route='graph',edge0=k,axis_check=graph_axis,graph_flags=g['flags'],graph_class=g['class'],base_status=st,genes=[g['left_genes'],g['right_genes']],status=st);stats['graph_edges']+=1
            if mid!='.':
                alts=models[mid];assert st=='local_exact_model';w,lw,dist=window(g,x,s,alts);obs.update(equivalent_cuts=alts,word=w,extended=lw,modelled_parent_min_bp=dist);cs=centre_status(g,ch)[0];obs['CHM13_split_status']=cs;lc,rr=centres(g);q1,q2=lc[0],rr[0];lo,hi=sorted((q1,q2));spans=[h for h in gh if h.q0<=lo<=hi<h.q1];obs['GRCh38_spanning_competitor']=bool(spans)
                corroborated=any(ty in PHYS and same_boundary(g,dict(left_path=l.c,left_strand=l.s,right_path=r.c,right_strand=r.s,left_q1=l.q1,right_q0=r.q0)) and l.project(q1) is not None and r.project(q2) is not None for ty,l,r in alt);obs['GRCh38_physical_pair']=corroborated
                if not w or len(alts[0][-1])>30:status='window_unassessable_or_long_insert'
                elif dist<31:status='less_than_31_modelled_parent_bases'
                elif physical:status=GOK if cs=='two_HQ_split_placements' and corroborated and not spans else 'graph_physical_not_clean_on_both_axes'
                else:
                    compatible=any(h.c.rsplit('#',1)[-1]==g['left_path'].rsplit('#',1)[-1] and h.s==g['left_strand'] and h.project(q1) is not None and h.project(q2) is not None for h in spans)
                    status=COL if cs=='one_HQ_alignment_places_both_centres' and compatible else 'colinear_not_single_placement_on_both_axes'
                obs['status']=status
            write_line(out['graph'],obs);counters[obs['status']]+=1
    assert seen==wanted and not ledgers;return stats

def prep(t,blocks):
    (t/'align-CHM13').mkdir();(t/'align-GRCh38').mkdir();tot=Counter();statuses=Counter();summ={}
    with ExitStack() as stack:
        out={a:stack.enter_context(gzip.open(t/('align-'+a)/'hits.paf.gz','wb',compresslevel=1)) for a in AXES};out.update({k:stack.enter_context((t/p).open('w')) for k,p in [('reads','mapper-physical.fa'),('nom','nominations.tsv'),('splits','align-CHM13/split-pairs.tsv')]});out['graph']=stack.enter_context(gzip.open(t/'graph.jsonl.gz','wt',compresslevel=1))
        for tag,fa,nom,local,axes,expected in blocks:
            s=spool_one(tag,fa,nom,local,axes,out,statuses);assert all(s[k]==v for k,v in expected.items());tot.update(s);summ[tag]=dict(s)
            if len(summ)%20==0:print('GRAPH + MAPPER SOURCES JOINED',len(summ),flush=True)
        if 'gw' not in out:
            from census_nominate import EDGE_COLS
            print(*EDGE_COLS,sep='\t',file=out['nom'])
        if 'cw' not in out:
            from census_splice_compare import EDGE_COLS
            print(*EDGE_COLS,sep='\t',file=out['splits'])
    put(t/'counts.json',summ);return {'counts':dict(tot),'graph_observation_status':dict(statuses)}

def blocks(mode):
    if mode=='b01':
        z=j(O/'heldout-observations.json');wb=z['sealed_units']['b01-walk'];verify(H/'b01-local',sha(O/'heldout-observations.json'))
        for k,h in z['sealed_units'].items():assert sha(H/k/'seal.json')==h;verify(H/k,z['inputs_sha256'] if k=='b01-walk' else wb)
        n=H/'b01-graph/nominations';l=H/'b01-local/models';ax={a:H/('b01-'+a)/'align' for a in AXES};w=H/'b01-walk/walk';e=j(ax['CHM13']/'mapping.json')['counts'];yield 'b01',w/'sample.fa',n/'nominations.tsv',l,ax,{'inputs':z['bucket_1_molecules'],'bases':e['bases'],'graph_edges':j(l/'summary.json')['edges'],'mapper_physical_paths':e['physical_split']};return
    src=j(F/'input/complete.json');ci=j(O/'full-inputs.json');ch=j(O/'full-splice-observations.json');gr=j(O/'full-graph-observations.json');assert ci['paths']==src['paths']==TOTAL and sha(F/'input/complete.json')==ci['input_manifest_sha256'] and sha(O/'full-inputs.json')==ch['source'];g=j(F/'graph/complete.json');assert sha(F/'graph/complete.json')==gr['sealed_graph_sha256'] and g['counts']==gr['counts'] and g['binding']==gr['binding']=={'layout':ci['input_manifest_sha256'],'parity':sha(O/'full-graph-parity.json')};tags={c['tag'] for c in src['chunks']};assert len(tags)==len(src['chunks'])==ci['chunk_count'] and tags==g['sealed_chunks'].keys();axes={a:j(F/a/'complete.json') for a in AXES};assert all(sha(F/a/'complete.json')==ch['axis_receipt_sha256'][a] and z['counts']==ch['axes'][a] and z['sealed_chunks'].keys()==tags and z['config']==sha(O/'full-observations-launch.json') for a,z in axes.items());assert ch['config']==ci['config']==src['config']==sha(O/'full-observations-launch.json')
    for c in src['chunks']:
        tag=c['tag'];fa=F/'input'/(tag+'.fa');gd=F/'graph'/tag;ax={a:F/a/tag for a in AXES};assert sha(fa)==c['sha256'] and sha(gd/'seal.json')==g['sealed_chunks'][tag];gg=verify(gd,{**g['binding'],'input':c})['counts'];checks={}
        for a,d in ax.items():assert sha(d/'seal.json')==axes[a]['sealed_chunks'][tag];checks[a]=verify(d,{'axis':a,'config':src['config'],'input':c})['counts'];assert checks[a]['paths']==c['paths'] and checks[a]['bases']==c['bases']
        assert gg['paths']==c['paths'] and gg['bases']==c['bases'];yield tag,fa,gd/'nominations/nominations.tsv',gd/'local',ax,{'inputs':c['paths'],'bases':c['bases'],'graph_edges':gg['graph_edges'],'mapper_physical_paths':checks['CHM13']['physical_paths'],'mapper_physical_pairs':checks['CHM13']['physical_pairs']}

def rowhashes(p,heldout_only):
    return Counter(hashlib.sha256(json.dumps(r,sort_keys=True,separators=(',',':')).encode()).digest() for r in jsonl(p) if not heldout_only or bucket(r['zmw'])==1)

def main(mode):
    assert __debug__ and os.environ['TMPDIR']==str(H) and H.stat().st_mode&0o077==0;os.umask(0o077);check_previous();lock=(H/(mode+'-collect.lock')).open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB);pc=A/'gencode.v37.pc_transcripts.fa.gz';cfg=j(O/'heldout-inputs.json');assert all(sha(p)==cfg['input_sha256'][str(p.relative_to(R))] for p in [REF,FAI,GFF,pc]);method=j(O/'rescue-method.json');assert sha(BINARY)==method['exact_counter_sha256'] and all(sha(p)==method['method_sha256'][p.name] for p in [Path(__file__).with_name('rescue.py'),S/'census_pilot_review.py',S/'census_refine.py',S/'census_splice_compare.py',S/'census_nominate.py']);up=['full-inputs','full-graph-observations','full-splice-observations','b01-collected'] if mode=='full' else ['heldout-observations','heldout-acceptance'];params={'inputs':{k:sha(O/(k+'.json')) for k in up},'code_sha256':sha(__file__),'method_sha256':sha(O/'rescue-method.json'),'full_graph_parity':sha(O/'full-graph-parity.json'),'scope':'join frozen per-molecule observations, one whole-reference rescue pass; neither ranking nor abundance'};put(O/(mode+'-collection-configuration.json'),params,0o644);cfg=sha(O/(mode+'-collection-configuration.json'));tag=mode+'-combined-observations-v1';p=unit(tag,cfg,lambda d:prep(d,blocks(mode)));t=H/tag;counts=p['checks']['counts'];assert counts['inputs']==(TOTAL if mode=='full' else 151154);tb=sha(t/'seal.json')
    def rescue(d):
        rows,rep=evaluate(t/'mapper-physical.fa',REF,FAI,GFF,pc,{a:t/('align-'+a) for a in AXES},t/'nominations.tsv',BINARY,d/'review');assert len(rows)==counts['mapper_physical_pairs'] and rep['mapper_physical_paths']==counts['mapper_physical_paths'];ref=H/'b01-rescue/review/private-pair-evidence.jsonl.gz';assert sha(ref)==j(H/'b01-rescue/seal.json')['files']['review/private-pair-evidence.jsonl.gz'];assert rowhashes(d/'review/private-pair-evidence.jsonl.gz',mode=='full')==rowhashes(ref,False),'held-out source-checked parity failed';return rep
    v=mode+'-combined-rescue-v1';res=unit(v,tb,rescue);put(O/(mode+'-collected.json'),{'configuration':cfg,'compact_source_seal':tb,'rescue_seal':sha(H/v/'seal.json'),**p['checks'],'rescue_observations':res['checks'],'all_heldout_rescue_rows_reproduced':True,'limits':'Molecule-level sources collected; not the reference-screened catalogue or a prevalence estimate.'},0o644);print('BLIND COMBINED RNA OBSERVATIONS ACCEPTED',mode,counts['inputs'],flush=True)

if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('mode',choices=('b01','full'));main(a.parse_args().mode)
