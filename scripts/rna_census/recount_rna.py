#!/usr/bin/env python3
"""Post-freeze exact RNA recount: distinguish a molecule with a raw bridge, a stored diagnostic node,
a split-base model, and a shared sequence family that does not uniquely identify one local model.
Only controls in this downstream module; they cannot change a nomination, model or frozen candidate word.
"""
import argparse
from collections import Counter,defaultdict
from contextlib import contextmanager
import csv
import fcntl
import gzip
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tempfile
from heldout_inputs import FAI,H,O,R,W,bucket,digest_tree,fasta,j,put,sha,unit,verify,zmw
from collect_rna import canon,jsonl,write_line
from full_observations import F,TOTAL
from full_graph import FX
from qualify_signatures import T
from freeze_rna import word_label
from census_refine import canonical,rc

SCORE=T.parent/'score-walk-v2';BUILD=SCORE.parent/'score-build-v2.sha256';J=R/'results/syng-flnc-v1/junction';AUD=J.parent/'whole-graph-audit';AT=H/'full-k63-literal-positions'

def loadtab(p):
    with p.open() as f:yield from csv.DictReader(f,delimiter='\t')

def positions(s,seq):
    # Canonical word on + or - strand at *actual read offsets*. A palindrome has just one start.
    for w,sign in ((s,1),(rc(s),-1)):
        if sign==-1 and w==s:continue
        i=seq.find(w)
        while i>=0:yield i,sign;i=seq.find(w,i+1)

@contextmanager
def server(args):
    p=subprocess.Popen(args,stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True)
    try:
        def request(a,b):
            p.stdin.write(f'{a}\t{b}\n');p.stdin.flush();s=p.stdout.readline().rstrip('\n').split('\t');assert s[0]=='OK','native exact or stored-path scorer failed';return tuple(map(int,s[1:]))
        yield request
    finally:
        p.stdin.close();p.stdout.close();code=p.wait();assert code==0,'native scorer exited unsuccessfully'

def node_text(hits):return ','.join(f'{p}:{k}' for p,k in sorted(hits))
def node_hits(s):return {tuple(map(int,y.split(':'))) for y in s.split(',') if y}

def test_score(d):
    fp=FX/'walk/sample.fa';ss=dict(fasta(fp));tilelist=sorted({canon(seq[i:i+63]) for seq in ss.values() for i in range(len(seq)-62) if set(seq[i:i+63])<=set('ACGT')});w=d/'wanted';w.write_text(''.join(s+'\n' for s in tilelist));bind=H/'full-graph-fixture/atlas/forward.bin';subprocess.run([T/'scan','tiles',w,bind,d/'tiles'],check=True);nodes={tilelist[int(i)-1]:int(k) for i,k in (l.split('\t') for l in (d/'tiles').read_text().splitlines())};idx=d/'nodes.tsv';idx.write_text(''.join(f'{k}\t{s}\n' for s,k in nodes.items()));expected={r['path']:int(r['steps']) for r in loadtab(FX/'walk/CHM13.tsv')};assert ss.keys()==expected.keys();req=d/'requests.tsv';pool={};bad={}
    with req.open('w') as f:
        for n,s in ss.items():
            h=set();extra=set()
            for i in range(len(s)-62):
                v=s[i:i+63];k=nodes.get(canon(v));
                if k is not None:
                    id=k if v==canon(v) else -k;h.add((i,id));extra.add((i,-id))
            assert not h&extra
            if h:print(n,len(s),node_text(h|extra),sep='\t',file=f);pool[n]=h;bad[n]=extra
            else:assert expected[n]==0
    with server([SCORE,FX/'graph/pan',idx]) as emit:cnt=emit(req,d/'yes.tsv')
    total=0
    for l in (d/'yes.tsv').read_text().splitlines():
        n,raw=l.split('\t');yes=node_hits(raw);assert yes<=pool[n] and not yes&bad[n] and len(yes)==expected[n];total+=len(yes)
    assert cnt==(len(pool),sum(len(v)*2 for v in pool.values()),total) and total==sum(expected.values())>0;return {'fixture_paths':len(ss),'all_expected_steps':total,'wrong_strand_candidates_rejected':sum(map(len,bad.values()))}

def controls():
    z=j(J/'junction.json');modal=z['modal_nt'];p,=z['modal_partitions'];assert len(modal)==112;rows=list(loadtab(AUD/'tiles.tsv'));assert sorted(int(r['probe_start0']) for r in rows)==[6,17,42];meta={};out={}
    with (AT/'forward.bin').open('rb') as f:
        for row in rows:
            off=int(row['probe_start0']);v=modal[off:off+63];k=int(row['node']);s=canon(v);f.seek(16*k);raw=f.read(16);assert len(raw)==16;fw=int.from_bytes(raw,'little');pack=lambda x:int(''.join(str('ACGT'.index(b)) for b in x),4);assert fw in {pack(s),pack(rc(s))};out[f'C{off}']=(s,k if pack(s)==fw else -k);meta[f'C{off}']=(off,1 if v==s else -1)
    out['C112']=(canon(modal),None);co={r['gene']:r for r in loadtab(J/'rna-implied-parent-coordinates.tsv') if r['reference_path'].startswith('CHM13#')};l,r=co['FGFR3'],co['TACC3'];cut=list(canonical(l['reference_path'],'+',int(l['reference_pos1']),r['reference_path'],'+',int(r['reference_pos1'])-1,p['between_parents_nt']));return out,meta,cut

def panel(tag,d):
    b=j(O/(tag+'-RNA-freeze.json'));f=H/(tag+'-RNA-catalogue-v1');assert b['result_seal']==sha(f/'seal.json');verify(f,b['binding']);raw={r['word_id']:r for r in loadtab(f/'reference-classification.tsv')};assert len(raw)==b['both_strand_screen']['screened_distinct_patterns_all_roles'];assays={};cw={};em=defaultdict(set);direct=defaultdict(set);context=defaultdict(set);freq=defaultdict(set);summary=Counter();cnt=Counter();veto=('CHM13','GRCh38','PC','annotated_RefSeq','annotated_GENCODE')
    for mid,z,w,ext,route,cl in jsonl(f/'provisional.jsonl.gz'):
        k=word_label(w);row=raw[k];
        if any(int(row[n]) for n in veto):continue
        direct[k].add(mid);freq[k].add(z);assert cw.setdefault(k,w)==w
    for r in loadtab(f/'diagnostic.tsv'):
        k=r['word_id'];assert k==word_label(r['word']);assays[k]={'word':r['word'],'model':r['model'],'roles':r['roles'].split(','),'node':None if r['signed_node_canonical']=='.' else int(r['signed_node_canonical'])};em[r['model']].add(k)
    with (f/'competition/hits.tsv').open() as src:
        for line in src:
            _,name,ls=line.rstrip().split('\t');mid=name.split(':')[0]
            for k in ls.split(','):
                if k in direct:context[k].add(mid)
    for k,w in cw.items():
        assert direct[k]<=context[k] and int(raw[k]['multiple_model_contexts'])==int(len(context[k])>1);specific=len(context[k])==1
        v=assays.setdefault(k,{'word':w,'model':None,'roles':[],'node':None});assert v['word']==w and (not specific or v['model'] in direct[k]);assert not(specific^(bool(v['model'] and 'bridge' in v['roles'])))
        v['family']=True;v['shared']=not specific;summary['distinct_sequence_families']+=1;summary['shared_context_families']+=int(not specific)
    with gzip.open(d/'sequence-families.jsonl.gz','wt',compresslevel=1) as f0:
        for k in sorted(direct):write_line(f0,{'id':k,'proposing_models':sorted(direct[k]),'observed_context_models':sorted(context[k]),'discovery_ZMW':len(freq[k])})
    cc,meta,cut=controls();ids=[]
    for m in jsonl(f/'models.jsonl.gz'):
        if cut in m['equivalent_cuts']:ids.append(m['id']);cnt[m['disposition']]+=1
    assert ids,'known base model not recovered by blind discovery';
    for k,(w,node) in cc.items():assays[k]={'word':w,'node':node,'roles':['control'],'model':None}
    with (d/'scan-words.tsv').open('w') as f0,(d/'nodes.tsv').open('w') as ix,gzip.open(d/'assays.jsonl.gz','wt',compresslevel=1) as tab:
        print('label\tword',file=f0);nodes={}
        for k,v in sorted(assays.items()):
            w=v['word'];print(k,w,sep='\t',file=f0);node=v['node'];assert w==canon(w)
            if node is not None:assert len(w)==63 and nodes.setdefault(node,w)==w
            write_line(tab,{'id':k,**v})
        for node,w in sorted(nodes.items()):print(node,w,sep='\t',file=ix)
    return dict(summary,model_specific=len(em),control_base_model_ids=sorted(ids),control_blind_dispositions=dict(cnt),control_family_ids=sorted(k for k in direct if direct[k]&set(ids)),control_input_sha256={p.name:sha(p) for p in (J/'junction.json',J/'rna-implied-parent-coordinates.tsv',AUD/'tiles.tsv',AUD/'audit.json')})

def cohort(tag):
    if tag=='b01':
        d=H/'b01-walk';assert sha(d/'seal.json')==j(O/'heldout-observations.json')['sealed_units']['b01-walk'];u=verify(d,sha(O/'heldout-inputs.json'));p=d/'walk/sample.fa';return [('b01',p,u['checks']['molecules'],u['checks']['bases'],sha(p))]
    x=j(F/'input/complete.json');q=j(O/'full-inputs.json');assert sha(F/'input/complete.json')==q['input_manifest_sha256'] and sum(c['paths'] for c in x['chunks'])==TOTAL and q['zero_duplicate_movie_holes'];return [(c['tag'],F/'input'/(c['tag']+'.fa'),c['paths'],c['bases'],c['sha256']) for c in x['chunks']]

def block(d,panel,fa,n,b,assays,ac,sw,members,families):
    assert sha(fa)==panel['source_sha256'];raw=d/'literal';assert ac(fa,raw)==();nr,nb,positive=map(int,(raw/'counts.tsv').read_text().split());assert (nr,nb)==(n,b);nr=nb=pos=0;nt=np=0
    with (d/'requests.tsv').open('w') as req,(raw/'hits.tsv').open() as f:
        nxt=next(f,None)
        for i,(name,s) in enumerate(fasta(fa)):
            nr+=1;nb+=len(s)
            if nxt is None or int(nxt.split('\t',1)[0])!=i:continue
            _,key,ls=nxt.rstrip().split('\t');assert name==key;found=ls.split(',');assert len(set(found))==len(found);h=set();pos+=1
            for k in found:
                v=assays[k];hit=list(positions(v['word'],s));assert hit,'native exact hit not reproduced on source';id=v['node']
                if id is not None:h.update((a,id*sgn) for a,sgn in hit)
            if h:print(name,len(s),node_text(h),sep='\t',file=req);nt+=1;np+=len(h)
            nxt=next(f,None)
        assert nxt is None and (nr,nb,pos)==(n,b,positive)
    z=d/'stored.tsv';rn,rp,real=sw(d/'requests.tsv',z);assert (rn,rp)==(nt,np);total=0;cc=Counter();fc=defaultdict(Counter);mc=defaultdict(Counter)
    with z.open() as zs,(d/'requests.tsv').open() as requests,(raw/'hits.tsv').open() as f,gzip.open(d/'molecule-votes.jsonl.gz','wt',compresslevel=1) as ledger:
        nxt=next(zs,None);req=next(requests,None)
        for line in f:
            _,name,ls=line.rstrip().split('\t');found=ls.split(',');identifier=zmw(name);yes=set()
            if nxt is not None and nxt.split('\t',1)[0]==name:
                nn,h=nxt.rstrip('\n').split('\t');yes=node_hits(h);assert req.split('\t')[0]==name and yes<=node_hits(req.rstrip().split('\t')[-1]);total+=len(yes);nxt=next(zs,None);req=next(requests,None)
            keys={abs(id) for _,id in yes};models=defaultdict(set);family=[];c=set();port=defaultdict(set)
            for k in found:
                v=assays[k];node=v['node'];placed=node is not None and abs(node) in keys
                if k.startswith('C'):
                    if k=='C112':c.add(k)
                    elif placed:c.add(k);port[k]={(p,1 if id==node else -1) for p,id in yes if abs(id)==abs(node)}
                    continue
                if v.get('family'):family.append(k);fc[k]['N_exact']+=1;fc[k]['N_also_discovery']+=int(identifier in families.get(k,()))
                mid=v['model'];
                if mid:
                    for role in v['roles']:
                        if role=='bridge':models[mid].add('N_exact_bridge')
                        elif role=='extended':models[mid].add('N_extended')
                        elif role=='stored_tile':
                            models[mid].add('N_literal_tile');
                            if placed:models[mid].add('N_walk')
            if c:
                cc['any_stored_control_tile']+=int(bool(c-{'C112'}));cc['three_stored_control_tiles']+=int({'C6','C17','C42'}<=c);cc['exact_112']+=int('C112'in c)
                for k in c:cc[k]+=1
                if {'C6','C17','C42'}<=c:
                    meta=panel['ctrl_offsets'];sets=[]
                    for k,(off,orientation) in meta.items():sets.append({(a-(off if sign*orientation==1 else 112-63-off),sign*orientation) for a,sign in port[k]})
                    cc['three_same_orientation_spacing']+=int(bool(set.intersection(*sets)))
            for mid,seen in models.items():
                mc[mid].update(seen)
                if identifier in members.get(mid,()):mc[mid].update(k+'_also_discovery' for k in seen)
            write_line(ledger,[identifier,{k:sorted(v) for k,v in models.items()},family,sorted(c)])
        assert req is None and nxt is None and real==total
    put(d/'model-counts.json',mc);put(d/'family-counts.json',fc);return {'reads':n,'bases':b,'positive_paths_any_assay_or_control':pos,'literal_tile_positions':rp,'positions_verified_on_stored_path':real,'control':dict(cc)}

def run(tag):
    assert __debug__ and os.environ['TMPDIR']==str(H);os.umask(0o077);lock=(H/(tag+'-recount.lock')).open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB);subprocess.run(['sha256sum','--quiet','-c',BUILD.name],cwd=SCORE.parent,check=True);assert sha(T/'scan')==j(O/'signature-scan-fixture.json')['binary_sha256'];cfg={'python':sha(__file__),'adapter':sha(SCORE),'native_build':sha(BUILD),'matcher':sha(T/'scan')};fx=unit('score-walk-fixture-v2',cfg,test_score);put(O/'score-walk-fixture-v2.json',{'config':cfg,'seal_sha256':sha(H/'score-walk-fixture-v2/seal.json'),**fx['checks']},0o644)
    if tag=='fixture':return
    bind={'fixture':sha(O/'score-walk-fixture-v2.json'),'frozen_RNA':sha(O/(tag+'-RNA-freeze.json'))};u=unit(tag+'-postfreeze-assays-v2',bind,lambda d:panel(tag,d));pd=H/(tag+'-postfreeze-assays-v2');pb=sha(pd/'seal.json');a={v['id']:v for v in jsonl(pd/'assays.jsonl.gz')};cc,meta,cut=controls();root=H/(tag+'-long-recount-v2');root.mkdir(exist_ok=True);overall=Counter();ctrl=Counter();mods=defaultdict(Counter);fs=defaultdict(Counter);seals={};fd=H/(tag+'-RNA-catalogue-v1');observed=defaultdict(set);fq=defaultdict(set)
    for mid,z,k,_,fail in jsonl(fd/'screened-observations.jsonl.gz'):
        if not fail:observed[mid].add(z)
        if k in a and a[k].get('family'):fq[k].add(z)
    with server([T/'scan','serve-fa',pd/'scan-words.tsv']) as ac,server([SCORE,W/'graph/pan',pd/'nodes.tsv']) as sw:
        for lab,fa,n,b,h in cohort(tag):
            dest=root/lab;config={'panel_sha256':pb,'source_sha256':h};assert sha(fa)==h
            if dest.exists():z=verify(dest,config)
            else:
                d=Path(tempfile.mkdtemp(dir=root,prefix='.'+lab+'-'));st=block(d,dict(config,ctrl_offsets=meta),fa,n,b,a,ac,sw,observed,fq);z={'binding':config,'checks':st,'files':digest_tree(d)};put(d/'seal.json',z);d.rename(dest)
            seals[lab]=sha(dest/'seal.json');st=z['checks'];assert (st['reads'],st['bases'])==(n,b);ctrl.update(st['control']);overall.update({k:v for k,v in st.items() if k!='control'})
            for mid,v in j(dest/'model-counts.json').items():mods[mid].update(v)
            for k,v in j(dest/'family-counts.json').items():fs[k].update(v)
            if len(seals)==1 or len(seals)%10==0:print('RNA EXACT + STORED RECOUNT BLOCKS',tag,len(seals),flush=True)
    assert overall['reads']==(TOTAL if tag=='full' else 151154) and set(observed)==set(mods) and set(fq)==set(fs);fxsum=u['checks'];sizes={r['id']:r['discovery_ZMW'] for r in jsonl(pd/'sequence-families.jsonl.gz')};assert sizes.keys()==fs.keys()
    for mid,vs in mods.items():assert vs['N_exact_bridge']>=vs['N_exact_bridge_also_discovery']==len(observed[mid]) and vs['N_literal_tile']>=vs['N_walk'] and vs['N_extended']<=vs['N_exact_bridge']
    for k,v in fs.items():assert v['N_exact']>=v['N_also_discovery']==len(fq[k])==sizes[k]
    old=j(AUD/'audit.json');target=Counter()
    if tag=='b01':
        for r in loadtab(AUD/'read-checks.tsv'):
            if bucket(zmw(r['graph_path']))!=1:continue
            assert r['exact_112nt'] in ('0','1');offsets=r['tile_starts0'].split(',');target['any_stored_control_tile']+=1;target['three_stored_control_tiles']+=int(len(offsets)==3);target['exact_112']+=int(r['exact_112nt']);target.update('C'+v for v in offsets)
        assert target['exact_112']==j(O/'heldout-acceptance.json')['exact_112_ZMW_in_heldout']
        # If present, reconcile the acquisition from the archived run whose *reader of the historical
        # Boolean column* failed. It is not a separate biological observation or nominal replication.
        prior=H/'b01-long-recount-v1/b01'
        if prior.exists():
            assert j(prior/'seal.json')['checks']==j(root/'b01/seal.json')['checks']
            for name in ('literal/hits.tsv','stored.tsv','model-counts.json','family-counts.json'):
                assert sha(prior/name)==sha(root/'b01'/name)
    else:
        target.update({'any_stored_control_tile':old['unique_ZMW'],'three_stored_control_tiles':old['tile_combinations']['6,17,42'],'exact_112':old['exact_modal_FLNC']});target.update({'C'+v['probe_start0']:int(v['base_checked_FLNC_paths']) for v in loadtab(AUD/'tiles.tsv')});assert (target['any_stored_control_tile'],target['three_stored_control_tiles'],target['exact_112'])==(464,444,434)
    assert all(ctrl[k]==v for k,v in target.items()) and ctrl['C112']==ctrl['exact_112'],'targeted control replay failed; do not release';put(root/'model-counts.json',mods);put(root/'family-counts.json',fs);put(root/'complete.json',{'input':bind,'panel_sha256':pb,'sealed_units':seals,'model_counts_sha256':sha(root/'model-counts.json'),'family_counts_sha256':sha(root/'family-counts.json')});put(O/(tag+'-RNA-recount.json'),{'context':tag,'frozen_RNA_sha256':bind['frozen_RNA'],'assay_sha256':pb,'complete_sha256':sha(root/'complete.json'),'molecules_scanned':overall['reads'],'bases':overall['bases'],'all_discovery_molecule_short_words_reproduced':True,'sequence_families_including_shared':len(fs),'shared_context_families':fxsum['shared_context_families'],'models_with_specific_observed_bridge':len(mods),'models_with_scoreable_stored_tile':len({v['model'] for v in a.values() if v['model'] and 'stored_tile' in v['roles']}),'known_control':dict(ctrl),'control_replay_agrees_with_original':True,'control_blind_dispositions':fxsum['control_blind_dispositions'],'scope':'N_walk credits only actual base-checked, balanced individual stored crossing nodes; N_exact_bridge counts whole words even when no node is scoreable. Shared sequence families have their own exact counts, not attributable to single competing local models.'},0o644);print('RNA EXACT AND STORED RECOUNT VERIFIED',tag,overall['reads'],flush=True)

if __name__=='__main__':
    arg=argparse.ArgumentParser();arg.add_argument('stage',choices=['fixture','b01','full']);run(arg.parse_args().stage)
