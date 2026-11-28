#!/usr/bin/env python3
"""Post-freeze, unfiltered RNA FASTQ survey. Emit a family-level sequence assay even for shared
local contexts. Only model-specific words can vote for a model. Entire word must fit one Q20 mate.
This tests the April-derived junctions in the other RNA libraries, not blind discovery there.
"""
from collections import Counter,defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
import fcntl
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
from heldout_inputs import H,O,R,S,digest_tree,j,put,sha,stat,unit,verify
from collect_rna import jsonl,write_line,canon
from qualify_signatures import T
from census_refine import rc
sys.path.insert(0,str(S/'longitudinal'))
from prepare_cd import prepare
from run_rna import controls as historical_words

OLD=R/'results/longitudinal-v1';RAW=H.parent;D=H/'short-unfiltered-v1';LIBS=('BG_F4','BG_F1','BG_F2','BG_F3','BG_L1','BG_L2','PER_S10','PER_S11');TEMPLATES=809746951;USABLE=803509590

def load(p):
    with p.open() as f:yield from csv.DictReader(f,delimiter='\t')

def nucsha(seq):return hashlib.sha256(seq.encode()).hexdigest()
def marker(label,seq):return label+nucsha(seq)[:24]
def mask(s,q):return ''.join(c.upper() if ord(b)>=53 else 'N' for c,b in zip(s,q,strict=True))

def make_words(d,assays):
    families={};labels=defaultdict(set);flanks={}
    for r in jsonl(assays/'assays.jsonl.gz'):
        if not r.get('family'):continue
        w=r['word'];label='J'+r['id'][1:];left,right=map(canon,(w[:31],w[-31:]));p,q=marker('P',left),marker('P',right);assert flanks.setdefault(p,left)==left and flanks.setdefault(q,right)==right;assert label not in labels;labels[label].add(w);families[label]={'family':r['id'],'model':r['model'],'shared':r['shared'],'nt':len(w),'left':p,'right':q};assert bool(r['shared'])==(r['model'] is None)
    for k,v in flanks.items():labels[k].add(v)
    for k,w in historical_words():labels['JCTRL_'+k if k in ('J','JANY','JFULL') else 'C_'+k].add(canon(w))
    with (d/'words.tsv').open('w') as f:
        print('label\tword',file=f)
        for k,seqs in sorted(labels.items()):
            for s in sorted(seqs):print(k,s,sep='\t',file=f)
    put(d/'families.json',families);return {'families':len(families),'shared_context_families':sum(v['shared'] for v in families.values()),'flanks':len(flanks),'source':'frozen observed bridge words only (31+actual intervening+31); canonical flanks, not biological 5-prime/3-prime inference. Control labels separate.'}

def sources():
    tab=j(RAW/'inputs.json')['libraries'];intake={r['library']:r for r in j(OLD/'A/intake.json')['libraries']};man={r['path']:int(r['bytes']) for r in load(R/'manifests/files.tsv')};mir={r['path']:r for r in load(R/'manifests/mirror-receipts.tsv') if r['status'] in ('ok','verified','existing','published','downloaded')};seen=set();alljobs={}
    for lib in LIBS:
        a=intake[lib];old=j(OLD/'C-rna-v1'/(lib+'.json'));assert a['counting_state']=='count_after_gates' and old['identity']['state']=='consistent_at_tested_sites';rows=[];total=0;counts={r['lane']:r for r in old['lanes']};assert len(counts)==len(tab[lib]);
        for t in tab[lib]:
            lane=t['lane'];d=RAW/'rna-v1'/lib/f'lane-{lane}';receipt=j(d/'receipt.json');q=receipt['binding'];assert q['lib']==lib and q['lane']==lane and q['contract']==old['contract'] and sha(d/'scan.json')==receipt['hashes']['scan.json'];s=j(d/'scan.json');assert s['limit_requested']==0 and s['fragments']==counts[lane]['n'] and s['qc_fragments']==counts[lane]['qc'] and counts[lane]['identity']!='hold_for_review'
            files=[];hashes=[]
            for k,oldinfo in zip(('r1','r2'),q['inputs'],strict=True):
                p=Path(t[k]).resolve();rel=str(p.relative_to(R/'raw'));st=p.stat();assert [rel,st.st_size,st.st_mtime_ns]==oldinfo and st.st_size==man[rel] and p not in seen;seen.add(p);total+=st.st_size;files.append(p);v=mir[rel];assert int(v['bytes'])==st.st_size and v['check'] in ('source-md5','size-only');md=v['md5'] if v['check']=='source-md5' else None;assert md is None or re.fullmatch(r'[a-f0-9]{32}',md);hashes.append(md)
            rows.append((lane,files,hashes,d,sha(d/'receipt.json')))
        assert total==a['raw_fastq_bytes'];alljobs[lib]=rows
    assert len(seen)==42;return alljobs

def digest_fastq(p,md):
    a=hashlib.sha256();b=hashlib.md5();n=0
    with p.open('rb') as f:
        while z:=f.read(4<<20):a.update(z);b.update(z);n+=len(z)
    assert n==p.stat().st_size and (md is None or b.hexdigest()==md),'raw input byte/hash mismatch';return {'sha256':a.hexdigest(),'publisher_md5_verified':md is not None,'compressed_bytes':n}

def evidence(path,patterns,families,out):
    # Source and Q20 verification for every reported positive; paired sequences are duplication proxies, not UMIs.
    n=0;per=Counter();controls=Counter();prior=0
    with path.open() as src,gzip.open(out,'wt',compresslevel=1) as f:
        for line in src:
            i,name,a,qa,b,qb,ls=line.rstrip('\n').split('\t');i=int(i);assert i>prior;prior=i;n+=1;l,r=mask(a,qa),mask(b,qb);labels=ls.split(',');assert len(labels)==len(set(labels));seen=set(labels);positive={k for k in seen if k.startswith('J')};assert positive
            for k in labels:assert any(s in l or s in r or rc(s) in l or rc(s) in r for s in patterns[k]),'positive word did not recheck on a single original Q20 mate'
            ident=nucsha(name.removesuffix('/1'));proxy=nucsha(a.upper()+'|'+b.upper());hits={k for k in positive if k in families};assert all(families[k]['left'] in seen and families[k]['right'] in seen for k in hits);per.update(positive)
            comp=bool(seen&{'C_ALT583','C_ALT648','C_WT5','C_WT3'});jf=bool(seen&{'JCTRL_J','JCTRL_JANY','JCTRL_JFULL'});
            if jf and comp:controls['competing']+=1
            if not comp and 'JCTRL_J' in seen:controls['clean']+=1
            write_line(f,[ident,proxy,sorted(hits),not comp and 'JCTRL_J' in seen])
    return n,per,controls

def lane_scan(lib,task,base,pd,patterns,fam):
    i,paths,md,prev,oldreceipt=task;lr=D/lib;lr.mkdir(exist_ok=True);dest=lr/f'lane-{i}';states=[stat(p) for p in paths];binding={'configuration':base,'library':lib,'lane':i,'old_lane_receipt':oldreceipt,'input_stat':[list(s) for s in states],'expected_md5':md};old=j(prev/'scan.json')
    if dest.exists():z=verify(dest,binding);assert z['checks']['original_pairs']==old['fragments'];return
    d=Path(tempfile.mkdtemp(dir=lr,prefix='.part-'));inh=[digest_fastq(p,m) for p,m in zip(paths,md)];subprocess.run([T/'scan','fq',pd/'words.tsv',*paths,d/'scan'],check=True);scan=d/'scan';n,q,positive,b1,b2,q1,q2=map(int,(scan/'counts.tsv').read_text().split());assert (n,q)==(old['fragments'],old['qc_fragments']) and (q1,q2)==tuple(old['q20_totals'][k] for k in ('R1','R2'));lengths=[{},{}]
    with (scan/'lengths.tsv').open() as f:
        for line in f:
            mate,length,cnt=map(int,line.split());dlen=lengths[mate-1];assert length not in dlen;dlen[length]=cnt
    assert all(sum(h.values())==n for h in lengths) and (b1,b2)==tuple(sum(k*v for k,v in h.items()) for h in lengths) and lengths==[{int(k):v for k,v in old['mate_length_histogram'][m].items()} for m in ('R1','R2')];cnt={k:int(v) for k,v in (l.split('\t') for l in (scan/'label-counts.tsv').read_text().splitlines())};assert cnt.keys()==patterns.keys();
    for k,w in historical_words():assert cnt['JCTRL_'+k if k in ('J','JANY','JFULL') else 'C_'+k]==old['label_counts'][k]
    np,pc,c=evidence(scan/'positive.tsv',patterns,fam,d/'validated.jsonl.gz');assert positive==np and all(pc[k]==cnt[k] for k in cnt if k.startswith('J')) and c['clean']==old['J_clean'] and c['competing']==old['J_competing_fragments'];assert states==[stat(p) for p in paths];z={'binding':binding,'files':digest_tree(d),'checks':{'original_pairs':n,'usable_pairs':q,'positives_including_control':np,'compressed_inputs':inh,'archived_control_counts_reproduced':True}};put(d/'seal.json',z);d.rename(dest);print('RAW RNA LANE VERIFIED',lib,i,n,flush=True)

def summarize(lib,tasks,base,pd,fam):
    d=D/lib;counts=Counter();families=defaultdict(set);model_seq=defaultdict(set);model_count=Counter();names=set();cseq=set();lens=[Counter(),Counter()];n=q=nmd=0;seals={};old=j(OLD/'C-rna-v1'/(lib+'.json'));models={v['model'] for v in fam.values() if v['model']};bestflank=Counter();maxfit=Counter()
    for i,*_ in tasks:
        e=d/f'lane-{i}';z=j(e/'seal.json');assert z['binding']['configuration']==base;seals[str(i)]=sha(e/'seal.json');n+=z['checks']['original_pairs'];q+=z['checks']['usable_pairs'];nmd+=sum(h['publisher_md5_verified'] for h in z['checks']['compressed_inputs']);cnt={k:int(v) for k,v in (line.split('\t') for line in (e/'scan/label-counts.tsv').read_text().splitlines())};counts.update(cnt);c=Counter()
        for ident,proxy,keys,clean in jsonl(e/'validated.jsonl.gz'):
            assert ident not in names,'duplicated positive fragment ID within library';names.add(ident);mids=set();
            if clean:cseq.add(proxy)
            for k in keys:
                c[k]+=1;families[k].add(proxy)
                if mid:=fam[k]['model']:mids.add(mid);model_seq[mid].add(proxy)
            model_count.update(mids)
        assert all(c[k]==cnt[k] for k in fam)
        for line in (e/'scan/lengths.tsv').read_text().splitlines():
            i2,nt,h=map(int,line.split());lens[i2-1][nt]+=h
    assert (n,q,len(cseq))==(old['sequenced_pairs'],old['qc_fragments'],old['distinct_clean_paired_sequences']);cats=Counter();fcats=Counter()
    # No UMI. Neither 2 fragments nor 2 read-pair spellings implies two independently prepared RNAs/libraries.
    with (d/'families.tsv.part').open('w') as f:
        print('sequence_family\tshared_model_context\tbridge_nt\tQ20_fragments\tdistinct_paired_sequences\tfirst_flank_fragments\tsecond_flank_fragments\tlength_eligible_pair_lower_bound\tlength_eligible_pair_upper_bound\tstatus',file=f)
        for k,e in sorted(fam.items()):
            hits=counts[k];distinct=len(families[k]);assert distinct<=hits<=min(counts[e['left']],counts[e['right']]);fit=[sum(v for l,v in hh.items() if l>=e['nt']) for hh in lens];lo,hi=max(fit),min(n,sum(fit));assert hits<=hi;op=min(counts[e['left']],counts[e['right']]);status='two_distinct_pair_sequences' if distinct>=2 else ('one_pair_sequence' if hits else ('unmeasurable_read_length' if hi==0 else ('zero_low_flank_opportunity' if op<10 else 'zero_with_both_flanks_sampled')));fcats[status]+=1
            if e['model']:bestflank[e['model']]=max(bestflank[e['model']],op);maxfit[e['model']]=max(maxfit[e['model']],hi)
            print(e['family'],int(e['shared']),e['nt'],hits,distinct,counts[e['left']],counts[e['right']],lo,hi,status,sep='\t',file=f)
    with (d/'models.tsv.part').open('w') as f:
        print('model\tQ20_union_fragments\tdistinct_paired_sequences\tbest_word_weaker_flank_fragments\tstatus',file=f)
        for mid in sorted(models):
            hits=model_count[mid];div=len(model_seq[mid]);assert div<=hits;status='two_distinct_pair_sequences' if div>=2 else 'one_pair_sequence' if hits else 'unmeasurable_read_length' if maxfit[mid]==0 else 'zero_low_flank_opportunity' if bestflank[mid]<10 else 'zero_with_both_flanks_sampled';cats[status]+=1;print(mid,hits,div,bestflank[mid],status,sep='\t',file=f)
    for k in ('models.tsv','families.tsv'):
        tmp=d/(k+'.part');dst=d/k
        if dst.exists():assert sha(tmp)==sha(dst);tmp.unlink()
        else:tmp.rename(dst)
    r={'configuration':base,'sealed_lanes':seals,'model_table_sha256':sha(d/'models.tsv'),'family_table_sha256':sha(d/'families.tsv'),'library':lib,'original_pairs':n,'usable_pairs':q,'families_by_status':dict(fcats),'model_specific_by_status':dict(cats),'publisher_MD5_inputs':nmd,'other_inputs_local_sha256_and_size':2*len(seals)-nmd,'archived_strict_control':old['J_clean'],'archived_control_state':old['release_state'],'identity_at_tested_sites':old['identity']['state']};put(d/'complete.json',r);return r

def main():
    assert __debug__ and os.environ['TMPDIR']==str(H) and len(os.sched_getaffinity(0))<=12;os.umask(0o077);D.mkdir(exist_ok=True);lock=(D/'owner.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB);p=prepare();assert p['rna']=='count';gate=j(O/'short-RNA-preflight.json');assert gate['runner_sha256']==sha(__file__) and gate['synthetic_union_fixture_passed'] and gate['historical_bound_pairs']==TEMPLATES;s=j(O/'full-RNA-recount.json');assert s['molecules_scanned']==15112246 and s['control_replay_agrees_with_original'] and s['known_control']['exact_112']==434;adir=H/'full-postfreeze-assays-v2';assert sha(adir/'seal.json')==s['assay_sha256'];verify(adir,{'fixture':sha(O/'score-walk-fixture-v2.json'),'frozen_RNA':sha(O/'full-RNA-freeze.json')});assert sha(T/'scan')==j(O/'signature-scan-fixture.json')['binary_sha256'];info=sources();old_runner=S/'longitudinal/run_rna.py';assert sha(old_runner)==j(OLD/'C-rna-v1/BG_F4.json')['contract']['runner'];cfg={'preflight_sha256':sha(O/'short-RNA-preflight.json'),'long_recount_sha256':sha(O/'full-RNA-recount.json'),'input_manifest_sha256':sha(RAW/'inputs.json'),'prior_library_receipts':{lib:sha(OLD/'C-rna-v1'/(lib+'.json')) for lib in LIBS},'intake':p['checkpoint'],'code':sha(__file__),'binary':sha(T/'scan'),'survey':'unfiltered paired reads; union of Q20 exact words within single mates, once per fragment; size and distinct paired-sequence proxies, not UMIs','eligible_libraries':LIBS,'max_concurrent_lanes':6,'deadline':None};put(O/'short-unfiltered-configuration.json',cfg,0o644);cb=sha(O/'short-unfiltered-configuration.json');tag='short-bridge-words-v1';u=unit(tag,cb,lambda d:make_words(d,adir));pd=H/tag;base=sha(pd/'seal.json');patterns=defaultdict(set)
    for row in load(pd/'words.tsv'):patterns[row['label']].add(row['word'])
    fam=j(pd/'families.json');lanes=[]
    for group in ((LIBS[0],),LIBS[1:]):
        jobs=[(lib,task) for lib in group for task in info[lib]]
        with ThreadPoolExecutor(max_workers=min(6,len(jobs))) as pool:
            fs=[pool.submit(lane_scan,lib,task,base,pd,patterns,fam) for lib,task in jobs]
            for future in fs:future.result()
        for lib in group:
            z=summarize(lib,info[lib],base,pd,fam);assert z['archived_control_state']==j(OLD/'C-rna-v1'/(lib+'.json'))['release_state'];lanes.append(z);print('UNFILTERED LIBRARY VERIFIED',lib,z['usable_pairs'],flush=True)
        if group==(LIBS[0],):assert lanes[0]['archived_control_state']=='detected' and lanes[0]['archived_strict_control']==20;print('MATCHED APRIL SHORT RNA CALIBRATION PASS',flush=True)
    assert sum(a['original_pairs'] for a in lanes)==TEMPLATES and sum(a['usable_pairs'] for a in lanes)==USABLE and sum(len(a['sealed_lanes']) for a in lanes)==21;put(O/'short-unfiltered-summary.json',{'configuration':cb,'private_query_seal':base,'input_pairs':TEMPLATES,'usable_pairs':USABLE,'per_library':lanes,'not_assayed':'Libraries outside the adjudicated raw-input set are not negatives. Singletons, chimeras and duplicate fragments are possible. Validating an April-derived sequence is not de novo short-read discovery and not a genotype.'},0o644);print('ALL 21 UNFILTERED RNA LANES VERIFIED',flush=True)

if __name__=='__main__':main()
