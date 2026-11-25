#!/usr/bin/env python3
"""Host only: unfiltered, single-mate exact sequence assay. Durable/private lane checkpoints; aggregate release only."""
import collections as co, concurrent.futures as cf, csv, fcntl, hashlib, json, math, os, re, shutil, subprocess, sys, tempfile
from pathlib import Path
from prepare_cd import prepare

R=Path('/moosefs/erikg/fgfr3-tacc3'); O=R/'results/longitudinal-v1'; H=R/'scratch/longitudinal-v1/host-private'; S=H/'rna-v1'; BIN=H/'bin/fragment_scan-v1'; ROOT=Path(__file__).resolve().parent
SERIES=('BG_F1','BG_F2','BG_F3','BG_L1','BG_L2','PER_S10','PER_S11'); APR='BG_F4'
sha=lambda b:hashlib.sha256(b).hexdigest(); load=lambda p:json.loads(p.read_bytes()); rc=lambda s:s.translate(str.maketrans('ACGT','TGCA'))[::-1]; fmt=lambda j:(json.dumps(j,sort_keys=True,indent=2)+'\n').encode()

def immutable(path,b):
    if path.exists():
        if path.read_bytes()!=b:raise RuntimeError('changed versioned input/output: '+path.name)
    else:
        tmp=path.with_suffix(path.suffix+'.new');tmp.write_bytes(b);tmp.replace(path)

def controls():
    path=R/'results/syng-flnc-v1/junction/junction-probes.fa';raw=path.read_bytes();assert sha(raw)=='7af14fc8cc3e8600f49ec5fedbc6c3a9b712dd694383702602b735f2078b87e9';l=raw.decode().splitlines();x={h[1:]:v for h,v in zip(l[::2],l[1::2])};q=x['FLNC_modal_local_join'];assert len(q)==112 and q[51:60]=='GTGGGATGG';w=[('J',q[17:80]),*[('JANY',q[a:a+63]) for a in (6,17,42)],('JFULL',q),('LF',q[:31]),('RF',q[-31:])];w.extend((label,x[key][19:82]) for label,key in [('ALT583','ex17_to_TACC3_583_comparator'),('ALT648','ex17_to_TACC3_648_comparator'),('WT5','WT_FGFR3_local'),('WT3','WT_TACC3_local')]);assert len(set(s for _,s in w))==len(w)-1;return w

def panel(w):
    target=('label\tword\n'+''.join(k+'\t'+v+'\n' for k,v in w)).encode(); fp=(H/'fp-v1/words.tsv').read_bytes();assert fp.startswith(b'label\tword\n');out=S/'words.tsv';immutable(out,target+fp.split(b'\n',1)[1]);return out

def verify_evidence(p,w):
    # Independent literal search, not the scanner's automaton. Never log identifiers or sequence.
    names=set(); pairs=set(); counters=co.Counter(); distinct_starts=set()
    words=[(k,orient,v) for k,s in w for orient,v in (('+',s),('-',rc(s)))];
    for line in p.open():
        name,a,qa,b,qb=line.rstrip('\n').split('\t');name=re.sub(r'/1$','',name);mask=lambda s,q:''.join(v.upper() if ord(c)>=53 else 'N' for v,c in zip(s,q));seqs=[mask(a,qa),mask(b,qb)];hits=set()
        for k,orient,v in words:
            for i,m in enumerate(seqs):
                loc=m.find(v)
                if loc>=0:
                    hits.add(k)
                    if k=='J':distinct_starts.add((i,orient,loc,len(m)))
        assert hits & {'J','JANY','JFULL','ALT583','ALT648'};counters.update(hits)
        competing=hits & {'ALT583','ALT648','WT5','WT3'}
        if hits & {'J','JANY','JFULL'} and competing:counters['J_competing_fragments']+=1
        if 'J' in hits and not competing:counters['J_clean']+=1; pairs.add((a,b))
        if name in names:raise ValueError('duplicate positive template identifier in lane')
        names.add(name)
    return names,pairs,counters,distinct_starts

def fp(counts,states):
    out={}
    for s in ('HOMALT','HET'):
        n=k=0
        for locus,state in states.items():
            if state!=s:continue
            a=counts.get(locus+'_A',0);r=counts.get(locus+'_R',0)
            if a+r>=8:n+=1;k+=int(a/(a+r)>=.9 if s=='HOMALT' else .2<=a/(a+r)<=.8)
        out[s]=dict(callable=n,concordant_or_balanced=k)
    n=out['HOMALT']['callable'];k=out['HOMALT']['concordant_or_balanced'];out['state']='consistent_at_tested_sites' if n>=15 and k/n>=.90 else 'not_evaluable' if n<15 else 'hold_for_review';return out

def main(mode):
    assert mode in ('calibrate','series') and prepare()['rna']=='count';assert str(Path(os.environ['TMPDIR']).resolve()).startswith(str(R/'scratch')+'/');os.umask(0o077);S.mkdir(mode=0o700,exist_ok=True);lock=(S/'runner.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    libs=load(H/'inputs.json')['libraries']; ledger={x['library']:x for x in load(O/'A/intake.json')['libraries']}; w=controls();words=panel(w);states={r['id']:r['state'] for r in csv.DictReader((H/'fp-v1/loci.tsv').open(),delimiter='\t')};assert len(states)==800; public=O/'C-rna-v1';public.mkdir(mode=0o755,exist_ok=True);public.chmod(0o755)
    contract=dict(runner=sha(Path(__file__).read_bytes()),binary=sha(BIN.read_bytes()),source=sha((ROOT/'fragment_scan.cpp').read_bytes()),words=sha(words.read_bytes()),intake=prepare()['checkpoint']);labels=(APR,) if mode=='calibrate' else SERIES
    if mode=='series':
        a=load(public/(APR+'.json'));assert a['contract']==contract and a['release_state']=='detected' and a['calibration_pass'], 'April calibration not released'
    manifest={r['path']:int(r['bytes']) for r in csv.DictReader((R/'manifests/files.tsv').open(),delimiter='\t')}; tasks=[]; seen=set()
    for lib in labels:
        assert ledger[lib]['counting_state']=='count_after_gates' and libs[lib];total=0
        for t in libs[lib]:
            paths=[Path(t[s]).resolve() for s in ('r1','r2')];stats=[]
            for f in paths:
                key=f.relative_to(R/'raw').as_posix();v=f.stat();assert f not in seen and v.st_size==manifest[key];seen.add(f);stats.append([key,v.st_size,v.st_mtime_ns]);total+=v.st_size
            tasks.append((lib,t['lane'],paths,stats))
        assert total==ledger[lib]['raw_fastq_bytes']
    def scan(task):
        lib,i,paths,stats=task;root=S/lib;root.mkdir(exist_ok=True);done=root/('lane-'+str(i));binding=dict(contract=contract,inputs=stats,lib=lib,lane=i)
        if done.exists():
            receipt=load(done/'receipt.json');assert receipt['binding']==binding and all(sha((done/k).read_bytes())==v for k,v in receipt['hashes'].items());return
        stage=Path(tempfile.mkdtemp(prefix='part-',dir=root));ev=stage/'evidence.tsv';out=stage/'scan.json';env=dict(os.environ,LONGRNA_PRIVATE_EVIDENCE=str(ev));subprocess.run([BIN,words,*paths,out],env=env,check=True);j=load(out);n=j['fragments'];assert n>0 and j['limit_requested']==0 and 0<j['qc_fragments']<=n;assert all(sum(h.values())==n for h in j['mate_length_histogram'].values());_,_,c,_=verify_evidence(ev,w)
        for k in ('J','JANY','JFULL','ALT583','ALT648'):assert c[k]==j['label_counts'][k]
        for k in ('J_clean','J_competing_fragments'):assert c[k]==j[k]
        assert c['JFULL']<=c['J']<=c['JANY'];(stage/'receipt.json').write_bytes(fmt(dict(binding=binding,hashes={p.name:sha(p.read_bytes()) for p in (ev,out)})));stage.rename(done);print(f'LANE CHECKPOINT {lib} {i}: {n} paired fragments',flush=True)
    with cf.ThreadPoolExecutor(max_workers=min(10,len(tasks))) as ex:list(ex.map(scan,tasks))
    for lib in labels:
        cnt=co.Counter();spike=co.Counter();h=[co.Counter(),co.Counter()];q20=[0,0]; qc=n=clean=comp=po=0;names=set();pairs=set();starts=set();lanes=[]
        for t in libs[lib]:
            done=S/lib/('lane-'+str(t['lane']));j=load(done/'scan.json');labels_=j['label_counts'];cnt.update(labels_);n+=j['fragments'];qc+=j['qc_fragments'];clean+=j['J_clean'];comp+=j['J_competing_fragments'];po+=j['pair_only_flanks'];spike.update(j['spike']);nm,ps,c,st=verify_evidence(done/'evidence.tsv',w);assert not nm&names, 'duplicated positive template identifiers across lanes';names.update(nm);pairs.update(ps);starts.update(st)
            for i,r in enumerate(('R1','R2')):h[i].update(j['mate_length_histogram'][r]);q20[i]+=j['q20_totals'][r]
            lanes.append(dict(lane=t['lane'],n=j['fragments'],qc=j['qc_fragments'],J_clean=j['J_clean'],identity=fp(labels_,states)['state']))
        identity=fp(cnt,states);identity_ok=identity['state']=='consistent_at_tested_sites' and all(z['identity']!='hold_for_review' for z in lanes);rate=clean*1e6/qc;from scipy.stats import chi2
        ci=[float(chi2.ppf(.025,2*clean)/2/qc*1e6) if clean else 0.,float(chi2.ppf(.975,2*clean+2)/2/qc*1e6)];opportunity=cnt['LF']>=10 and cnt['RF']>=10 and spike['J']>=50
        status='indeterminate';
        if identity_ok and opportunity:
            if clean>=2 and len(pairs)>=2:status='detected'
            elif cnt['JANY']==0:status='not_detected_at_stated_sensitivity'
        j=dict(library=lib,contract=contract,release_state=status,sequenced_pairs=n,qc_fragments=qc,J_clean=clean,raw_Q20_votes={k:cnt[k] for k in sorted(set(k for k,v in w))},distinct_clean_paired_sequences=len(pairs),distinct_J_mate_offset_length_strand=len(starts),positive_ID_overlap=0,J_competing_fragments=comp,pair_only_flanks=po,identity=identity,spike=dict(spike),rate_per_million_QC=rate,poisson_95_CI=ci,one_sided_95_upper_per_million_if_zero=float(-math.log(.05)*1e6/qc) if clean==0 else None,calibration_pass=(lib==APR and status=='detected' and all(x['identity']=='consistent_at_tested_sites' for x in lanes)),lanes=lanes,mate_length_range=[[min(map(int,m)),max(map(int,m))] for m in h],fraction_bases_Q20=[q20[i]/sum(int(k)*v for k,v in m.items()) for i,m in enumerate(h)])
        dest=public/(lib+'.json');immutable(dest,fmt(j));dest.chmod(0o644);print('LOCAL RNA',lib,status,clean,'/',qc,'QC pairs;',len(pairs),'distinct clean paired sequences',flush=True)
if __name__=='__main__':main(sys.argv[1])
