#!/usr/bin/env python3
"""Joint DNA census. `collect` drains a snapshot of sealed shards WITHOUT calling events;
`finish` requires BOTH source-verified whole-role EOFs. Normal-only/shared inventories remain private.
"""
import collections, csv, hashlib, itertools, json, mmap, os, shutil, subprocess as sp, sys, tempfile
from pathlib import Path
from preflight import H,J,O,R,W,put,st,pilot
from scan_all import lock
import refine
ROOT=H/'normalized'; BIN=1000; CHROM={f'GRCh38#0#chr{c}' for c in [*range(1,23),'X','Y']}
def compact(v):return json.dumps(v,separators=(',',':'),ensure_ascii=True)
def ck(p,w):
    if st.sha(p)!=w:raise RuntimeError('checksum mismatch: '+p.name)
class Reference(refine.Fasta):
    def __init__(self,p):super().__init__(p);self.mm=mmap.mmap(self.f.fileno(),0,access=mmap.ACCESS_READ)
    def get(self,n,a,b):
        L,o,x,y=self.d[n];assert 0<=a<=b<=L
        if a==b:return ''
        loc=lambda p:o+(p//x)*y+(p%x);s=b''.join(self.mm[loc(a):loc(b-1)+1].splitlines()).decode().upper();assert len(s)==b-a;return s

def norm(obs,evidence,ref,role):
    q=collections.Counter();p=collections.Counter()
    with obs.open() as f,evidence.open('x') as out:
        for x in csv.DictReader(f,delimiter='\t'):
            q['rows']+=1;pair=x['mate']=='pair';status=x['status'];assert status in ('review','ordinary_panel_alternative');ends=[(x[f'path{i}'],int(x[f'inner{i}']),x[f'side{i}']) for i in (1,2)];assert all(0<=v<=ref.d[c][0] and side in ('L','R') for c,v,side in ends)
            if pair:
                q['pair_rows']+=1;p[status]+=1
                if status!='review':continue
                cell=sorted((c,v//BIN*BIN,side) for c,v,side in ends);key=compact(cell);rep=0;fragment='.';kind='P'
            else:
                if status!='review':q['panel_alternative']+=1;continue
                m=refine.model(ref,x)
                if m is None:q['not_base_resolved']+=1;continue
                k,rep,_=m;q['base_resolved_rows']+=1;key=compact(k);s=x['same_mate_bases'].upper();fragment=min(s,refine.rc(s));kind='S'
            starts=compact(sorted((x[f'path{i}'],int(x[f'intercept{i}']),x[f'side{i}']) for i in (1,2)))
            out.write('\t'.join((kind,key,role,x['template'],fragment,starts,str(rep),x['class']))+'\n')
    assert q['rows']==sum(q[k] for k in ('pair_rows','panel_alternative','not_base_resolved','base_resolved_rows'));return dict(q),dict(p)

def seal(unit,role,ref,bind,scan_bind):
    s=J(unit/'receipt.json');assert s['configuration_sha256']==scan_bind and s['name']==unit.name and s['role']==role and s['end_pair0']-s['start_pair0']==s['counts']['complete_pairs'];i=st.sha(unit/'receipt.json');dest=ROOT/f'{role}-{unit.name}'
    if dest.exists():
        j=J(dest/'receipt.json');assert (j['scan_receipt_sha256'],j['reduction_config_sha256'])==(i,bind);ck(dest/'records.tsv',j['records_sha256']);return dest
    if shutil.disk_usage(H).free<100*(1<<30):raise RuntimeError('shared disk floor');
    for k,v in s['outputs'].items():ck(unit/k,v)
    tmp=Path(tempfile.mkdtemp(prefix='part-',dir=ROOT));obs=unit/'run/observations.tsv';q,p=norm(obs,tmp/'records.tsv',ref,role);c=s['counts'];assert q.get('rows',0)==c['mates_single_split_model']+c['pair_discordant'] and q.get('base_resolved_rows',0)+q.get('not_base_resolved',0)==c['split_for_review'] and q.get('panel_alternative',0)==c['split_with_ordinary_panel_alternative'] and p.get('review',0)==c['discordant_for_review'] and p.get('ordinary_panel_alternative',0)==c['discordant_with_ordinary_panel_alternative']
    if unit.name=='chunk-00000':assert q==J(st.PUBLIC/'pilot-v1/prefix.json')['base_resolution'][role],'base-resolution drift from accepted prefix'
    put(tmp/'receipt.json',{'scan_receipt_sha256':i,'reduction_config_sha256':bind,'records_sha256':st.sha(tmp/'records.tsv'),'fates':q,'pair_fates':p},0o600);tmp.rename(dest);return dest

def support(rows):
    d={r:{'names':set(),'seqs':set(),'starts':set(),'reps':set(),'classes':set(),'rows':0} for r in 'TN'}
    for row in rows:
        kind,key,r,name,seq,start,rep,cls=row;z=d[r];z['names'].add(name);z['starts'].add(start);z['classes'].add(cls);z['rows']+=1
        if kind=='S':z['seqs'].add(seq);z['reps'].add(int(rep))
    return d

def stat(d):return {r:{**{k:len(z[k]) for k in ('names','seqs','starts')},'rows':z['rows'],'reps':sorted(z['reps']),'classes':sorted(z['classes'])} for r,z in d.items()}
def bucket(n):return '0' if not n else '1' if n==1 else '2' if n==2 else '3-4' if n<5 else '5-9' if n<10 else '10+'

def merge_sorted(f,out,*,known=None):
    """Grouping key includes the inserted bases: don't collapse nearby non-equivalent joins."""
    qc=collections.Counter();surv={};control=[];known=known or {};tally={r:collections.Counter() for r in 'TN'};ids=set()
    with (out/'recurrent-split.jsonl').open('x') as splits,(out/'recurrent-pair-cells.jsonl').open('x') as pairs,(out/'qualified-graph-names.tsv').open('x') as names:
        prev=None
        for (kind,raw),group in itertools.groupby((line.rstrip('\n').split('\t') for line in f),key=lambda x:(x[0],x[1])):
            assert kind in ('P','S') and (prev is None or prev<(kind,raw));prev=kind,raw;k=json.loads(raw);d=support(group);s=stat(d);nt=s['T']['names'];nn=s['N']['names'];cl='both' if nn and nt else 'T_only' if nt else 'N_only';qc[kind+':'+cl]+=1;qc[f'{kind}:templates_T_{bucket(nt)}_N_{bucket(nn)}']+=1
            for r in 'TN':tally[r][kind]+=s[r]['rows']
            pri=all(end[0] in CHROM for end in k[:2]);qc[f'{kind}:primary_{pri}']+=1;rec=nt>=3 and s['T']['starts']>=2 and (kind=='P' or s['T']['seqs']>=2)
            if kind=='S':
                eid=pilot.event_id(k)
                if eid in known:surv[eid]={'id':eid,'prior_pilot_tier':known[eid],'whole_graph':s,'meets_T_recurrence':rec,'primary':pri}
                if pilot.is_control(k):control.append({'id':eid,'whole_graph':s})
            else:eid='B'+hashlib.sha256(raw.encode()).hexdigest()[:22]
            if not rec:continue
            qc[f'{kind}:recurrent_T_{cl}:primary_{pri}']+=1
            if eid in ids:raise ValueError('duplicate result ID');
            ids.add(eid);(splits if kind=='S' else pairs).write(compact({'id':eid,'key':k,'support':s,'primary':pri,'normal_seen':bool(nn)})+'\n')
            # Names only for the later graph-vs-alignment intersection. No patient names in aggregates.
            if kind=='S' and pri and not nn:
                for name in sorted(d['T']['names']):names.write(eid+'\t'+name+'\n')
    return dict(qc),{r:dict(z) for r,z in tally.items()},control,surv

def prefix_controls(dirs,tmp):
    paths=[d/'records.tsv' for d in dirs if d.name.endswith('-chunk-00000')];assert len(paths)==2;data=sorted(x for p in paths for x in p.read_text().splitlines(keepends=True));out=tmp/'prefix-test';out.mkdir();q,_,_,_=merge_sorted(data,out);s=J(st.PUBLIC/'pilot-v1/prefix.json');assert {k:q.get('S:'+k,0) for k in ('both','T_only','N_only')}==s['joint_exact_models'];assert not q.get('S:recurrent_T_T_only:primary_True',0);print('GENOME BOTH PREFIX REFINEMENT AND MERGE GATES PASS',flush=True)

def main():
    os.umask(0o077);assert __debug__ and st.gate() and len(os.sched_getaffinity(0))<=2 and len(sys.argv)==2 and sys.argv[1] in ('collect','finish');finish=sys.argv[1]=='finish';ROOT.mkdir(mode=0o700,exist_ok=True);held=lock(ROOT/'reconcile.lock');pre=J(O/'preflight.json');ck(H/'sources.json',pre['private_source_manifest_sha256']);sd=st.sha(O/'scan-configuration.json');cfg={'code_sha256':st.sha(__file__),'base_refinement_sha256':st.sha(refine.__file__),'model_id_code_sha256':st.sha(pilot.__file__),'scan_config_sha256':sd,'pair_bin_width':BIN,'rule':'whole-role dedup by exact template per canonical model; >=3 tumour names, >=2 starts and (split) >=2 sequences, any normal count retained privately; no chromosome, gene, RNA, rank or pilot-membership filter on reduction'};put(O/'reduction-configuration.json',cfg,0o644);bind=st.sha(O/'reduction-configuration.json');ref=Reference(W/'inputs/paths.fa');dirs=[];paired=None;complete=H/'joint-v1';pf=O/'joint-background.json'
    if finish:
        paired=J(O/'scanned-pair.json');assert paired['configuration_sha256']==sd
        if complete.exists():
            j=J(complete/'receipt.json');assert j['bindings']==[bind,st.sha(O/'scanned-pair.json')] and all(st.sha(complete/k)==v for k,v in j['hashes'].items());put(pf,J(complete/'aggregate.json'),0o644);print('verified completed joint census checkpoint',flush=True);return
    for r in 'TN':
        root=H/f'scan-{r}';units=sorted(x for x in root.glob('chunk-*') if x.is_dir());assert units
        if finish:
            rk=root/'role.json';ck(rk,paired['roles'][r]['private_role_sha256']);role=J(rk);assert role['configuration_sha256']==sd and role['totals']==paired['roles'][r]['counts'] and role['stream']['compressed_md5']==pre['sources'][r]['receipts']['original_fastq_receipt_md5'] and [u.name for u in units]==[s['name'] for s in role['shards']]
        pos=0
        for i,u in enumerate(units):
            s=J(u/'receipt.json');assert u.name==f'chunk-{i:05d}' and s['start_pair0']==pos;pos=s['end_pair0'];
            if finish:ck(u/'receipt.json',role['shards'][i]['receipt_sha256'])
            dirs.append(seal(u,r,ref,bind,sd))
        if finish:assert pos==paired['roles'][r]['stream']['pairs']
    tmp=Path(tempfile.mkdtemp(prefix='joint-stage-',dir=H));prefix_controls(dirs,tmp)
    if not finish:print(f'GENOME REDUCTION CHECKPOINT {len(dirs)} sealed role-shards normalized; no whole-genome calls from partial inputs',flush=True);return
    inputs=tmp/'sort-inputs';inputs.write_bytes(b''.join(os.fsencode(d/'records.tsv')+b'\0' for d in dirs));ordered=tmp/'records.sorted';sp.run(['sort','--parallel=1','-S','1G','-T',str(tmp),'--files0-from='+str(inputs),'-o',ordered],env=dict(os.environ,LC_ALL='C'),check=True);known_src=st.PUBLIC/'pilot-v1/dna_syng_pilot_v1.json';ck(known_src,pre['prior_pilot']);known={x['id']:x['evidence_tier'] for x in J(known_src)['events']}
    with ordered.open() as stream:q,tally,ctrl,overlap=merge_sorted(stream,tmp,known=known)
    roles={r:collections.Counter() for r in 'TN'};alt={r:collections.Counter() for r in 'TN'};manifest={}
    for d in dirs:
        j=J(d/'receipt.json');r=d.name[0];roles[r].update(j['fates']);alt[r].update(j['pair_fates']);manifest[d.name]=st.sha(d/'receipt.json')
    assert all(tally[r].get('S',0)==roles[r]['base_resolved_rows'] and tally[r].get('P',0)==alt[r]['review'] for r in 'TN');cg=any(v['whole_graph']['T']['names']>=2 and v['whole_graph']['T']['seqs']>=2 for v in ctrl) and all(not v['whole_graph']['N']['names'] for v in ctrl);out={'stage':'joint graph nomination, not somatic or clinical calls','bindings':[bind,st.sha(O/'scanned-pair.json')],'fates':roles,'pair_fates':alt,'joint_counts':q,'input_role_pairs':{r:paired['roles'][r]['stream']['pairs'] for r in 'TN'},'positive_control_passed':cg,'positive_control':ctrl,'pilot_recovered_after_unrestricted_nominations':overlap,'pilot_ids_not_recovered_as_exact_model':sorted(set(known)-set(overlap)),'pair_warning':'1-kb cells on both breakends are not nucleotide joins; cells can split one SV or contain several; never add pair-cell totals to split models'};put(tmp/'aggregate.json',out,0o600);put(tmp/'normalized-manifest.json',manifest,0o600);files=['aggregate.json','normalized-manifest.json','recurrent-split.jsonl','recurrent-pair-cells.jsonl','qualified-graph-names.tsv'];put(tmp/'receipt.json',{'bindings':out['bindings'],'hashes':{k:st.sha(tmp/k) for k in files}},0o600);ordered.unlink();inputs.unlink();tmp.rename(complete);put(pf,out,0o644);print('GENOME JOINT MODEL COUNTS SEALED; tumour/control gate '+('passed' if cg else 'HOLD')+'; do not infer somatic calls or proteins',flush=True);held.close()
if __name__=='__main__':main()
