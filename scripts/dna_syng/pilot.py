#!/usr/bin/env python3
"""Bounded graph-DNA pilot, frozen scanner. No wider read sweep is launched by this runner."""
import collections,csv,fcntl,gzip,hashlib,json,os,shutil,subprocess as sp,sys,tempfile
from pathlib import Path
import streams as st, refine
W=st.R/'indexes/syng/hprc-r2-four-k31-v1';M=st.PUBLIC/'methods';H=st.PRIVATE;P=Path(__file__).resolve()
GPIN='6a7a877bff54efbdcb33fe0f36672f68805de64e9fb1aca656768adeef761506'
def load(p):return json.loads(Path(p).read_text())
def counts(p):return {k:int(v) for k,v in (s.split('\t') for s in p.read_text().splitlines())}
def write_json(p,d):p.write_text(json.dumps(d,indent=2,sort_keys=True)+'\n')
def check_sources():
    assert st.gate() and not os.getenv('IMPG_PANEL_LEGACY_V1_OK'); fx=load(M/'fixture.json');binary=Path((M/'scan-path.txt').read_text().strip());assert fx['scan_binary_sha256']==st.sha(binary)
    # Re-verify the large public artifacts once for this run, not for every sample/region.
    for d in ('graph','inputs','atlas'):sp.run(['sha256sum','--quiet','-c','files.sha256'],check=True,cwd=W/d)
    sp.run(['sha256sum','--quiet','-c',str(W/'atlas/binding.sha256')],check=True,cwd=W)
    p=st.PUBLIC/'public-gencode37/genes.tsv';assert st.sha(p)==GPIN
    cfg={'input_graph_manifest':st.sha(W/'graph/files.sha256'),'atlas_manifest':st.sha(W/'atlas/files.sha256'),'scanner':st.sha(binary),'fixture':st.sha(M/'fixture.json'),'stream_code':st.sha(st.__file__),'control_gate':'two T base-resolved templates, two different mate sequences, no matched N at known coupled DNA cuts','prefix_pairs':st.N_PAIRS,'regions_GRCh38':st.REGIONS}
    cfg['mapped_native_regions_per_BAM']={role:st.regional_bindings(st.sources(role)[0]) for role in ('T','N')}
    return binary,cfg

def scan_sample(binary,cfg,role,unit):
    bam,fs,receipt=st.sources(role); assert role in ('T','N') and unit in ('prefix',*st.REGIONS)
    extra={};
    if unit=='prefix':
        source=H/f'prefix-{role}';info=load(source/'receipt.json');assert info['role']==role and info['original_fastq_receipt_md5']==receipt['original_fastq_receipt_md5'] and info['pairs']==st.N_PAIRS and st.sha(source/'pairs.tsv.gz')==info['private_stream_sha256'];extra={'paired_prefix_checkpoint_sha256':st.sha(source/'receipt.json')}
    bound=dict(role=role,unit=unit,config=cfg,sources=receipt,**extra);done=H/f'scan-{unit}-{role}'
    if done.exists():
        a=load(done/'receipt.json');assert a['bound']==bound and all(st.sha(done/k)==v for k,v in a['sha256'].items());return done
    stage=Path(tempfile.mkdtemp(dir=H,prefix=f'scan-{unit}-{role}-part-'));dest=stage/'run'; proc=sp.Popen([binary,W/'atlas',dest],stdin=sp.PIPE)
    try:
        if unit=='prefix':
            with gzip.open(source/'pairs.tsv.gz','rb') as f:shutil.copyfileobj(f,proc.stdin,length=1<<20)
            n=st.N_PAIRS
        else:n,_=st.run_region(role,unit,proc.stdin)
    finally:
        try:proc.stdin.close()
        finally:status=proc.wait()
    if status:raise RuntimeError(f'graph scanner failed: {status}')
    qc=counts(dest/'counts.tsv');assert qc['fragments_or_single_records']==n and qc['mates']==n*(2 if unit=='prefix' else 1) and (qc['complete_pairs']==(n if unit=='prefix' else 0));digests={f'run/{k}':st.sha(dest/k) for k in ('counts.tsv','observations.tsv')};write_json(stage/'receipt.json',{'bound':bound,'sha256':digests});stage.rename(done);print(f'DNA GRAPH SCANNED {unit} {role}: {n} '+('pairs' if unit=='prefix' else 'single records'),flush=True);return done

def genes_source():
    g=collections.defaultdict(list)
    for x in st.tables(st.PUBLIC/'public-gencode37/genes.tsv'):g[x['chr']].append((int(x['start0']),int(x['end0']),x['gene']))
    def annotate(e):
        n,p,s=e;pos=p-1 if s=='L' else p;return sorted({name for a,b,name in g[n.split('#')[-1]] if a<=pos<b})
    return annotate

def event_id(k):return 'D'+hashlib.sha256(json.dumps(k,separators=(',',':')).encode()).hexdigest()[:22]
def is_control(k):
    a,b,ins=k;return a[0]==b[0]=='GRCh38#0#chr4' and (a[2],b[2],ins)==('R','L','') and a[1]-1737029==b[1]-1807232 and 0<=a[1]-1737029<=4

def summarize(unit,paths,cfg,f,annotate):
    sv={};qc={};gates={};qcs={}
    for role in ('T','N'):
        d=paths[role]/'run';sv[role],qc[role]=refine.observe(d,f);qcs[role]=counts(d/'counts.tsv');gates[role]=[v for k,v in sv[role].items() if is_control(k)];assert sum([qc[role].get(x,0) for x in ['panel_alternative','base_resolved_rows','not_base_resolved','pair_rows']])==qc[role].get('rows',0)
    allkeys=sv['T'].keys()|sv['N'].keys();cl=collections.Counter();private=[];viz=[]
    for k in allkeys:
        v=sv['T'].get(k,{});z=sv['N'].get(k,{});nn=lambda r,kind:len(r.get(kind,()));nt=nn(v,'names');no=nn(z,'names');cl['T_only' if no==0 else 'N_only' if nt==0 else 'both']+=1
        if nt<2:continue
        row={'id':event_id(k),'T_distinct_templates':nt,'N_distinct_templates_discovery_stream':no,'T_distinct_mate_sequences':nn(v,'seqs'),'T_distinct_alignment_start_proxies':nn(v,'starts'),'class':sorted(v['classes']),'equivalent_cut_counts':sorted(v['micro_reps']),'insert_nt':len(k[2]),'genes1':annotate(k[0]),'genes2':annotate(k[1]),'end1':k[0],'end2':k[1]};private.append({'key':k,'row':row})
        if nt>=3 and no==0 and nn(v,'seqs')>=2 and nn(v,'starts')>=2 and 'unplaced_or_other_path' not in row['class']:viz.append(row)
    order=lambda x:(-x['T_distinct_templates'],-x['T_distinct_mate_sequences'],x['id']);viz.sort(key=order)
    # Keep normal-only events and all private per-template evidence off the public result and out of model prompts. No release as a somatic call.
    write_json(H/f'candidates-{unit}.json',sorted(private,key=lambda v:order(v['row'])));control={t:{m:len(set().union(*(v[m] for v in gates[t]))) for m in ('names','seqs','starts')} for t in gates}
    s={'unit':unit,'recruitment':st.REGIONS.get(unit,'first unaligned original FASTQ prefix per role, not random or deep'),'graph':cfg['input_graph_manifest'],'atlas':cfg['atlas_manifest'],'stream_counts':qcs,'base_resolution':qc,'joint_exact_models':dict(cl),'control_TN_template_counts':{k:v['names'] for k,v in control.items()},'T_enriched_models_requiring_review':len(viz),'distinct_gene_envelopes_on_both_ends_candidates':sum(bool(set(v['genes1'])-set(v['genes2'])) and bool(set(v['genes2'])-set(v['genes1'])) for v in viz),'clinical_interpretation':'not established; this is a bounded screen'}
    if unit=='control4':s['gate_passed']=control['T']['names']>=2 and control['T']['seqs']>=2 and control['N']['names']==0
    return s

def main():
    os.umask(0o077);assert H.stat().st_mode&0o077==0;lock=(H/'pilot.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB);binary,cfg=check_sources();fa=refine.Fasta(W/'inputs/paths.fa');annotate=genes_source();out=st.PUBLIC/'pilot-v1';out.mkdir(exist_ok=True,mode=0o755);out.chmod(0o755)
    for unit in ('control4','prefix','survey19','survey12'):
        p={r:scan_sample(binary,cfg,r,unit) for r in ('T','N')}
        s=summarize(unit,p,cfg,fa,annotate);s['source_hashes']={k:st.sha(v) for k,v in {'pilot.py':P,'refine.py':Path(refine.__file__)}.items()};s['sample_checkpoint_sha256']={r:st.sha(d/'receipt.json') for r,d in p.items()}
        done=out/f'{unit}.json';tmp=out/f'{unit}.json.part';write_json(tmp,s);tmp.chmod(0o644)
        if done.exists():assert st.sha(tmp)==st.sha(done);tmp.unlink()
        else:tmp.rename(done)
        print('DNA GRAPH PAIRED CHECKPOINT',unit,flush=True)
        if unit=='control4' and not s['gate_passed']:raise SystemExit('HOLD: known DNA break did not pass frozen graph gate; no wider patient survey released')
if __name__=='__main__':main()
