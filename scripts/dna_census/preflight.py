#!/usr/bin/env python3
"""One-time provenance gate for the genome-wide T/N DNA census. Never exports FASTQ names or marker evidence."""
import concurrent.futures, hashlib, json, os, subprocess as sp, sys, tempfile
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'dna_syng'))
import streams as st, pilot
R=st.R; W=pilot.W; H=st.PRIVATE/'whole-genome-v1'; O=R/'results/dna-syng-genome-v1'
PINS={'graph':'de926a72546fe5f227162802beaf3744d4ace916b7edb72f8c3e99478acb60c7','atlas':'33ad0a978dabea0e10bcacfdcb7ae11117fb97f9a8ef45b6f154ed794b823ab8'}
CTRL='baf4098933ba2e5092a22a00725d16842321e0c3a07f9c80c5bf06946e1da23f';PILOT='40234986fb1718ba06ca598a05efa54a1650a56a0215f7fedac66abee5eb652b'
def J(p):return json.loads(Path(p).read_bytes())
def put(path,v,mode):
    b=(json.dumps(v,indent=2,sort_keys=True)+'\n').encode()
    if path.exists():
        if path.read_bytes()!=b:raise RuntimeError('receipt conflict: '+path.name)
        return
    fd,tmp=tempfile.mkstemp(dir=path.parent,prefix='.'+path.name+'-');
    with os.fdopen(fd,'wb') as f:f.write(b);f.flush();os.fsync(f.fileno())
    os.chmod(tmp,mode);os.rename(tmp,path)
def check():
    assert st.gate() and not os.getenv('IMPG_PANEL_LEGACY_V1_OK');s=st.PUBLIC/'pilot-v1';assert st.sha(s/'control4.json')==CTRL and J(s/'control4.json')['gate_passed'] and st.sha(s/'dna_syng_pilot_v1.json')==PILOT
    for d,h in PINS.items():assert st.sha(W/d/'files.sha256')==h
    for d in ('inputs','graph','atlas'):sp.run(['sha256sum','--quiet','-c','files.sha256'],cwd=W/d,check=True)
    sp.run(['sha256sum','--quiet','-c','atlas/binding.sha256'],cwd=W,check=True)
    meta=J(W/'graph/validation.json');assert meta['metadata']['version']=='2' and meta['public_paths_in_input_order']==357 and not meta['contains_patient_reads'];rows=[r.split('\t') for r in (W/'inputs/paths.fa.fai').read_text().splitlines()];lens={r[0].split('#',2)[2]:int(r[1]) for r in rows if r[0].startswith('GRCh38#0#')}; src={};public={};heads=[]
    for role in 'TN':
        bam,fastqs,receipts=st.sources(role);header=st.bam_lengths(bam); heads.append(header);nuclear={'chr'+k:st.native_contig('chr'+k,lens['chr'+k],header) for k in [*map(str,range(1,23)),'X','Y']}
        prefix=st.PRIVATE/f'prefix-{role}';pp=J(prefix/'receipt.json');assert pp['role']==role and pp['pairs']==250000 and st.sha(prefix/'pairs.tsv.gz')==pp['private_stream_sha256'];scan=st.PRIVATE/f'scan-prefix-{role}';sr=J(scan/'receipt.json');assert st.sha(scan/'receipt.json')==J(s/'prefix.json')['sample_checkpoint_sha256'][role] and all(st.sha(scan/k)==v for k,v in sr['sha256'].items())
        import gzip
        h=hashlib.sha256();n=0
        with gzip.open(prefix/'pairs.tsv.gz','rb') as f:
            for block in iter(lambda:f.read(1<<20),b''):h.update(block);n+=block.count(b'\n')
        assert n==250000;source={'receipts':receipts,'fastq_bytes':[q.stat().st_size for q in fastqs],'prefix_P_sha256':h.hexdigest(),'prefix_checkpoint_sha256':st.sha(scan/'receipt.json'),'prefix_outputs':sr['sha256']};public[role]=source;src[role]={'bam':str(bam),'fastqs':list(map(str,fastqs)),'file_stats':[[q.stat().st_size,q.stat().st_mtime_ns] for q in fastqs],'bam_stat':[bam.stat().st_size,bam.stat().st_mtime_ns],'nuclear':nuclear,'header':header,**source}
    assert heads[0]==heads[1] and len({p for s in src.values() for p in s['fastqs']})==4;H.mkdir(mode=0o700,exist_ok=True);assert H.stat().st_mode&0o077==0;O.mkdir(mode=0o755,exist_ok=True);O.chmod(0o755)
    put(H/'sources.json',src,0o600);out={'type':'genome-wide original paired DNA census; no chr/gene/SA filter on raw stream','graph_pins':PINS,'positive_control':CTRL,'prior_pilot':PILOT,'sources':public,'nuclear_coordinate_bindings':24,'BAM_contigs_each':len(heads[0]),'private_source_manifest_sha256':st.sha(H/'sources.json'),'code_sha256':st.sha(__file__)};put(O/'preflight.json',out,0o644);print('WHOLE GENOME INPUT AND GRAPH GATE PASSED',flush=True)
if __name__=='__main__':
    os.umask(0o077);check()
