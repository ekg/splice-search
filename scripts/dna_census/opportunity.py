#!/usr/bin/env python3
"""Genome-wide HQ read-depth opportunity, with separate alignment-derived SA and >=50-bp CIGAR leads.
No ordination by genes/controls. Native chromosome only used for the BAM measurement, not raw discovery.
"""
import concurrent.futures as cf, csv, os, shutil, subprocess as sp, tempfile
from pathlib import Path
from preflight import H,J,O,R,put,st
from scan_all import lock
SRC=Path(__file__).with_name('bam_opportunity.cpp');WIDTH=100000;FILES=('bins.tsv','depth20.bed','sa.tsv','gaps.tsv','qc.json')
def records(p):
    with p.open() as f:yield from csv.DictReader(f,delimiter='\t')
def mask(p,L):
    last=-1
    for s in p.read_text().splitlines():
        a,b=map(int,s.split('\t'));assert last<a<b<=L;last=b;yield a,b

def intersection(a,b,L):
    # Exact shared genomic territory; min(count_T,count_N) is not an intersection.
    bins=[0]*((L+WIDTH-1)//WIDTH);u,v=next(a,None),next(b,None)
    while u and v:
        x=max(u[0],v[0]);y=min(u[1],v[1]);
        while x<y:
            i=x//WIDTH;t=min(y,(i+1)*WIDTH);bins[i]+=t-x;x=t
        left,right=u[1],v[1]
        if left<=right:u=next(a,None)
        if right<=left:v=next(b,None)
    return bins

def fixture(bin,d):
    d.mkdir();bam=d/'fixture.bam';sam=d/'fixture.sam';hdr='@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:1\tLN:1000\n@SQ\tSN:2\tLN:1000\n';rs=[]
    def emit(name,flag,pos,cigar,seq,q=None,mq=60,sa=''):
        rs.append('\t'.join(map(str,(name,flag,'1',pos,mq,cigar,'*',0,0,seq,q or 'I'*len(seq))))+sa+'\n')
    for i in range(20):emit(f's{i}',65,101,'60M','A'*60)
    emit('del',65,101,'25M55D25M','A'*50,sa='\tSA:Z:2,41,+,30S20M,55,1;');emit('ins',145,101,'25M50I25M','A'*25+'C'*50+'A'*25);emit('Q19',65,101,'25M55D25M','A'*50,'I'*24+'4'+'I'*25);emit('short',65,101,'10M55D25M','A'*35);emit('refskip',65,101,'25M50N25M','A'*50);emit('flagdup',65|1024,101,'100M','A'*100);emit('lowmap',65,101,'100M','A'*100,mq=19);emit('qualstar',65,101,'10M','A'*10,'*');emit('clips',65,301,'2H5S20=5X3S2H','A'*33);sam.write_text(hdr+''.join(rs));sp.run(['samtools','view','-b','-o',bam,sam],check=True);sp.run(['samtools','index',bam],check=True);sp.run([bin,bam,'1','1000','100',d],check=True);q=J(d/'qc.json');assert q['indexed_records']==29 and q['HQ_primary']==26 and q['missing_seq_or_quality']==1 and q['CIGAR_ID_ge50_seen']==4 and q['CIGAR_ID_ge50_Q20_arms']==2 and q['HQ_primary_with_SA']==1 and q['bases_at_least20']==60 and q['HQ_read_bases']==1200+50+50+49+35+50+25;assert list(mask(d/'depth20.bed',1000))==[(100,160)] and {x['op'] for x in records(d/'gaps.tsv')}=={'I','D'};assert next(x for x in records(d/'gaps.tsv') if x['op']=='I')['insert']=='C'*50;assert list(intersection(iter([(1,3),(6,12)]),iter([(2,7),(8,10)]),1000))==[4];assert sum(int(x['depth_sum']) for x in records(d/'bins.tsv'))==q['HQ_read_bases'];print('BAM OPPORTUNITY AND CIGAR FIXTURES PASS',flush=True)

def main():
    os.umask(0o077);assert __debug__ and st.gate() and len(os.sched_getaffinity(0))<=6 and not os.getenv('IMPG_PANEL_LEGACY_V1_OK');src=J(H/'sources.json');pf=J(O/'preflight.json');assert st.sha(H/'sources.json')==pf['private_source_manifest_sha256'];home=H/'opportunity';pub=O/'opportunity';home.mkdir(mode=0o700,exist_ok=True);pub.mkdir(mode=0o755,exist_ok=True);pub.chmod(0o755);guard=lock(home/'owner.lock');inc=Path.home()/'.local/include';lib=Path.home()/'.local/lib';bs=st.sha(SRC);td=R/'tools/dna-census-v1'/('bam-'+bs[:20]);td.mkdir(parents=True,exist_ok=True);td.chmod(0o755);bin=td/'bam-opportunity';stage=Path(tempfile.mkdtemp(dir=home,prefix='fixture-'));br=td/'build.json'
    if br.exists():assert J(br)['binary']==st.sha(bin) and J(br)['source']==bs
    else:
        tmp=stage/'bin';sp.run(['g++','-std=c++17','-O3','-Wall','-Wextra','-I'+str(inc),str(SRC),'-o',str(tmp),'-L'+str(lib),'-Wl,-rpath,'+str(lib),'-lhts'],check=True);shutil.copy2(tmp,bin);bin.chmod(0o755);put(br,{'binary':st.sha(bin),'source':bs},0o644)
    fixture(bin,stage/'test');native=src['T']['nuclear'];assert set(native)==set(src['N']['nuclear']) and len(native)==24;lengths={c:src['T']['header'][n] for c,n in native.items()};assert all(src['N']['header'][n]==lengths[c] for c,n in src['N']['nuclear'].items());cfg={'preflight_sha256':st.sha(O/'preflight.json'),'source_cpp':bs,'source_python':st.sha(__file__),'binary':st.sha(bin),'htslib_sha256':st.sha(lib/'libhts.so'),'width':WIDTH,'definition':'aligned M/= /X bases of primary nonduplicate QC-pass mapped reads; BQ>=20, 20<=MAPQ<255, no deletion or N depth. Overlapping mates count separately. Not mapping uniqueness, fragment depth or sensitivity. Independent companion only.'};put(pub/'configuration.json',cfg,0o644);bind=st.sha(pub/'configuration.json');print('BAM OPPORTUNITY DISPATCH: both libraries; all 24 nuclear chromosomes independently of raw graph scan',flush=True)
    for r in 'TN':
        bam=Path(src[r]['bam']);assert [bam.stat().st_size,bam.stat().st_mtime_ns]==src[r]['bam_stat'] and st.sources(r)[2]==src[r]['receipts']
    def sample(c,r):
        unit=home/f'{c}-{r}';bound={'bind':bind,'chr':c,'L':lengths[c],'role':r}
        if unit.exists():
            j=J(unit/'receipt.json');assert j['bound']==bound and all(st.sha(unit/k)==v for k,v in j['hashes'].items());return unit
        if shutil.disk_usage(home).free<100*(1<<30):raise RuntimeError('shared space low; retain prior seals');
        d=Path(tempfile.mkdtemp(prefix=f'part-{c}-{r}-',dir=home));sp.run([bin,src[r]['bam'],src[r]['nuclear'][c],str(lengths[c]),str(WIDTH),d],check=True);qc=J(d/'qc.json');assert 0<=qc['BAI_mapped_verified']<=qc['indexed_records'] and (qc['BAI_mapped_verified']>0 or qc['HQ_read_bases']==0);put(d/'receipt.json',{'bound':bound,'hashes':{p:st.sha(d/p) for p in FILES}},0o600);d.rename(unit);return unit
    allrows={}
    with cf.ThreadPoolExecutor(max_workers=2) as pool:
        for c in sorted(native,key=lengths.get):
            L=lengths[c];jobs={r:pool.submit(sample,c,r) for r in 'TN'};units={r:j.result() for r,j in jobs.items()};both=intersection(*(mask(units[r]/'depth20.bed',L) for r in 'TN'),L);tables={r:list(records(u/'bins.tsv')) for r,u in units.items()};qc={r:J(u/'qc.json') for r,u in units.items()};assert len(both)==len(tables['T'])==len(tables['N']);summ={}
            for r in 'TN':
                assert all((int(row['start0']),int(row['end0']))==(i*WIDTH,min((i+1)*WIDTH,L)) and 0<=both[i]<=int(row['bases_ge20'])<=int(row['bases_ge8'])<=int(row['bases_ge1'])<=min(WIDTH,L-i*WIDTH) for i,row in enumerate(tables[r]));summ[r]={k:sum(int(x[k]) for x in tables[r]) for k in ['bases_ge1','bases_ge8','bases_ge20','depth_sum']};assert summ[r]['bases_ge20']==qc[r]['bases_at_least20'] and summ[r]['depth_sum']==qc[r]['HQ_read_bases']
            rec={'chr':c,'length':L,'both_at_least20_same_reference_bases':sum(both),'bins_shared_ge20':both,'role_totals':summ,'role_qc':qc,'private_receipt_sha256':{r:st.sha(d/'receipt.json') for r,d in units.items()},'config_sha256':bind};put(pub/f'{c}.json',rec,0o644);allrows[c]=st.sha(pub/f'{c}.json');print(f'BAM PAIRED CHROMOSOME SEALED {c}: {sum(both):,}/{L:,} bases with >=20 HQ read bases in both',flush=True)
    put(pub/'complete.json',{'chromosomes':allrows,'config_sha256':bind},0o644);print('GENOME BAM OPPORTUNITY COMPLETE (not an SV callset)',flush=True);guard.close()
if __name__=='__main__':main()
