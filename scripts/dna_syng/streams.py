#!/usr/bin/env python3
"""Host-private sources. FASTQ prefix = engineering sample, not random coverage or a negative test.
Regional sources recruit by BAM interval only, retain original mate bases; do not pass CIGAR, SA, mate position or MAPQ to the nominator.
"""
import csv, gzip, hashlib, io, json, os, re, subprocess as sp, sys, tempfile
from pathlib import Path
from contextlib import ExitStack
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'longitudinal'))
from prepare_cd import prepare
R=Path('/moosefs/erikg/fgfr3-tacc3'); H=R/'scratch/longitudinal-v1/host-private'; PRIVATE=H/'dna-syng-v1'; PUBLIC=R/'results/dna-syng-v1'
INVENTORY='77369873be49df586289e249393ae9878a58a947825baba2ec9b5b4357b734bd'
REGIONS={'control4':'chr4:1700001-1830000','survey19':'chr19:32000001-42000000','survey12':'chr12:104000001-106000000'}
N_PAIRS=250_000
RC=bytes.maketrans(b'ACGTNacgtn',b'TGCANtgcan')
def sha(p):
    d=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(1<<20),b''): d.update(b)
    return d.hexdigest()
def tables(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter='\t'))
def gate():
    assert os.environ.get('TMPDIR')==str(PRIVATE) and PRIVATE.resolve().is_relative_to(H) and H.stat().st_mode&0o077==0
    assert prepare()['dna']=='run' and sha(R/'manifests/files.tsv')==INVENTORY
    return json.loads((H/'inputs.json').read_bytes())['wgs']
class ContigBindingError(ValueError):
    pass

def bam_lengths(bam):
    # Never pass the whole sample header or read groups to a reviewer/log.
    hdr=sp.check_output(['samtools','view','-H',str(bam)],text=True);lengths={}
    for row in hdr.splitlines():
        if not row.startswith('@SQ\t'):continue
        tags=dict(x.split(':',1) for x in row.split('\t')[1:]);n=tags['SN'];v=int(tags['LN'])
        if n in lengths or v<1:raise ContigBindingError('invalid BAM sequence dictionary')
        lengths[n]=v
    if not lengths:raise ContigBindingError('empty BAM sequence dictionary')
    return lengths

def native_contig(chrom,length,header):
    # Only the ordinary nuclear chromosomes have an allowed bare-name alias.
    # Do not pick the first of two matches or guess by length alone (e.g. MT/PAR/decoys).
    names=[chrom]
    if re.fullmatch(r'chr(?:[1-9]|1[0-9]|2[0-2]|X|Y)',chrom):names.append(chrom[3:])
    hits=[n for n in names if n in header]
    if len(hits)!=1 or header[hits[0]]!=length:
        raise ContigBindingError(f'absent, ambiguous, or length-mismatched BAM path for {chrom}')
    return hits[0]

def regional_bindings(bam):
    header=bam_lengths(bam);table=R/'indexes/syng/hprc-r2-four-k31-v1/inputs/paths.fa.fai'
    lengths={v[0].split('#',2)[2]:int(v[1]) for s in table.read_text().splitlines() if (v:=s.split('\t'))[0].startswith('GRCh38#0#')}
    bound={}
    for label,region in REGIONS.items():
        c,span=region.split(':');a,b=map(int,span.split('-'));assert 1<=a<=b<=lengths[c]
        bound[label]=f'{native_contig(c,lengths[c],header)}:{a}-{b}'
    return bound

def sources(role):
    assert role in ('T','N');w=gate()[role];manifest=tables(R/'manifests/files.tsv');receipts=tables(R/'manifests/mirror-receipts.tsv')
    def accepted(path):
        rel=str(path.relative_to(R/'raw')); (row,)=[x for x in manifest if x['path']==rel];size=int(row['bytes']); assert path.stat().st_size==size
        md={x['md5'] for x in receipts if x['path']==rel and x['check']=='source-md5' and int(x['bytes'])==size and re.fullmatch('[0-9a-f]{32}',x['md5'])};(digest,)=md;return digest
    bam=Path(w['bam']); assert accepted(bam)==w['receipt'];bai=Path(str(bam)+'.bai');index_md5=accepted(bai)
    if hashlib.md5(bai.read_bytes()).hexdigest()!=index_md5:raise ValueError('BAI no longer matches publisher receipt')
    paths=[];md5=[]
    for i in (1,2):
        lab='_Flash_Frozen_Tissue' if role=='T' else '-Blood'; (r,)= [x for x in manifest if x['path'].startswith('Signios ') and '/FASTQ/' in x['path'] and x['path'].endswith(lab+f'_R{i}.fastq.gz')];p=R/'raw'/r['path'];paths.append(p);md5.append(accepted(p))
    return bam,paths,{'bam_receipt_md5':w['receipt'],'bai_verified_md5':index_md5,'original_fastq_receipt_md5':md5,'inventory_sha256':INVENTORY}
def fastq_record(f,side):
    name=f.readline().rstrip(b'\r\n');seq=f.readline().rstrip(b'\r\n');plus=f.readline().rstrip(b'\r\n');qual=f.readline().rstrip(b'\r\n')
    assert name.startswith(b'@') and plus.startswith(b'+') and len(seq)==len(qual)>0 and min(qual)>=33 and max(qual)<=126
    fields=name[1:].split();key=fields[0]; match=re.search(b'/([12])$',key)
    if match:assert int(match.group(1))==side;key=key[:-2]
    if len(fields)>1 and fields[1][:2] in (b'1:',b'2:'):assert fields[1][:2]==str(side).encode()+b':'
    assert key and b'\t' not in key and b'\t' not in seq; return key,seq,qual
def prefix(role):
    os.umask(0o077);_,fs,d=sources(role);root=PRIVATE/f'prefix-{role}';assert not root.exists(),'already checkpointed';stage=Path(tempfile.mkdtemp(dir=PRIVATE,prefix=f'prefix-{role}-part-'));out=stage/'pairs.tsv.gz'; lengths={};
    with ExitStack() as ctx:
        a,b=(ctx.enter_context(gzip.open(p,'rb')) for p in fs);w=ctx.enter_context(gzip.open(out,'wb',compresslevel=1))
        for _ in range(N_PAIRS):
            k,s,q=fastq_record(a,1);l,t,u=fastq_record(b,2);assert k==l;w.write(b'\t'.join((b'P',k,s,q,t,u))+b'\n');key=f'{len(s)}/{len(t)}';lengths[key]=lengths.get(key,0)+1
    d.update(role=role,producer_sha256=sha(__file__),pairs=N_PAIRS,selection='first complete original paired fragments, before alignment; not a random sample',mate_lengths=lengths,private_stream_sha256=sha(out));(stage/'receipt.json').write_text(json.dumps(d,indent=2)+'\n');stage.rename(root);print(f'Private {role} FASTQ prefix checkpoint: {N_PAIRS} whole pairs',flush=True)
def run_region(role,label,out):
    bam,_,src=sources(role);region=regional_bindings(bam)[label];native=region.split(':')[0].encode();n=0
    # Exclude supplementary/secondary, marked duplicate and QC-fail; no MAPQ or SA criterion. Do not fetch disjoint mate bases as if sequenced across a split.
    p=sp.Popen(['samtools','view','-@','2','-F','3840',str(bam),region],stdout=sp.PIPE,stderr=None)
    try:
        for row in p.stdout:
            a=row.rstrip(b'\r\n').split(b'\t',11);assert len(a)>=11 and a[2]==native;flag=int(a[1]);s,q=a[9],a[10];assert s!=b'*' and q!=b'*' and len(s)==len(q) and flag&0x1 and bool(flag&0x40)!=bool(flag&0x80)
            if flag&0x10:s=s.translate(RC)[::-1];q=q[::-1]
            out.write(b'\t'.join((b'S',a[0],b'1' if flag&64 else b'2',s,q))+b'\n');n+=1
    finally:p.stdout.close();status=p.wait()
    if status:raise RuntimeError(f'samtools stream failure (status {status})')
    if not n:raise ValueError(f'empty eligible BAM interval {region}; not a biological negative')
    return n,src
if __name__=='__main__':
    assert len(sys.argv)==3 and sys.argv[1]=='prefix';prefix(sys.argv[2])
