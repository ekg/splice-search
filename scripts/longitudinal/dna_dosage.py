#!/usr/bin/env python3
"""Sparse paired-WGS dosage/context, not an absolute CN, purity/ploidy, phase or WGD call."""
import concurrent.futures as cf,csv,json,os,statistics,subprocess as sp,sys,tempfile,hashlib
from pathlib import Path
import markers
from prepare_cd import prepare

R=Path('/moosefs/erikg/fgfr3-tacc3');H=R/'scratch/longitudinal-v1/host-private';O=R/'results/longitudinal-v1';S=H/'dna-v1';J=lambda p:json.loads(p.read_bytes());sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();mid=statistics.median

def spread(values):
    x=sorted(values);return {'n':len(x),'p10':x[(len(x)-1)//10] if x else None,'median':mid(x) if x else None,'p90':x[9*(len(x)-1)//10] if x else None}

def depth(bam,chrom,lo,hi):
    cmd=['samtools','depth','-aa','-s','-G','0x800','-Q','20','-q','20','-r',f'{chrom}:{lo+1}-{hi}',bam];out=sp.check_output(cmd);result=[]
    for i,line in enumerate(out.splitlines(),lo+1):
        c,p,x=line.split(b'\t');assert c.decode()==chrom and int(p)==i;result.append(int(x))
    if len(result)!=hi-lo:raise ValueError('incomplete depth interval')
    return result

def normal_loci(chrom,a,b):
    xs=list(csv.DictReader((R/'manifests/files.tsv').open(),delimiter='\t'));p,=[R/'raw'/x['path'] for x in xs if x['path'].startswith('Signios') and 'blood' in x['path'].lower() and x['path'].lower().endswith('.hc.passed.vcf')];out={};started=False
    with p.open('rb') as f:
        for line in f:
            if line.startswith(b'#'):continue
            c,pos,_,ref,alt,qual,filt,info,keys,val=line.rstrip(b'\r\n').split(b'\t');
            if c!=chrom.encode():
                if started:break
                continue
            started=True;pos=int(pos)
            if pos>b:break
            if pos<=a or filt!=b'PASS' or len(ref)!=1 or len(alt)!=1 or ref not in b'ACGT' or alt not in b'ACGT':continue
            d=dict(zip(keys.split(b':'),val.split(b':')));gt=d.get(b'GT',b'.').replace(b'|',b'/');
            if gt not in (b'0/1',b'1/0') or int(d.get(b'GQ',b'0'))<30:continue
            out[(chrom,pos)]={'ref':ref.decode(),'alt':alt.decode()}
    return out

def main():
    os.umask(0o077);assert prepare()['dna']=='run' and Path(os.environ['TMPDIR'])==H;region=J(O/'controls-v1/regions.json');bams={t:v['bam'] for t,v in J(H/'inputs.json')['wgs'].items()};stage=Path(tempfile.mkdtemp(dir=S,prefix='dosage-'));fa=markers.read_fai(H/'reference-only.fai');ref=R/'indexes/syng/chm13-grch38-flnc-v1/inputs/references.fa';ws=[]
    # Four predeclared non-telomeric positions on each autosome. Technical scaling only.
    for i in range(1,23):
        c=str(i);ln=fa['GRCh38#0#chr'+c].length
        for h in (13,31,68,87):a=(ln*h//100//2000)*2000;ws.append((c,a,a+2000))
    x0,x1=region['start0'],region['end0'];ws.append(('4',x0,x1))
    def measure(v):
        c,a,b=v;vals={t:depth(bam,c,a,b) for t,bam in bams.items()};rows=[]
        with ref.open('rb') as f:
            # Read the contiguous region once, not a patient sequence.
            seq=markers.fetch_interval(f,fa['GRCh38#0#chr'+c],a+1,b)
        for x in range(0,b-a,2000):
            q=seq[x:x+2000];n=len(q);g=(q.count('G')+q.count('C'))/n;md={t:sum(z[x:x+n])/n for t,z in vals.items()};rows.append((c,a+x,a+x+n,g,q.count('N')/n,md['T'],md['N']))
        return rows
    with cf.ThreadPoolExecutor(4) as ex:measures=list(ex.map(measure,ws))
    controls=[x[0] for x in measures[:-1]];bins=measures[-1];good=[x for x in controls if x[4]==0 and 25<=x[6]<=200 and .25<=x[3]<=.75];assert len(good)>=40;baseline=mid(x[5]/x[6] for x in good);assert baseline>0
    def group(p):
        for key,g in [('arm1','FGFR3'),('arm2','TACC3')]:
            if region[key][0]<=p<region[key][1]:return g
        if region['arm2'][1]<=p<region['arm1'][0]:return 'between_genes'
        return 'outer_interval'
    groups={g:[] for g in ('FGFR3','TACC3','between_genes','outer_interval')};for_table=[]
    for c,a,b,gc,n,t,norm in bins:
        matched=[x[5]/x[6] for x in good if abs(x[3]-gc)<=.06];ok=n==0 and 25<=norm<=200;g=group((a+b)//2);rel=t/norm/baseline if ok else None;gr=t/norm/mid(matched) if ok and len(matched)>=5 else None
        if ok:groups[g].append((rel,gr,t,norm))
        for_table.append([a,b,g,round(gc,4),round(t,3),round(norm,3),round(rel,4) if rel!=None else 'NA',round(gr,4) if gr!=None else 'NA'])
    loci=normal_loci('4',x0,x1);assert loci;bed=stage/'sites.bed';bed.write_text(''.join(f'{c}\t{p-1}\t{p}\n' for c,p in sorted(loci)));counts={}
    for tag,bam in bams.items():
        txt=markers.run_samtools_pipeline(bam,str(bed));counts[tag],bad=markers.parse_pileup_output(txt,loci);assert not bad
    baf={g:[] for g in groups};
    for key in loci:
        vals=[]
        for t in ('N','T'):
            d=counts[t].get(key,{});a=d.get('alt',0);r=d.get('ref',0);dp=r+a
            if dp<20 or d.get('other',0)>.05*dp:break
            vals.append(a/dp)
        if len(vals)==2 and .30<=vals[0]<=.70:baf[group(key[1]-1)].append([min(f,1-f) for f in vals])
    payload=dict(reference='GRCh38',method='2 kb overlapping-mate-suppressed MQ20/BQ20 depth bins; compare T/N ratios relative to median of usable sparse autosomal controls. Not absolute copy number.',controls_considered=len(controls),usable_controls=len(good),control_T_over_N=spread([x[5]/x[6] for x in good]),chr4_total_bins=len(bins),callable_bins=sum(map(len,groups.values())),chr4_groups={g:dict(relative_dosage=spread([x[0] for x in gr]),GC_matched_dosage=spread([x[1] for x in gr if x[1]!=None]),T_depth_median=mid(x[2] for x in gr) if gr else None,N_depth_median=mid(x[3] for x in gr) if gr else None,mirrored_allele_fractions={t:spread([x[i] for x in baf[g]]) for i,t in enumerate(('normal','tumour'))}) for g,gr in groups.items()},baf_filter='Variant-only normal PASS HC biallelic autosomal SNPs GQ>=30; both BAMs >=20 MQ/BQ20 informative bases, normal balance .30-.70, other <=5% of informative. Mirrored fraction min(f,1-f), unphased; no hereditary interpretation.',limitations='Sparse controls may also be altered; family-free cross-specimen ratio only. Poorly mappable or extreme-depth bins excluded. Normalized depth and mirrored BAF cannot uniquely identify allelic CN/LOH, tumour purity, ploidy/WGD, junction multiplicity or cancer cell fraction. No absolute CN or WGD fit.',script_sha256=sha(Path(__file__)))
    dest=O/'D-dosage-v1';assert not dest.exists();st=O/('.dosage-'+stage.name);st.mkdir(mode=0o700);(st/'context.json').write_text(json.dumps(payload,indent=2)+'\n');
    with (st/'chr4-bins.tsv').open('w') as f:
        wr=csv.writer(f,delimiter='\t',lineterminator='\n');wr.writerow('start0 end0 group gc_fraction tumour_mean normal_mean relative_ratio GC_matched_relative_ratio'.split());wr.writerows(for_table)
    for p in st.iterdir():p.chmod(0o644)
    st.chmod(0o755);st.rename(dest);print('LOCAL DOSAGE CONTEXT',len(good),'usable background windows;',sum(map(len,baf.values())),'normal-het evaluable sites in chr4 interval')
if __name__=='__main__':main()
