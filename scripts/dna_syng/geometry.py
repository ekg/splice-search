#!/usr/bin/env python3
"""Follow up the same frozen SYNG DNA nominations with existing WGS alignments, without equating this to independent material."""
import collections,gzip,json,os,subprocess as sp,sys
from pathlib import Path
import check_candidates as ck, pilot,refine,streams as st
# streams adds the project's longitudinal methods directory.
import paired_sv as sv

def actual_pair(ends,insert,mates):
    if set(mates)!={1,2} or any(len(v)!=1 for v in mates.values()):return False
    first,second=mates[1][0],mates[2][0]
    if any(a[4]!=b[0] or a[5]!=b[1] or a[6]!=b[3] for a,b in ((first,second),(second,first))):return False
    if ends[0][0]==ends[1][0] and abs(ends[0][1]-ends[1][1])<2000:return False
    for order in ((first,second),(second,first)):
        dist=[]
        for (c,p,side),a in zip(ends,order):
            if a[0]!=c or a[3]!=(side=='R'):break
            # 5' aligned coordinate of each actual primary mate; expected inward-facing on derivative, not in the reference genome.
            d=a[2]-p if a[3] else p-a[1]
            if not 0<=d<=1000:break
            dist.append(d)
        if len(dist)==2 and 80<=sum(dist)+insert<=1000:return True
    return False

def check_bam(bam,k,graph_names,f):
    h=st.bam_lengths(bam);ends=[];reg=[]
    for n,p,side in k[:2]:
        L=f.d[n][0];c=st.native_contig(n.split('#',2)[2],L,h);ends.append((c,p,side));reg.append(f'{c}:{max(1,p-1100+1)}-{min(p+1100,L)}')
    sa=sv.SampleRun('audit',str(bam),sv.Params(),{},{});reads=collections.defaultdict(lambda:collections.defaultdict(list));word=refine.junction_word(f,k,22);revs={word,refine.rc(word)};exact=set();sa_ids=set();sa_start=set();pair_ids=set()
    proc=sp.Popen(['samtools','view','-@','2','-M','-F','3844','-q','20',str(bam),*reg],text=True,stdout=sp.PIPE)
    try:
        for line in proc.stdout:
            sa.consume_line(line);x=line.rstrip('\n').split('\t');name=x[0];flag=int(x[1]);c=x[2];pos=int(x[3])-1
            try:cm=sv.cigar_metrics(x[5]);ref_end=pos+cm.ref_span
            except sv.CigarError:continue
            if flag&1 and not flag&8 and bool(flag&64)!=bool(flag&128) and cm.arm_bp>=30:
                reads[name][1 if flag&64 else 2].append((c,pos,ref_end,bool(flag&16),c if x[6]=='=' else x[6],int(x[7])-1,bool(flag&32)))
            for w in revs:
                j=x[9].find(w)
                while j>=0:
                    if len(x[10])==len(x[9]) and min(x[10][j:j+len(w)])>='5':exact.add(name);break
                    j=x[9].find(w,j+1)
    finally:proc.stdout.close();status=proc.wait()
    if status or sa.truncated:raise RuntimeError('incomplete local geometry stream')
    for j in sa.junctions:
        obs=[(c,p,'L' if s=='lower' else 'R') for c,p,s in ((j.contig1,j.pos1,j.side1),(j.contig2,j.pos2,j.side2))]
        if any(all(a[0]==b[0] and a[2]==b[2] and abs(a[1]-b[1])<=15 for a,b in zip(ends,z)) for z in (obs,obs[::-1])):sa_ids.add(j.template);sa_start.add(j.start_proxy)
    for name,m in reads.items():
        if actual_pair(ends,len(k[2]),m):pair_ids.add(name)
    return {'HQ_SA_split_templates':len(sa_ids),'SA_unique_start_proxies':len(sa_start),'two_observed_mates_supporting_geometry':len(pair_ids),'HQ_primary_Q20_join_templates':len(exact),'SA_and_pair':len(sa_ids&pair_ids),'SA_and_exact':len(sa_ids&exact),'pair_and_exact':len(pair_ids&exact),'all_three':len(sa_ids&pair_ids&exact),'local_union_unique_templates':len(sa_ids|pair_ids|exact),'graph_split_discovery_templates':len(graph_names),'graph_and_SA':len(graph_names&sa_ids),'graph_and_local_union':len(graph_names&(sa_ids|pair_ids|exact))}

def exon_context(comp,events):
    ends=collections.defaultdict(set)
    for k in events:
        for n,p,side in k[:2]:ends[n.split('#',2)[2]].add((p,side))
    out=collections.defaultdict(lambda:collections.defaultdict(lambda:{'distance_to_nearest_exon_edge':10**12,'transcripts':set(),'exonic':set()}))
    with gzip.open(comp,'rt') as f:
        for s in f:
            x=s.rstrip('\n').split('\t');c=x[2];a,b=map(int,x[4:6]);
            for p,side in ends.get(c,()):
                q=p-(side=='L');
                if not a<=q<b:continue
                v=out[c,p,side][x[12]];v['transcripts'].add(x[1]);ex=list(zip(map(int,x[9].rstrip(',').split(',')),map(int,x[10].rstrip(',').split(','))));v['distance_to_nearest_exon_edge']=min(v['distance_to_nearest_exon_edge'],*(abs(p-i) for ab in ex for i in ab));
                if any(start<=q<end for start,end in ex):v['exonic'].add(x[1])
    return {k:{n:{'nearest_exon_edge_bp':v['distance_to_nearest_exon_edge'],'transcript_spans':len(v['transcripts']),'retained_base_exonic_transcripts':len(v['exonic'])} for n,v in genes.items()} for k,genes in out.items()}

def main():
    os.umask(0o077);assert st.gate();units=('survey19','survey12','prefix');dst=st.PUBLIC/'pilot-v1/geometry-ten-plus-control.json';assert not dst.exists();best,_=ck.select(units);ctrl,=[x for x in json.loads((st.PRIVATE/'candidates-control4.json').read_bytes()) if pilot.is_control(x['key'])];best=[ctrl]+best;f=refine.Fasta(pilot.W/'inputs/paths.fa');bams={r:st.sources(r)[0] for r in ('T','N')};keys={x['row']['id']:(tuple(x['key'][0]),tuple(x['key'][1]),x['key'][2]) for x in best};names=collections.defaultdict(lambda:collections.defaultdict(set));pins={}
    for u in ('control4',*units):
        j=json.loads((st.PUBLIC/f'pilot-v1/{u}.json').read_bytes());pins[u]=st.sha(st.PUBLIC/f'pilot-v1/{u}.json')
        for role in bams:
            d=st.PRIVATE/f'scan-{u}-{role}';assert st.sha(d/'receipt.json')==j['sample_checkpoint_sha256'][role];r=json.loads((d/'receipt.json').read_bytes());assert st.sha(d/'run/observations.tsv')==r['sha256']['run/observations.tsv'];v,_=refine.observe(d/'run',f)
            for eid,k in keys.items():names[eid][role].update(v.get(k,{}).get('names',()))
    genes=exon_context(st.PUBLIC/'public-gencode37/comp.gz',keys.values());report=[]
    for x in best:
        eid=x['row']['id'];k=keys[eid];row={'id':eid,'exon_context':[genes.get((n.split('#',2)[2],p,s),{}) for n,p,s in k[:2]]}
        try:row['samples']={role:check_bam(bam,k,names[eid][role],f) for role,bam in bams.items()}
        except st.ContigBindingError:row['not_assessable']='incompatible BAM contig';report.append(row);continue
        if pilot.is_control(k):assert row['samples']['T']['HQ_SA_split_templates']==16 and row['samples']['N']['local_union_unique_templates']==0,'failed previously measured SA control'
        report.append(row)
    out={'inputs':pins,'script_sha256':st.sha(__file__),'prior_method_sha256':st.sha(sv.__file__),'comparison':'same WGS, different evidence class, not independent specimen; SA requires both arms >=30 bp and MAPQ>=20, oriented cuts within 15 bp; two actual reciprocal HQ mates on opposing sides of derivative, projected physical span 80-1000 bp; intersections not additive','events':report};tmp=dst.with_suffix('.json.part');tmp.write_text(json.dumps(out,indent=2)+'\n');tmp.chmod(0o644);tmp.rename(dst);print('DNA GEOMETRY AUDIT PASSED, control plus shortlisted events',flush=True)
if __name__=='__main__':main()
