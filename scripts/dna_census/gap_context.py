#!/usr/bin/env python3
"""Local origin check after the aligned-gap and common-flank audits. Short molecules in a deep pileup
are not proof that both alternative sequences are carried on tumour chromosomes. No genome-wide CN call.
"""
import bisect, collections, itertools, os, re, statistics, subprocess as sp, tempfile
from pathlib import Path
from preflight import H,J,O,W,put,st
from scan_all import lock
import audit_all, overlap_spelling as outer, refine
CIG=re.compile(r'(\d+)([MIDNSHP=X])'); DISTS=(100,250,500,1000)


def tiles(f,path,lo,hi):
    out={}
    for side in ('L','R'):
        for distance in range(0,1601,20):
            a=lo-distance-40 if side=='L' else hi+distance
            if a<0 or a+40>f.d[path][0]:continue
            s=f.get(path,a,a+40)
            if set(s)<=set('ACGT'):out[a]=(s,side,distance)
    return out


def alignment(x,starts,ts):
    seq=x[9].upper();qual=x[10];start=int(x[3])-1;pos=start;q=0;words=[];ops=CIG.findall(x[5]);assert ''.join(n+op for n,op in ops)==x[5]
    for z,op in ops:
        n=int(z)
        if op in 'M=X':
            for a in starts[bisect.bisect_left(starts,pos):bisect.bisect_right(starts,pos+n-40)]:
                word,side,dist=ts[a];j=q+a-pos
                if seq[j:j+40]==word and len(qual[j:j+40])==40 and min(qual[j:j+40])>='5':words.append((a,side,dist))
        if op in 'MIS=X':q+=n
        if op in 'MDN=X':pos+=n
    assert q==len(seq)==len(qual);flag=int(x[1]);return {'a':start,'b':pos,'rev':bool(flag&16),'mate_rev':bool(flag&32),'mate_c':x[2] if x[6]=='=' else x[6],'mate_a':int(x[7])-1,'mate_unmapped':bool(flag&8),'tiles':words}


def reciprocal(c,u,v):
    return all(not a['mate_unmapped'] and a['mate_c']==c and a['mate_a']==b['a'] and a['mate_rev']==b['rev'] for a,b in ((u,v),(v,u)))


def inward(u,v):
    if u['rev']==v['rev']:return False
    fw,rv=(v,u) if u['rev'] else (u,v)
    return fw['a']<rv['b'] and max(u['b'],v['b'])-min(u['a'],v['a'])<=1200


def depth(bam,c,a,b,lo,hi):
    reg=f'{c}:{a+1}-{b}';raw=sp.check_output(['samtools','depth','-a','-s','-G','3840','-q','20','-Q','20','-r',reg,str(bam)],text=True);dep={int(y[1])-1:int(y[2]) for line in raw.splitlines() if (y:=line.split('\t'))[0]==c};assert set(dep)<=set(range(a,b));v=[dep.get(i,0) for i in range(a,b)];fl=[v[i-a] for i in range(a,b) if i<lo-1000 or i>=hi+1000];assert fl;base=statistics.median(fl);assert base>0;top=5*base;runs=[]
    for high,grp in itertools.groupby(range(a,b),lambda i:v[i-a]>=top):
        g=list(grp)
        if high and g[0]<hi and g[-1]>=lo:runs.append([g[0],g[-1]+1])
    vals=v[lo-a:hi-a];return {'flank_median':base,'threshold_5x':top,'union_interval_median':statistics.median(vals),'union_interval_minmax':[min(vals),max(vals)],'high_depth_runs_intersecting_interval':runs}


def pair_report(templates,evidence,c,lo,hi,envelope):
    z=collections.Counter();dist=collections.Counter();fragments=set();spans=[]
    for name,roles in evidence.items():
        z['template_names']+=1;rec=templates[name];z['both_HQ_local_mates_observed']+=int(set(rec)=={1,2});
        if set(rec)!={1,2} or len(rec[1])!=1 or len(rec[2])!=1:continue
        u,v=rec[1][0],rec[2][0]
        if not reciprocal(c,u,v):continue
        z['both_HQ_primaries_reciprocal']+=1
        if not inward(u,v):continue
        z['reciprocal_inward_ref_span_at_most_1200']+=1;fragments.add(tuple(sorted((x['a'],x['b'],x['rev']) for x in (u,v))));spans.append(max(u['b'],v['b'])-min(u['a'],v['a']));linked=set()
        # A separate, actually sequenced opposite mate, not PNEXT, supplies the outside words.
        for m in roles:
            for a,s,d in rec[3-m][0]['tiles']:
                for n in DISTS:
                    if d>=n:linked.update((f'{n}:any',f'{n}:{s}'))
                if envelope and (a+40<=envelope[0] or a>=envelope[1]):linked.update(('past_high_depth_run:any','past_high_depth_run:'+s))
        dist.update(linked)
    return {'counts':dict(z),'other_mate_reaches_unique_tile':dict(dist),'distinct_ref_span_endpoint_strand_proxies':len(fragments),'median_inward_reference_span':statistics.median(spans) if spans else None}


def sample(bam,c,L,lo,hi,ts,seqs,probes):
    a=max(0,lo-5000);b=min(L,hi+5000);dep=depth(bam,c,a,b,lo,hi);runs=dep['high_depth_runs_intersecting_interval'];envelope=(min(x[0] for x in runs),max(x[1] for x in runs)) if runs else None;names=collections.defaultdict(lambda:collections.defaultdict(list));votes=collections.defaultdict(lambda:collections.defaultdict(set));starts=sorted(ts);n=0
    targets={**{'full:'+k:{s,refine.rc(s)} for k,s in seqs.items()},**probes};reg=f'{c}:{a+1}-{b}';p=sp.Popen(['samtools','view','-F','3844','-q','20',str(bam),reg],stdout=sp.PIPE,text=True)
    try:
        for line in p.stdout:
            x=line.rstrip('\n').split('\t',11);flag=int(x[1]);assert x[2]==c;mate=1 if flag&64 else 2
            if not flag&1 or bool(flag&64)==bool(flag&128) or int(x[4])==255 or x[10]=='*':continue
            u=alignment(x,starts,ts);names[x[0]][mate].append(u);n+=1
            for kind,opts in targets.items():
                if any(min(x[10][j:j+len(w)])>='5' for w in opts for j in outer.hits(x[9],w)):votes[kind][x[0]].add(mate)
    finally:p.stdout.close();status=p.wait()
    if status:raise RuntimeError('incomplete local pair stream')
    return {'depth':dep,'HQ_primary_read_records':n,'reference_interval_half_open':[a,b],'linked_template_counts':{k:pair_report(names,votes[k],c,lo,hi,envelope) for k in targets}}


def fixture():
    mk=lambda a,b,rev,ma,mr,tt:{'a':a,'b':b,'rev':rev,'mate_a':ma,'mate_c':'1','mate_rev':mr,'mate_unmapped':False,'tiles':tt}
    u=mk(100,250,False,460,True,[]);v=mk(460,610,True,100,False,[(520,'R',300)]);z=pair_report({'n':{1:[u],2:[v]},'solo':{1:[u]}},{'n':{1},'solo':{1}},'1',100,220,(50,350));assert z['counts']['template_names']==2 and z['counts']['both_HQ_primaries_reciprocal']==1 and z['other_mate_reaches_unique_tile']['250:any']==1 and not z['other_mate_reaches_unique_tile'].get('500:any');bad=dict(v,mate_a=99);assert not reciprocal('1',u,bad);assert not inward(u,dict(v,rev=False))
    x=['n','65','1','101','60','25M50D45M','=','461','0','A'*70,'I'*70];ts={175:('A'*40,'R',0),140:('A'*40,'R',0)};w=alignment(x,sorted(ts),ts);assert w['b']==220 and w['tiles']==[(175,'R',0)]


def main():
    os.umask(0o077);assert __debug__ and st.gate() and len(os.sched_getaffinity(0))<=6;fixture();src=J(H/'sources.json');assert st.sha(H/'sources.json')==J(O/'preflight.json')['private_source_manifest_sha256'];first=J(O/'aligned-gap-summary.json');spelling=J(O/'gap-overlap-spelling.json');assert spelling['config_sha256']==st.sha(O/'gap-overlap-configuration.json') and J(O/'gap-overlap-configuration.json')['aligned_gap_summary_sha256']==st.sha(O/'aligned-gap-summary.json');root=H/'overlap-flank-context-v1';root.mkdir(exist_ok=True,mode=0o700);l=lock(root/'owner.lock');d=Path(tempfile.mkdtemp(dir=root,prefix='session-'));f=refine.Fasta(W/'inputs/paths.fa');binary=audit_all.panel_tool(d);plan={};words=set();rows={v['id']:v for v in first['aligned_gap_and_literal_supported']}
    for grp in spelling['audited_groups']:
        c=grp['chr'];path='GRCh38#0#'+c;lo,hi=grp['interval_union_start0_end0'];ts=tiles(f,path,lo,hi);words.update(s for s,side,dist in ts.values());plan[grp['group']]=(c,lo,hi,ts,[rows[x] for x in grp['members']]);
    cfg={'spelling_receipt_sha256':st.sha(O/'gap-overlap-spelling.json'),'code_sha256':st.sha(__file__),'literal_binary':st.sha(binary),'definition':'Only overlapping supported deletion groups; local +/-5 kb BAM interval. Median HQ overlap-suppressed depth at bases 1-5 kb from interval; report every >=5x local-median run intersecting the interval. On separate actual reciprocal HQ inward primary mate, exact 40-nt Q20 tile at aligned reference position (tiled every 20 bp out to 1600 each side), unique in GRCh38. Distances from union interval 100/250/500/1000 bp. Descriptive continuity only; absence is conditioned on mate length/span/opportunity, no proof of artefact, chromosomal origin, absolute CN or purity.'};put(O/'gap-context-config.json',cfg,0o644);ld=d/'panel';ld.mkdir();lit=audit_all.literal(binary,W/'inputs/paths.fa',f,words,ld) if words else {};out=[];bams={r:st.sources(r)[0] for r in 'TN'};assert all([b.stat().st_size,b.stat().st_mtime_ns]==src[r]['bam_stat'] for r,b in bams.items())
    for gid,(c,lo,hi,ts,events) in plan.items():
        path='GRCh38#0#'+c;keep={p:t for p,t in ts.items() if lit[audit_all.canon(t[0])].get('GRCh38#0',0)==1};_,_,seqs,_=outer.layout(f,path,events,24);probes={}
        for v in events:
            w=refine.junction_word(f,((path,v['cut0'],'L'),(path,v['cut0']+v['length'],'R'),''),20);probes['word:'+v['id']]={w,refine.rc(w)}
        samples={r:sample(bams[r],src[r]['nuclear'][c],f.d[path][0],lo,hi,keep,seqs,probes) for r in 'TN'};out.append({'group':gid,'chr':c,'modeled_union':[lo,hi],'eligible_unique_GRCh38_tiles':{side:sum(s==side for _,s,_ in keep.values()) for side in 'LR'},'samples':samples})
    put(O/'gap-context.json',{'config':st.sha(O/'gap-context-config.json'),'groups':out,'caution':'Not a genome-wide copy-number analysis. Flank linkage in one library is not independent material. Do not estimate clone fractions from read counts in a focal pileup.'},0o644);l.close();print('OVERLAP LOCUS DEPTH AND ACTUAL OUTER-MATE CONTEXT COMPLETE',flush=True)

if __name__=='__main__':main()
