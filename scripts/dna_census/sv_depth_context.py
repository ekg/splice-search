#!/usr/bin/env python3
"""Post-audit ALL supported breakends, not a copy-number call. Measure whether a short, extreme depth peak
could limit inference about *chromosomal* origin of otherwise real library junction sequences. Do not retier by this flag.
"""
import collections, concurrent.futures, csv, io, json, os, statistics, subprocess as sp
from array import array
from pathlib import Path
from preflight import H,J,O,put,st
from finalize import SUPPORTED,write_text
from scan_all import lock


def intervals(positions,L):
    out=[]
    for p in sorted(positions):
        lo=max(0,p-5000);hi=min(L,p+5000)
        if out and lo<=out[-1][1]:out[-1][1]=max(out[-1][1],hi);out[-1][2].append(p)
        else:out.append([lo,hi,[p]])
    return out


def stats(d,start,L,p,side):
    A=lambda n:max(0,min(L,n))-start
    lo,hi=A(p-5000),A(p+5000);c0,c1=A(p-10),A(p+10);assert 0<=lo<=c0<c1<=hi<=len(d)
    core=d[c0:c1];left=d[lo:A(p-1000)];right=d[A(p+1000):hi];fl=left+right;fm=statistics.median(fl) if fl else None;cm=statistics.median(core);ok=len(core)==20 and len(left)>=2000 and len(right)>=2000 and fm is not None and fm>=20
    threshold=max(300,5*fm) if ok else None;idx=p-(side=='L')-start;flag=False;run=None
    if ok and cm>=threshold and lo<=idx<hi and d[idx]>=threshold:
        a,b=idx,idx+1
        while a>lo and d[a-1]>=threshold:a-=1
        while b<hi and d[b]>=threshold:b+=1
        run=[a+start,b+start];flag=a>lo and b<hi and b-a<=2000
    return {'core_min':min(core),'core_median':cm,'core_mean':round(sum(core)/len(core),2),'core_width':len(core),'left_flank_median':statistics.median(left) if left else None,'right_flank_median':statistics.median(right) if right else None,'pooled_flank_median':fm,'ratio':round(cm/fm,3) if fm else None,'evaluable':ok,'threshold':threshold,'run':run,'narrow_peak':bool(flag)}


def fixture():
    dep=array('i',[60])*12000;dep[5800:6200]=array('i',[360])*400
    x=stats(dep,0,12000,6000,'L');assert x['narrow_peak'] and x['run']==[5800,6200] and x['pooled_flank_median']==60
    assert not stats(dep,0,12000,5790,'L')['narrow_peak'] and not stats(dep,0,12000,12,'R')['evaluable'];dep[4500:7500]=array('i',[360])*3000;assert not stats(dep,0,12000,6000,'R')['narrow_peak'];assert intervals([6000,9000,32000],40000)==[[1000,14000,[6000,9000]],[27000,37000,[32000]]]


def source(c,bam,native,L,ends):
    vals={};interval_count=0
    for a,b,pp in intervals(ends,L):
        d=array('i',[0])*(b-a);reg=f'{native}:{a+1}-{b}';proc=sp.Popen(['samtools','depth','-a','-s','-G','3840','-q','20','-Q','20','-r',reg,str(bam)],stdout=sp.PIPE,text=True);prev=a-1
        try:
            for line in proc.stdout:
                n,i,z=line.rstrip('\n').split('\t');i=int(i)-1;v=int(z);assert n==native and a<=i<b and i>prev and v>=0;prev=i;d[i-a]=v
        finally:proc.stdout.close();status=proc.wait()
        if status:raise RuntimeError('incomplete local breakend depth trace')
        for p in pp:
            for s in sorted(ends[p]):vals[f'{p}:{s}']=stats(d,a,L,p,s)
        interval_count+=1
    return {'chr':c,'merged_intervals':interval_count,'ends':vals}


def main():
    os.umask(0o077);assert __debug__ and st.gate() and len(os.sched_getaffinity(0))<=8;fixture();src=J(H/'sources.json');f=J(O/'final-support-summary.json');rows=J(O/'audited-genome.json')['supported_events'];assert f['source_sha256']['audited_genome']==st.sha(O/'audited-genome.json') and st.sha(H/'sources.json')==J(O/'preflight.json')['private_source_manifest_sha256'];gap=J(O/'gap-context.json');known=[(g['chr'],a,b) for g in gap['groups'] for a,b in g['samples']['T']['depth']['high_depth_runs_intersecting_interval']];cfg={'audit':f['source_sha256']['audited_genome'],'existing_gap_peak_receipt':st.sha(O/'gap-context.json'),'source':st.sha(__file__),'scope':'Post-audit context on every supported GRCh38 retained end; no reselection or change to the frozen tiers. Per role, MQ/BQ20 overlap-suppressed depth. Core median on 20 bp across interbase cut vs pooled 1-5 kb flanks. Evaluable if both flanks contribute >=2kb and pooled median >=20. Flag if median core >=max(300,5x flank) and retained base lies in a contiguous depth run at least that high, bounded both sides and <=2 kb long. A descriptive flag, neither absolute CN, contamination, nor evidence of a particular mechanism.'};put(O/'all-breakend-context-config.json',cfg,0o644);bind=st.sha(O/'all-breakend-context-config.json');root=H/'supported-depth-context-v1';root.mkdir(mode=0o700,exist_ok=True);guard=lock(root/'owner.lock');ends=collections.defaultdict(lambda:collections.defaultdict(set));bams={r:st.sources(r)[0] for r in 'TN'};assert all([b.stat().st_size,b.stat().st_mtime_ns]==src[r]['bam_stat'] for r,b in bams.items())
    for v in rows:
        for e in (v['end1'],v['end2']):ends[e[0].split('#',2)[2]][e[1]].add(e[2])
    def unit(c,r):
        p=root/f'{c}-{r}.json'
        if p.exists():
            x=J(p);assert x['bind']==bind and x['role']==r and x['chr']==c and len(x['ends'])==sum(map(len,ends[c].values()));return x
        n=src[r]['nuclear'][c];L=src[r]['header'][n];x=source(c,bams[r],n,L,ends[c]);x.update(bind=bind,role=r);put(p,x,0o600);return x
    data={};pins={}
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        for c in sorted(ends):
            jobs={r:pool.submit(unit,c,r) for r in 'TN'};data[c]={r:j.result()['ends'] for r,j in jobs.items()};pins[c]={r:st.sha(root/f'{c}-{r}.json') for r in 'TN'}
    tally=collections.defaultdict(collections.Counter);pair_matrix=collections.defaultdict(collections.Counter);peak_roles=collections.Counter();delta=collections.Counter();pred=collections.Counter();summary_runs=collections.defaultdict(set);text=io.StringIO();w=csv.writer(text,delimiter='\t',lineterminator='\n');w.writerow('id tier class end chr cut0 retained_side T_core_median T_pooled_flank_median T_ratio T_evaluable T_narrow_peak T_run_if_above N_core_median N_pooled_flank_median N_ratio N_evaluable N_narrow_peak N_run_if_above inside_previously_measured_chr18_peak'.split());set6=[]
    for v in rows:
        zs={r:[] for r in 'TN'};cs=[];fixed=[];tier=v['tier'];cls,=v['class']
        for i,e in enumerate((v['end1'],v['end2'])):
            c=e[0].split('#',2)[2];p,s=e[1:];cs.append(c);base=p-int(s=='L');prior=any(c==cc and a<=base<b for cc,a,b in known);fixed.append(prior);line=[v['id'],tier,cls,i+1,c,p,s]
            for r in 'TN':
                z=data[c][r][f'{p}:{s}'];zs[r].append(z);old=v['local_Q20'][r]['depth_20bp_by_end'][i];delta[r+':min_changed_with_width']+=z['core_min']!=old['min'];delta[r+':mean_changed_with_width']+=abs(z['core_mean']-old['mean'])>0.011;line.extend([z['core_median'],z['pooled_flank_median'],z['ratio'],z['evaluable'],z['narrow_peak'],':'.join(map(str,z['run'])) if z['run'] else '.'])
                if z['narrow_peak']:summary_runs[(r,c)].add(tuple(z['run']))
            w.writerow([*line,prior])
        flags={r:[z['narrow_peak'] for z in zlist] for r,zlist in zs.items()};nf=sum(flags['T']);nn=sum(flags['N']);tally[tier]['models']+=1;tally[tier]['T_any_narrow_peak']+=int(nf>0);tally[tier]['T_two_narrow_peaks']+=int(nf==2);tally[tier]['T_any_and_N_evaluable_neither']+=int(nf>0 and nn==0 and all(z['evaluable'] for z in zs['N']));tally[tier]['N_any_narrow_peak']+=int(nn>0);tally[tier]['both_T_ends_evaluable']+=all(z['evaluable'] for z in zs['T']);tally[tier]['both_N_ends_evaluable']+=all(z['evaluable'] for z in zs['N']);tally[tier]['premeasured_chr18_peak_any_end']+=int(any(fixed));tally[tier]['premeasured_chr18_peak_both_ends']+=int(all(fixed));pred[cls]+=any(fixed);peak_roles[f'T_{nf}_N_{nn}_flagged_ends']+=1
        if cls=='trans':
            pair=' / '.join(sorted(cs));m=pair_matrix[pair];m['models']+=1;m['premeasured_chr18_peak']+=any(fixed);m['T_any_narrow']+=int(nf>0);m['T_both_narrow']+=int(nf==2)
            if set(cs)=={'chr6','chr18'} and any(fixed):set6.append((v['end1'],v['end2'])[cs.index('chr6')][1])
    write_text(O/'supported-breakend-context.tsv',text.getvalue());out={'cfg':bind,'all_groups_sha256':pins,'tsv_sha256':st.sha(O/'supported-breakend-context.tsv'),'supported_models':len(rows),'tier_counts_context':dict(tally),'T_N_peak_flags_per_model':peak_roles,'interchromosomal_chromosome_pairs':dict(pair_matrix),'existing_chr18_peak_incident_model_class':pred,'chr6_partner_cut_range_for_chr18_fixed_peak':[min(set6),max(set6)] if set6 else [],'wider_vs_short_window_depth_checks_not_new_evidence':delta,'interpretation':'Overlapping peaks, nearby oriented cuts and chromosome-pair counts are not phase, independent mutation counts or proof of chromothripsis. Merged local intervals, not a genome-wide CN segmentation. A short-template-rich peak may arise biologically or technically. A model outside flagged peaks is not thereby validated.'};put(O/'supported-depth-context.json',out,0o644);print('GENOME ALL-SUPPORTED BREAKEND DEPTH CONTEXT COMPLETE',len(rows),'models, no retiering',flush=True);guard.close()

if __name__=='__main__':main()
