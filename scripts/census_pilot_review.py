#!/usr/bin/env python3
"""Pilot ledger and rescue queue; rank molecule-backed local split models, not validated fusions.
Does NOT read a known fusion probe, rank by gene symbols, or assign an unmeasured N_walk.
"""
from collections import Counter, defaultdict
import csv
import gzip
import json
import os
from pathlib import Path
import shutil
import sys
import tempfile
from census_refine import canonical, compact, fasta, rc

PHYS={'trans','cis_backtrack','same_gene_backtrack','cis_strand_switch','cis_long_gap'}
FLANK=50

def load(path):
    with (gzip.open if path.suffix=='.gz' else open)(path,'rt') as f:yield from csv.DictReader(f,delimiter='\t')

def same_boundary(g,m):
    lo,hi=sorted((int(g['left_q_end0']),int(g['right_q_start0'])))
    return (all(g[s+'_path'].split('#')[-1]==m[s+'_path'].split('#')[-1] and g[s+'_strand']==m[s+'_strand'] for s in ['left','right']) and all(lo-150<=x<=hi+150 for x in [int(m['left_q1']),int(m['right_q0'])]))

def observed_window(g,detail,rep,seq):
    """Standardize the *observed* window about the first lexicographic equivalent model."""
    for i,j,lc,r,ins in detail[1]:
        t=(g['left_path'],g['left_strand'],lc,g['right_path'],g['right_strand'],r,ins)
        if canonical(*t)!=rep:continue
        assert seq[i:j]==ins
        if i<FLANK or len(seq)-j<FLANK:return None,t==rep
        w=seq[i-FLANK:j+FLANK];return (w if t==rep else rc(w)),t==rep
    raise ValueError('No native representation for chosen model')

def tsvwriter(f,cols):
    w=csv.DictWriter(f,cols,delimiter='\t',lineterminator='\n');w.writeheader();return w

def run(root):
    os.umask(0o022);d=root/'results/fusion-census-v1';p=d/'pilot-01';l=d/'pilot-01-local/local';s=d/'pilot-01-splice';dest=d/'pilot-01-review-v2';assert not dest.exists()
    tmp=root/'scratch/fusion-census-v1';out=Path(tempfile.mkdtemp(prefix='review.',dir=tmp));out.chmod(0o755);shutil.copyfile(__file__,out/'census_pilot_review.py')
    nrows=defaultdict(list)
    for r in load(p/'nominations/nominations.tsv'):nrows[r['path']].append(r)
    loc={(r['path'],int(r['edge0'])):r for r in load(l/'local-model-evidence.tsv.gz')};cmp={(r['path'],int(r['edge0'])):r for r in load(s/'nomination-review.tsv.gz')}
    assert loc.keys()==cmp.keys() and len(loc)==sum(map(len,nrows.values()))
    models={r['local_model_id']:r for r in load(l/'local-models.tsv')}
    mm=defaultdict(list)
    for ax in ['CHM13','GRCh38']:
        for r in load(s/ax/'split-pairs.tsv'):mm[ax,r['path']].append(r)
    evidence=defaultdict(lambda:defaultdict(list));win=defaultdict(lambda:defaultdict(set));labels=defaultdict(set);classes=defaultdict(set);seen=Counter();reasons=defaultdict(Counter)
    with gzip.open(out/'unresolved-edges.tsv.gz','wt',compresslevel=1) as uf:
        uw=tsvwriter(uf,'path zmw edge0 class local_status CHM13_splice_status anchor_flags'.split())
        for name,seq in fasta(p/'walk/sample.fa'):
            for i,g in enumerate(nrows.get(name,())):
                a=loc[name,i];st=cmp[name,i]['splice_status'];mid=a['local_model_id'];z=a['zmw'];assert g['zmw']==z;seen[a['status']]+=1;reasons[a['status']][st]+=1
                if mid=='.':uw.writerow(dict(path=name,zmw=z,edge0=i,**{'class':g['class']},local_status=a['status'],CHM13_splice_status=st,anchor_flags=g['flags']));continue
                rep=tuple(json.loads(models[mid]['equivalent_models_CHM13_interbase0_JSON'])[0]);w,fw=observed_window(g,json.loads(a['native_query_bounds_matches_and_equivalent_cuts']),rep,seq)
                if w:win[mid][z].add(w)
                hq=(st=='two_HQ_split_placements');g38=any(same_boundary(g,m) for m in mm.get(('GRCh38',name),()));axes=g['axis_check']=='concordant_transition'
                evidence[mid][z].append((name,i,hq,g38,axes,st,g['flags']));classes[mid].add(g['class']);labels[mid].add('|'.join((g['left_genes'],g['right_genes']) if fw else (g['right_genes'],g['left_genes'])))
    assert evidence.keys()==models.keys();den=json.loads((p/'nominations/summary.json').read_text())['sample_ZMW'];summaries=[];tier_counts=Counter();consensuses={}
    with gzip.open(out/'read-evidence.tsv.gz','wt',compresslevel=1) as f:
        ew=tsvwriter(f,'model_id zmw path_edge0_JSON N_split_vote N_two_mapper_axis_vote N_two_mapper_and_graph_axis_vote splice_statuses anchor_flags observed_windows'.split())
        for mid,zm in evidence.items():
            cnt=Counter();votes=Counter();has_comp=set()
            for z,items in zm.items():
                hq=any(h for _,_,h,*_ in items);two=any(h and gg for _,_,h,gg,*_ in items);strict=any(h and gg and ax for _,_,h,gg,ax,_,_ in items)
                if any('competitor' in st or st=='one_HQ_alignment_places_both_centres' for *_,st,flags in items):has_comp.add(z)
                windows=win[mid].get(z,set())
                if len(windows)==1:votes.update(windows)
                # Counter on its first update can preserve a bool rather than add it to 0.
                # Counts must serialize as 0/1 even for a singleton model.
                cnt.update(dict(split=int(hq),both=int(two),strict=int(strict),window_conflict=int(len(windows)>1)))
                ew.writerow(dict(model_id=mid,zmw=z,path_edge0_JSON=compact([[n,i] for n,i,*_ in items]),N_split_vote=int(hq),N_two_mapper_axis_vote=int(two),N_two_mapper_and_graph_axis_vote=int(strict),splice_statuses=','.join(sorted({row[-2] for row in items})),anchor_flags=';'.join(sorted({row[-1] for row in items})),observed_windows=','.join(sorted(windows)) or '.'))
            largest=max(votes.values(),default=0);modal=sorted(w for w,n in votes.items() if n==largest);row=models[mid];ins=int(row['unassigned_nt']);assert len(zm)==int(row['nominated_ZMW'])
            if modal:consensuses[mid]=modal[0]
            if cnt['strict']>=2 and ins<=30:tier='recurrent_split_for_review'
            elif cnt['strict']>=2:tier='recurrent_split_long_unassigned'
            elif cnt['split']>=2:tier='recurrent_CHM13_split_only_or_axis_unresolved'
            elif cnt['split']:tier='one_split_molecule'
            else:tier='no_clean_CHM13_split'
            tier_counts[tier]+=1
            summaries.append(dict(model_id=mid,**{'class':','.join(sorted(classes[mid]))},oriented_gene_labels=';'.join(sorted(labels[mid])),tier=tier,N_model=len(zm),N_split=cnt['split'],N_both_mapper_axes=cnt['both'],N_both_mapper_and_anchor_axes=cnt['strict'],N_with_spanning_alignment=len(has_comp),N_model_with_modal_window=largest,n_modal_window_ties=len(modal),window_conflict_ZMW=cnt['window_conflict'],N_walk='NA',N_walk_status='not_assayed',pilot_QC_ZMW=den,N_split_per_million_primary_sample_ZMW=round(cnt['split']*1e6/den,4),unassigned_nt=ins,equivalent_models_CHM13_interbase0_JSON=row['equivalent_models_CHM13_interbase0_JSON']))
    for r in summaries:
        counts=[r[k] for k in ('N_model','N_split','N_both_mapper_axes','N_both_mapper_and_anchor_axes')]
        assert all(type(n) is int for n in counts) and counts==sorted(counts,reverse=True)
    summaries.sort(key=lambda r:(r['class'],-r['N_split'],-r['N_both_mapper_and_anchor_axes'],-r['N_model'],r['model_id']));ranks=Counter()
    with (out/'events.tsv').open('w') as f,(out/'junction-windows.fa').open('w') as fa:
        w=tsvwriter(f,['within_class_split_rank',*summaries[0]] if summaries else ['model_id']);
        for r in summaries:
            ranks[r['class']]+=1;w.writerow(dict(within_class_split_rank=ranks[r['class']],**r));mid=r['model_id']
            if mid in consensuses:print('>'+mid,consensuses[mid],sep='\n',file=fa)
    # Inspect comparator opportunities independently of transcript names. Not sensitivity vs truth.
    flows={r['path']:r['status'] for r in load(p/'nominations/sample-flow.tsv.gz')};physical={n for n,rs in nrows.items() if any(r['class'] in PHYS for r in rs)};rescues=set();strata=defaultdict(Counter);by_flow=defaultdict(set)
    with gzip.open(out/'CHM13-mapper-only-rescue.tsv.gz','wt',compresslevel=1) as f:
        uw=None
        for (ax,name),pairs in mm.items():
            if ax!='CHM13':continue
            for r in pairs:
                if r['class'] not in PHYS:continue
                short=min(int(r[s+'_q1'])-int(r[s+'_q0']) for s in ('left','right'));arm_bin='100-149' if short<150 else ('150-249' if short<250 else '250+')
                match=any(g['class'] in PHYS and same_boundary(g,r) for g in nrows.get(name,()));strata[r['class'],arm_bin].update(dict(mapper_pairs=1,graph_compatible=int(match)));
                if name in physical:continue
                rescues.add(name);by_flow[flows[name]].add(name);extra=dict(r,anchor_flow=flows[name],shorter_mapped_arm_bp=short,reason='mapper_only_not_base_resolved');uw=uw or tsvwriter(f,list(extra));uw.writerow(extra)
    with (out/'mapper-opportunity.tsv').open('w') as f:
        print('CHM13_pair_class\tshorter_arm_bp\teligible_mapper_pairs\tcompatible_graph_pairs\tno_compatible_graph_pair',file=f)
        for k,v in sorted(strata.items()):print(*k,v['mapper_pairs'],v['graph_compatible'],v['mapper_pairs']-v['graph_compatible'],sep='\t',file=f)
    assert len(rescues)==json.loads((s/'comparison.json').read_text())['axes']['CHM13']['mapper_only']
    doc=dict(pilot_QC_ZMW=den,anchor_edges=sum(seen.values()),local_status=dict(seen),by_local_model_status_and_CHM13_alignment=dict(reasons),local_models=len(summaries),models_with_clean_split=sum(r['N_split']>0 for r in summaries),tier_counts=dict(tier_counts),CHM13_mapper_only_paths=len(rescues),mapper_only_by_graph_flow={k:len(v) for k,v in by_flow.items()},N_walk='not assayed for de novo models',note='Review only. Recurrence is across ZMWs in one library, not specimens. Normal transcriptome, RT/PCR/primer and genomic checks remain open.')
    (out/'review.json').write_text(json.dumps(doc,indent=2)+'\n');out.rename(dest);print(json.dumps(doc,indent=2))

if __name__=='__main__':run(Path(sys.argv[1]).resolve())
