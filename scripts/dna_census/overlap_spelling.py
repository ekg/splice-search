#!/usr/bin/env python3
"""Do two overlapping aligned deletion signatures describe independently readable local sequences?
Post-discovery only. Same outer anchors for reference/alternate/unexpected sequences, one physical mate at a time.
"""
import collections, itertools, os, subprocess as sp, tempfile
from pathlib import Path
from preflight import H,J,O,W,put,st
from scan_all import lock
import audit_all,refine


def hits(s,w):
    j=s.find(w)
    while j>=0:
        yield j
        j=s.find(w,j+1)


def bounded_mate(s,q,left,right):
    """Require a unique ordered, nonoverlapping anchor pair (on one strand) BEFORE the Q gate."""
    spans=[]
    for seq,qual in ((s,q),(refine.rc(s),q[::-1])):
        a=list(hits(seq,left));b=list(hits(seq,right)) if a else []
        for i in a:
            for j in b:
                if j>=i+len(left):spans.append((seq[i:j+len(right)],qual[i:j+len(right)]))
    if not spans:return None,'no_ordered_anchors'
    if len(spans)!=1:return None,'multiple_anchor_placements'
    word,quality=spans[0]
    if set(word)-set('ACGT') or min(quality)<'5':return None,'ambiguous_bases_or_low_quality'
    return word,'pass'


def layout(ref,c,events,w):
    lo=min(v['cut0'] for v in events);hi=max(v['cut0']+v['length'] for v in events);wild=ref.segment(c,lo-w,hi+w)
    assert set(wild)<=set('ACGT');left=wild[:w];right=wild[-w:];seqs={'reference':wild,'delete_entire_interval_control':left+right}
    for v in events:
        start=v['cut0']-(lo-w);seqs[v['id']]=wild[:start]+wild[start+v['length']:]
    # Collapse identical predicted spellings instead of assigning ambiguous identical alleles to separate votes.
    labels=collections.defaultdict(list)
    for k,s in seqs.items():labels[s].append(k)
    return left,right,seqs,{s:'='.join(sorted(v)) for s,v in labels.items()}


def groups(rows):
    for c,g in itertools.groupby(sorted((v for v in rows if v['op']=='D'),key=lambda v:(v['chr'],v['cut0'])),lambda v:v['chr']):
        a=[];end=-1
        for v in g:
            if v['cut0']>=end:
                if len(a)>1:yield c,a
                a=[];end=-1
            a.append(v);end=max(end,v['cut0']+v['length'])
        if len(a)>1:yield c,a


def fixture():
    l='ACGAG';r='CATAC';w=l+'GGCT'+r
    for s in (w,refine.rc(w)):
        assert bounded_mate(s,'5'*len(s),l,r)==(w,'pass')
    assert bounded_mate(w,'I'*6+'!'+ 'I'*(len(w)-7),l,r)[1]=='ambiguous_bases_or_low_quality'
    assert bounded_mate(l+w,'I'*(len(l)+len(w)),l,r)[1]=='multiple_anchor_placements'
    assert bounded_mate(l+'N'+r,'I'*(len(l)+1+len(r)),l,r)[1]=='ambiguous_bases_or_low_quality'
    assert bounded_mate(l,'I'*len(l),l,r)[1]=='no_ordered_anchors' and bounded_mate(r,'I'*len(r),l,r)[1]=='no_ordered_anchors'
    s=[{'chr':'chr1','id':str(a),'cut0':a,'length':n,'op':'D'} for a,n in [(10,20),(29,15),(44,8),(55,4)]];assert [[x['id'] for x in v] for c,v in groups(s)]==[['10','29']]


def assay(bam,native,reg,words,models):
    wc={k:set() for k in words};short_by_mate=collections.Counter();raw={w:collections.defaultdict(set) for w in models};e={w:collections.defaultdict(set) for w in models};qc={w:collections.Counter() for w in models};n=0;read_lens=collections.Counter()
    command=['samtools','view','-M','-F','3844','-q','20',str(bam),reg];p=sp.Popen(command,stdout=sp.PIPE,text=True)
    try:
        for line in p.stdout:
            x=line.rstrip('\n').split('\t',11);assert x[2]==native
            if int(x[4])==255 or x[10]=='*' or len(x[9])!=len(x[10]):continue
            n+=1;name=x[0];s=x[9].upper();q=x[10];read_lens[len(s)]+=1;start=(x[2],int(x[3]),bool(int(x[1])&16));this=[]
            for k,orient in words.items():
                if any(min(q[j:j+len(word)])>='5' for word in orient for j in hits(s,word)):
                    wc[k].add(name);this.append(k)
            if this:short_by_mate[','.join(sorted(this))]+=1
            for w,(left,right,seqs,labels) in models.items():
                f,status=bounded_mate(s,q,left,right);qc[w][status]+=1
                if f is not None:
                    raw[w][name].add(f);e[w][name,f].add(start)
    finally:p.stdout.close();status=p.wait()
    if status:raise RuntimeError('local outer-anchor stream failed')
    informative={};private={}
    for w,byname in raw.items():
        labels=models[w][3];classes={s:set() for s in labels.values()};observed=collections.defaultdict(set);others=set();conf=0
        for name,spells in byname.items():
            if len(spells)!=1:conf+=1;continue
            s=next(iter(spells));observed[s].add(name)
            if s in labels:classes[labels[s]].add(name)
            else:others.add(name)
        assert len(byname)==sum(map(len,classes.values()))+len(others)+conf and sum(qc[w].values())==n
        starts={s:len(set().union(*(e[w][name,s] for name in names))) for s,names in observed.items()}
        private[w]={s:{'templates':len(names),'starts':starts[s]} for s,names in observed.items()}
        informative[w]={'mate_fates':dict(qc[w]),'templates_with_HQ_span':len(byname),'templates_conflicting_between_mates':conf,'templates_unique_spelling':{k:len(names) for k,names in classes.items()},'start_proxies_by_modeled_spelling':{label:starts.get(s,0) for s,label in labels.items()},'other_spelling_templates':len(others),'distinct_other_spellings':sum(s not in labels for s in observed),'other_spellings_on_two_templates':sum(s not in labels and len(ns)>=2 for s,ns in observed.items()),'word_templates_with_each_outer_model':{eid:{k:len(names&v) for k,v in classes.items()} for eid,names in wc.items()}}
    return {'HQ_primary_mates':n,'observed_HQ_mate_lengths':read_lens,'short_word_templates':{k:len(v) for k,v in wc.items()},'short_word_pairwise_template_intersections':{'/'.join(sorted((a,b))):len(wc[a]&wc[b]) for a,b in itertools.combinations(wc,2)},'distinct_templates_any_short_word':len(set().union(*wc.values())),'same_mate_short_word_patterns':short_by_mate,'outer_anchor_tests':informative},private


def main():
    os.umask(0o077);assert __debug__ and st.gate() and len(os.sched_getaffinity(0))<=6;fixture();src=J(H/'sources.json');pf=J(O/'preflight.json');assert pf['private_source_manifest_sha256']==st.sha(H/'sources.json');receipt=O/'aligned-gap-summary.json';a=J(receipt);parent=H/'aligned-gap-v1';assert a['private_complete_sha256']==st.sha(parent/'complete.json');pc=J(parent/'complete.json');assert sum(a['audit_tiers'].values())==len(pc['audited'])==a['strict_audited_models'];root=H/'gap-overlap-spelling-v1';root.mkdir(exist_ok=True,mode=0o700);guard=lock(root/'owner.lock');d=Path(tempfile.mkdtemp(prefix='session-',dir=root));fa=W/'inputs/paths.fa';f=refine.Fasta(fa);binary=audit_all.panel_tool(d);sets={};allwords=set();widths=(20,24)
    for c,events in groups(a['aligned_gap_and_literal_supported']):
        path='GRCh38#0#'+c;gkey='+'.join(sorted(v['id'] for v in events));models={w:layout(f,path,events,w) for w in widths};probes={}
        for v in events:
            r=parent/'events'/f"{v['id']}.json";assert st.sha(r)==pc['audited'][v['id']] and J(r)['tier']=='aligned_gap_and_literal_supported';end=(path,v['cut0']+v['length'],'R');probe=refine.junction_word(f,((path,v['cut0'],'L'),end,''),20);probes[v['id']]={probe,refine.rc(probe)};assert probe in models[20][2][v['id']];allwords.add(probe)
        sets[gkey]=(c,events,models,probes);allwords.update(s for l,r,m,_ in models.values() for s in [l,r,*m.values()])
    cfg={'aligned_gap_summary_sha256':st.sha(receipt),'code_sha256':st.sha(__file__),'literal_binary_sha256':st.sha(binary),'outer_anchor_widths':widths,'rule':'post hoc overlap groups among all supported deletions only. Use exactly the same two outside anchors for WT, each simple alternate spelling, deletion of entire union control, and previously unspecified sequences. Whole interval exactly Q20 on one HQ primary mate, either strand; discard ambiguous anchor pair on a mate, exclude counted templates with conflicting outer spans. Widths are nested, never add.'};put(O/'gap-overlap-configuration.json',cfg,0o644);bind=st.sha(O/'gap-overlap-configuration.json');ld=d/'literal';ld.mkdir();lit=audit_all.literal(binary,fa,f,allwords,ld) if allwords else {};result=[];bams={r:st.sources(r)[0] for r in 'TN'};assert all([b.stat().st_size,b.stat().st_mtime_ns]==src[r]['bam_stat'] for r,b in bams.items())
    for gid,(c,events,models,probes) in sets.items():
        lo=min(v['cut0'] for v in events);hi=max(v['cut0']+v['length'] for v in events);refpan={};roles={};privacy={}
        for w,(l,r,m,_) in models.items():refpan[w]={'outer_anchor_panel_counts':[lit[audit_all.canon(k)] for k in (l,r)],'full_spelling_panel_counts':{k:lit[audit_all.canon(s)] for k,s in m.items()},'full_spelling_lengths':{k:len(s) for k,s in m.items()},'which_short_words_each_model_contains':{k:sorted(eid for eid,pair in probes.items() if any(z in s for z in pair)) for k,s in m.items()}}
        for r,bam in bams.items():
            native=src[r]['nuclear'][c];reg=f'{native}:{max(1,lo-1024+1)}-{min(hi+1024,src[r]["header"][native])}';roles[r],privacy[r]=assay(bam,native,reg,probes,models)
        put(root/(gid+'.json'),{'config_sha256':bind,'observed_outer_spelling_counts_private':privacy},0o600);result.append({'group':gid,'chr':c,'interval_union_start0_end0':[lo,hi],'members':[v['id'] for v in events],'public_reference_checks':refpan,'samples':roles,'private_spelling_counts_sha256':st.sha(root/(gid+'.json'))})
    put(O/'gap-overlap-spelling.json',{'config_sha256':bind,'audited_groups':result,'interpretation':'Same local short-read DNA, no cell/long-range phasing, event history, germline exclusion or RNA inference. Unmodeled retained spellings are not assumed to be a particular allele. Reference and alternate intervals have different lengths and read opportunities.'},0o644);print(f'OVERLAPPING GAP COMMON-OUTER-ANCHOR AUDIT COMPLETE: {len(result)} locus group(s)',flush=True);guard.close()

if __name__=='__main__':main()
