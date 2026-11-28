"""Window-incidence maps of already supported local DNA adjacencies. Not derivative assembly."""
from collections import Counter, defaultdict
from html import escape
from itertools import combinations_with_replacement
from math import log1p

CHROM = ['chr'+str(i) for i in range(1,23)]+['chrX','chrY']
ORDER = {k:i for i,k in enumerate(CHROM)}


def chrpair(a,b):
    return tuple(sorted((a,b),key=ORDER.__getitem__))


def window(end, pos, width, offset):
    chromosome, _, side = end
    assert side in ('L','R') and 0<=offset<width and width>0
    retained=pos-int(side=='L'); assert retained>=0
    return chromosome,(retained-offset)//width*width+offset


def neighborhoods(events,width,offset=0):
    """One undirected edge per frozen ID, no artificial reference or consecutive-bin edges.
    Keep loops and parallel edges. Assign representatives; separately measure ambiguity across coupled shifts.
    """
    parent={}; incident=defaultdict(set);neighbors=defaultdict(set);pair_counts=Counter();ends={};sensitive=0
    def root(v):
        while parent[v]!=v:
            parent[v]=parent[parent[v]];v=parent[v]
        return v
    for ev in events:
        a,b=ev['ends'];eid=ev['id'];assert eid not in ends
        def bins(p,q):return tuple(sorted((window(a,p,width,offset),window(b,q,width,offset))))
        u,v=bins(a[1],b[1]);ends[eid]=(u,v);pair_counts[u,v]+=1
        sensitive+=any(bins(p,q)!=(u,v) for p,q in ev['coupled'])
        for l,r in ((u,v),(v,u)):
            incident[l].add(eid);parent.setdefault(l,l)
            if l!=r:neighbors[l].add(r)
        ur,vr=root(u),root(v)
        if ur!=vr:parent[vr]=ur
    components=defaultdict(list)
    for e in events:components[root(ends[e['id']][0])].append(e)
    # Stable component display IDs only within this exact map.
    groups=sorted(components.values(),key=lambda g:(-len(g),min(e['id'] for e in g)))
    pieces=[];membership={}
    for i,group in enumerate(groups,1):
        for e in group:membership[e['id']]=i
        pairs={ends[e['id']] for e in group};vertices={u for z in pairs for u in z};chroms=sorted({u[0] for u in vertices},key=ORDER.__getitem__)
        pieces.append(dict(component=i,models=len(group),window_pairs=len(pairs),windows=len(vertices),chromosomes=chroms,trans_models=sum(e['signature']=='trans' for e in group),touch_tumour_depth_peak=sum(e['peak'] for e in group),with_recurrent_RNA_link=sum(bool(e['rna']) for e in group)))
    assert sum(c['models'] for c in pieces)==len(events)==sum(pair_counts.values())==len(ends) and sum(c['windows'] for c in pieces)==len(incident)
    hot=[]
    for v in sorted(incident,key=lambda x:(-len(incident[x]),ORDER[x[0]],x[1]))[:10]:
        hot.append(dict(chromosome=v[0],start0=max(0,v[1]),end0_exclusive=v[1]+width,incident_models=len(incident[v]),different_other_windows=len(neighbors[v])))
    stats=dict(width_bp=width,origin_offset_bp=offset,models=len(events),occupied_windows=len(incident),distinct_window_pairs=len(pair_counts),within_one_window=sum(cnt for (u,v),cnt in pair_counts.items() if u==v),components=len(pieces),one_model_components=sum(c['models']==1 for c in pieces),largest_component_models=max((c['models'] for c in pieces),default=0),largest_component_windows=pieces[0]['windows'] if pieces else 0,largest_component_chromosomes=pieces[0]['chromosomes'] if pieces else [],multiple_models_same_window_pair=sum(cnt for cnt in pair_counts.values() if cnt>1),models_with_bin_pair_dependent_on_coupled_cut=sensitive)
    return stats,pieces,hot,membership


def describe(events):
    assert len({e['id'] for e in events})==len(events)
    def counts(es):
        return dict(models=len(es),paired_supported=sum(e['tier']=='paired_DNA_supported' for e in es),trans=sum(e['signature']=='trans' for e in es),flips=sum(e['signature']=='cis_flip' for e in es),backtracks=sum(e['signature']=='cis_backtrack' for e in es),skips=sum(e['signature']=='cis_skip' for e in es),at_least_one_projectable_pair=sum(e['projectable']>0 for e in es),with_recurrent_physical_RNA=sum(bool(e['rna']) for e in es),distinct_recurrent_RNA_models=len({r for e in es for r in e['rna']}),with_recurrent_RNA_and_diverse_short_in_multiple_libs=sum(bool(e['rna_div']) for e in es))
    sub={k:counts(es) for k,es in (('all',events),('touch_narrow_tumour_peak',[e for e in events if e['peak']]),('not_flagged_at_either_end',[e for e in events if not e['peak']]),('touch_known_chr18_peak_overlapping_subset',[e for e in events if e['peak18']]))};by=defaultdict(list)
    for e in events:by[chrpair(e['ends'][0][0],e['ends'][1][0])].append(e)
    chrom=[dict(chr1=a,chr2=b,**counts(by[a,b]),touch_peak=sum(e['peak'] for e in by[a,b])) for a,b in combinations_with_replacement(CHROM,2)];assert len(chrom)==300 and sum(r['models'] for r in chrom)==len(events)
    maps=[];best=None
    for name,es in [('all',events),('not_flagged_at_either_end',[e for e in events if not e['peak']])]:
        for w in (1,1000,10000,100000):
            for offset in sorted({0,w//2}):
                s,p,h,m=neighborhoods(es,w,offset);maps.append(dict(subset=name,**s))
                if name=='all' and w==10000 and offset==0:best=(p,h,m)
    pieces,hot,m=best
    return {'subsets':sub,'chromosome_pairs':chrom,'scales':maps,'top_10kb_components':pieces[:10],'top_10kb_windows':hot,'scope':'GRCh38 retained-base bins, strand ignored for proximity only. Fixed bins with 0 or half-width offset; coupled-shift sensitivity measured separately. An edge is a local model, including loops and parallel edges. Window connectivity is not phase, distance along a derivative chromosome, timing, or an estimate of the number of independent SVs.'},m


def heatmap(stats):
    data={(r['chr1'],r['chr2']):r for r in stats['chromosome_pairs']};result=['<!doctype html><html lang="en"><meta charset="utf-8"><title>Where DNA junctions meet</title><style>body{font:16px system-ui;margin:2em;color:#172631}table{border-collapse:collapse}th,td{text-align:center;min-width:2.1em;padding:.22em;border:1px solid #bdc9cc}summary{cursor:pointer;font-weight:bold}.wrap{overflow-x:auto}p{max-width:80ch}</style><main><h1>Where DNA junctions meet</h1><p>Each number is a count of supported local junction models in one April tumour/blood comparison. The diagonal is within-chromosome; the upper triangle is between chromosomes. A dark cell is not copy number or a mechanism. Both panels use the same logarithmic colour scale; counts are printed.</p>']
    maxval=max(r['models'] for r in data.values());
    for col,label in [('all','All supported models'),('without','Excluding models touching a flagged narrow tumour-depth peak (sensitivity view, not a new tier)')]:
        result.append('<details open><summary>'+escape(label)+'</summary><div class="wrap"><table><caption>'+escape(label)+'</caption><tr><th>chr</th>'+''.join('<th scope="col">'+c[3:]+'</th>' for c in CHROM)+'</tr>')
        for i,a in enumerate(CHROM):
            result.append('<tr><th scope="row">'+a[3:]+'</th>')
            for j,b in enumerate(CHROM):
                if j<i:result.append('<td aria-label="shown above"></td>');continue
                r=data[a,b];v=r['models'] if col=='all' else r['models']-r['touch_peak'];k=log1p(v)/log1p(maxval);shade=round(98-65*k);result.append(f'<td title="{a} / {b}: {v}" style="background:hsl(193 49% {shade}%);color:{"white" if shade<47 else "#172631"}">{v}</td>')
            result.append('</tr>')
        result.append('</table></div></details>')
    result.append('<h2>What changes when nearby ends are grouped?</h2><p>Windows are linked only by observed local models, not by adjacent reference sequence. Changing a window boundary can split or combine a group. These are counts of coordinate groups, not reconstructed chromosomes.</p><table><tr><th>Models</th><th>Window bp</th><th>Offset bp</th><th>Distinct window pairs</th><th>Groups</th><th>Largest group (models)</th></tr>')
    for s in stats['scales']:result.append('<tr>'+''.join('<td>'+escape(str(s[k]))+'</td>' for k in ('subset','width_bp','origin_offset_bp','distinct_window_pairs','components','largest_component_models'))+'</tr>')
    return ''.join(result)+'</table></main></html>\n'
