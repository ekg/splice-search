#!/usr/bin/env python3
"""Apply the same clinical-nonclaiming specificity + T/N evidence checks across the full strict split census.
No top-N, RNA, gene, or class shortlist. Shared/N-only inventories are never published.
"""
import collections, gzip, hashlib, json, os, shutil, subprocess as sp, tempfile
from pathlib import Path
from preflight import H,J,O,R,W,put,st,pilot
from scan_all import lock
import refine,geometry as geom,check_candidates as ck
D=Path(__file__).resolve().parent;GROUP=32

def canon(s):return min(s,refine.rc(s))
def wordsets(f,k):
    join=[refine.junction_word(f,k,w) for w in (22,33)];fl=[ck.flank(f,k[i],i==0,40) for i in (0,1)];return join,fl

def literal(binary,fa,f,patterns,d):
    words=sorted({canon(w) for w in patterns});assert words;src=d/'query.private';cnt=d/'numbers.tsv';lengths=d/'lengths.tsv';src.write_text(''.join(w+'\n' for w in words));sp.run([binary,src,fa,cnt,lengths],check=True);m=[x.split('\t') for x in lengths.read_text().splitlines()];assert [(c,int(L)) for c,L in m]==[(c,v[0]) for c,v in f.d.items()];out={w:{} for w in words}
    for line in cnt.read_text().splitlines():
        i,axis,n=line.split('\t');w=words[int(i)];assert axis not in out[w] and int(n)>0;out[w][axis]=int(n)
    return out

def panel_tool(d):
    src=D/'literal_panel.cpp';key=st.sha(src);td=R/'tools/dna-census-v1'/('literal-'+key[:20]);td.mkdir(parents=True,exist_ok=True);td.chmod(0o755);binary=td/'literal-panel';build=td/'build.json'
    if build.exists():assert J(build)['source']==key and J(build)['binary']==st.sha(binary)
    else:
        tmp=d/'test-build';sp.run(['g++','-std=c++17','-O3','-Wall','-Wextra',src,'-o',tmp],check=True);shutil.copy2(tmp,binary);binary.chmod(0o755);put(build,{'source':key,'binary':st.sha(binary)},0o644)
    fixture=d/'literal-fixture';fixture.mkdir();fa=fixture/'synthetic.fa';fa.write_text('>GRCh38#0#chr1\nAAAAACGTACGTNNAC\n>GRCh38#0#chr2\nGTTTTTACGCGT\n>other#1#chrA\nNNNACGTNN\nAAAA\n');sp.run(['samtools','faidx',fa],check=True);f=refine.Fasta(fa);words=['AAA','AAAA','CGCG','ACGT','ACG','CGT','TAA','GTT','GGGG','TTTTT'];a=literal(binary,fa,f,words,fixture);b=ck.literal_counts(f,set(words),block=3);assert all(a[canon(w)]==dict(b[w]) for w in words);return binary

def check_union(g):
    n=g['HQ_SA_split_templates']+g['two_observed_mates_supporting_geometry']+g['HQ_primary_Q20_join_templates']-g['SA_and_pair']-g['SA_and_exact']-g['pair_and_exact']+g['all_three'];assert n==g['local_union_unique_templates'] and 0<=g['graph_and_SA']<=min(g['HQ_SA_split_templates'],g['graph_split_discovery_templates'])

def classify(ref,q,gg,pair_testable):
    flags={'placed_GRCh38_flanks':all(x.get('GRCh38#0',0)==1 for x in ref['flanks']),'no_four_set_join':not any(ref['join']),'normal_min20_each':all(v['width']==20 and v['min']>=20 for v in q['N']['depth_20bp_by_end']),'no_local_PBMC_evidence':gg['N']['local_union_unique_templates']==0 and not any(q['N']['q20_exact_templates']),'tumour_word_multiple_starts_sequences':min(q['T'][c][0] for c in ('q20_exact_templates','distinct_starts','distinct_mate_sequences'))>=2,'tumour_HQ_splits_intersect_graph':gg['T']['HQ_SA_split_templates']>=2 and gg['T']['graph_and_SA']>=1,'two_actual_pairs':gg['T']['two_observed_mates_supporting_geometry']>=2,'pair_testable_by_frozen_rule':pair_testable};base=all(v for k,v in flags.items() if k not in ('two_actual_pairs','pair_testable_by_frozen_rule'))
    if base and pair_testable and flags['two_actual_pairs']:tier='paired_DNA_supported'
    elif base and not pair_testable:tier='split_supported_pair_geometry_not_testable'
    elif not flags['placed_GRCh38_flanks'] or not flags['no_four_set_join']:tier='ambiguous_or_ordinary_reference'
    elif not flags['no_local_PBMC_evidence']:tier='local_PBMC_support'
    elif not flags['normal_min20_each']:tier='limited_normal_opportunity'
    else:tier='unresolved_graph_nomination'
    return tier,flags

def main():
    os.umask(0o077);assert __debug__ and st.gate() and len(os.sched_getaffinity(0))<=8 and not os.getenv('IMPG_PANEL_LEGACY_V1_OK');inp=H/'joint-v1';agg=J(O/'joint-background.json');assert agg==J(inp/'aggregate.json') and agg['positive_control_passed'],'HOLD whole-genome control';rec=J(inp/'receipt.json');assert all(st.sha(inp/k)==v for k,v in rec['hashes'].items());out=H/'audit-all';out.mkdir(mode=0o700,exist_ok=True);guard=lock(out/'audit-owner.lock');d=Path(tempfile.mkdtemp(prefix='audit-session-',dir=out));bin=panel_tool(d);fa=W/'inputs/paths.fa';f=refine.Fasta(fa);bams={r:st.sources(r)[0] for r in 'TN'};comp=st.PUBLIC/'public-gencode37/comp.gz';assert st.sha(comp)=='ad58c411b78a113aba68509cf4cba569815d17617dc902d768c0f3283be2e9ad';
    bound=J(H/'sources.json');assert all([b.stat().st_size,b.stat().st_mtime_ns]==bound[r]['bam_stat'] for r,b in bams.items())
    with gzip.open(comp,'rt') as stream:labels=ck.transcript_labels(stream)
    rows={};patterns=set()
    with (inp/'recurrent-split.jsonl').open() as stream:
        for line in stream:
            z=json.loads(line);s=z['support'];assert s['T']['names']>=3 and s['T']['seqs']>=2 and s['T']['starts']>=2
            if not z['primary'] or z['normal_seen']:continue
            k=z['key'];eid=z['id'];assert not s['N']['names'] and pilot.event_id(k)==eid and eid not in rows;w,fl=wordsets(f,k);valid=not any(set(p)-set('ACGT') for p in w+fl);rows[eid]=(z,w,fl,valid)
            if valid:patterns.update(w+fl)
    assert len(rows)==agg['joint_counts'].get('S:recurrent_T_T_only:primary_True',0);ctrl={z['id'] for z in agg['positive_control']}&set(rows);assert ctrl,'HOLD recovered control did not meet recurrent tumour/no-normal full-audit gate';order=sorted(rows,key=lambda e:(e not in ctrl,e));cfg={'joint_sha256':st.sha(inp/'receipt.json'),'order_sha256':hashlib.sha256(('\n'.join(order)+'\n').encode()).hexdigest(),'events':len(order),'code_sha256':{p.name:st.sha(p) for p in (Path(__file__),D/'literal_panel.cpp',Path(ck.__file__),Path(geom.__file__),Path(geom.sv.__file__),Path(refine.__file__))},'literal_binary_sha256':st.sha(bin),'genes':st.sha(comp),'rule':'all primary, template/sequence/start recurrent graph splits with zero whole-library graph normal; retain N-supported and nonprimary separately in joint background; four assemblies, both local BAMs; same sequenced material','checkpoint_events':GROUP};put(O/'audit-configuration.json',cfg,0o644);bind=st.sha(O/'audit-configuration.json');lc=out/'panel'
    if lc.exists():
        pr=J(lc/'receipt.json');assert pr['bind']==bind and pr['counts_sha256']==st.sha(lc/'counts.json');lit=J(lc/'counts.json')
    else:
        work=Path(tempfile.mkdtemp(prefix='panel-part-',dir=out));lit=literal(bin,fa,f,patterns,work);put(work/'counts.json',lit,0o600);put(work/'receipt.json',{'bind':bind,'counts_sha256':st.sha(work/'counts.json')},0o600);work.rename(lc)
    assert set(lit)=={canon(w) for w in patterns};names=collections.defaultdict(set)
    with (inp/'qualified-graph-names.tsv').open() as stream:
        for line in stream:
            eid,name=line.rstrip('\n').split('\t');assert eid in rows;names[eid].add(name)
    assert all(len(names[e])==v[0]['support']['T']['names'] for e,v in rows.items());print(f'GENOME ALL-SPLIT AUDIT {len(order)} candidates frozen; full four-assembly word positions checked',flush=True);tot=collections.Counter();classes=collections.Counter();sealed={};pubrows=[]
    for lo in range(0,len(order),GROUP):
        subset=order[lo:lo+GROUP];unit=out/f'group-{lo//GROUP:06d}.json';report=[]
        if unit.exists():
            rr=J(unit);assert rr['bind']==bind and rr['ids']==subset and rr['rows_sha256']==hashlib.sha256(json.dumps(rr['rows'],sort_keys=True,separators=(',',':')).encode()).hexdigest();report=rr['rows']
        else:
            for eid in subset:
                v,w,fl,valid=rows[eid];a,b,ins=v['key'];k=(tuple(a),tuple(b),ins);raw=ck.annotated({'end1':a,'end2':b},labels);row={'id':eid,'end1':a,'end2':b,'genes1':raw['genes1'],'genes2':raw['genes2'],'sense_compatible_pairs':raw['orientation_compatible_5prime_3prime_gene_pairs'],'class':v['support']['T']['classes'],'insert_nt':len(ins),'graph_T':v['support']['T'],'graph_N':v['support']['N']}
                if not valid:row['tier']='not_assessable_flank_N_or_path_edge'
                else:
                    refs={'join':[lit[canon(p)] for p in w],'flanks':[lit[canon(p)] for p in fl]};row['literal_counts']=refs
                    try:q={r:ck.exact_hits(bam,k,w,f) for r,bam in bams.items()};g={r:geom.check_bam(bam,k,names[eid] if r=='T' else set(),f) for r,bam in bams.items()}
                    except st.ContigBindingError:row['tier']='not_assessable_BAM_axis'
                    else:
                        # Methods use different MQ gates AND recruitment widths (1100 vs 1000 bp); do not infer set inclusion across those windows.
                        for r in 'TN':check_union(g[r])
                        if eid in ctrl:assert (g['T']['HQ_SA_split_templates'],g['T']['two_observed_mates_supporting_geometry'],g['T']['local_union_unique_templates'],g['N']['local_union_unique_templates'])==(16,12,19,0),'HOLD: aligned FGFR3–TACC3 control no longer reproduces'
                        row['local_Q20']=q;row['alignment_geometry']=g;row['tier'],row['checks']=classify(refs,q,g,a[0]!=b[0] or abs(a[1]-b[1])>=2000)
                report.append(row)
            digest=hashlib.sha256(json.dumps(report,sort_keys=True,separators=(',',':')).encode()).hexdigest();put(unit,{'bind':bind,'ids':subset,'rows_sha256':digest,'rows':report},0o600)
        assert [r['id'] for r in report]==subset;sealed[unit.name]=st.sha(unit)
        for row in report:
            tot[row['tier']]+=1
            if row['tier'] in ('paired_DNA_supported','split_supported_pair_geometry_not_testable'):
                classes['/'.join(row['class'])+':'+row['tier']]+=1;pubrows.append(row)
        if not lo or lo%(GROUP*10)==0:print(f'GENOME ALL-SPLIT AUDIT sealed {min(lo+GROUP,len(order))}/{len(order)} events',flush=True)
    assert sum(tot.values())==len(order);put(out/'complete.json',{'config':bind,'groups':sealed},0o600);put(O/'audited-genome.json',{'configuration':bind,'private_audit_receipt_sha256':st.sha(out/'complete.json'),'strict_split_candidates':len(order),'tier_counts':tot,'supported_by_class':classes,'supported_events':pubrows,'scope':'whole original T/N paired FASTQs, strict primary-axis splits; all events passing recurrence and exact-normal-zero audited. Split/pair/word intersections on same WGS, not independent specimens. Pair cells, unplaced models, aligner-only leads and shared evidence not counted as supported joins here. One adjacency need not be one SV.'},0o644);print('GENOME ALL-ELIGIBLE SPLIT CENSUS AUDIT COMPLETE: ready for fresh aggregate review',flush=True);guard.close()
if __name__=='__main__':main()
