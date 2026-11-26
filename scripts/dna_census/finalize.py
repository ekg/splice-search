#!/usr/bin/env python3
"""Verify every final audit group and export aggregate per-junction evidence, without sequences or normal-variant inventory."""
import collections, csv, hashlib, io, json, os
from pathlib import Path
from preflight import H,J,O,put,st
import audit_all, nomination_summary as nom

SUPPORTED=('paired_DNA_supported','split_supported_pair_geometry_not_testable')

def write_text(path,text):
    if path.exists():
        assert path.read_text()==text,'refusing to replace differing aggregate';return
    tmp=path.with_suffix(path.suffix+'.part');tmp.write_text(text);tmp.chmod(0o644);tmp.rename(path)

def checked_tier(row):
    q=row.get('local_Q20');g=row.get('alignment_geometry')
    if q is None:
        assert g is None and row['tier'] in ('not_assessable_flank_N_or_path_edge','not_assessable_BAM_axis');return row['tier'],{}
    p=row['literal_counts'];a,b=row['end1'],row['end2'];test=a[0]!=b[0] or abs(a[1]-b[1])>=2000
    for r in 'TN':
        audit_all.check_union(g[r]);assert g[r]['graph_split_discovery_templates']==row['graph_'+r]['names'];assert len(q[r]['depth_20bp_by_end'])==2
    assert row['graph_T']['names']>=3 and min(row['graph_T']['seqs'],row['graph_T']['starts'])>=2 and row['graph_N']['names']==0
    # Independently test the conjunction and the first-failure policy, including not-applicable mate geometry.
    flank=all(x.get('GRCh38#0',0)==1 for x in p['flanks']);absent=all(not x for x in p['join']);normal=not (g['N']['local_union_unique_templates'] or any(q['N']['q20_exact_templates']));depth=all(x['width']==20 and x['min']>=20 for x in q['N']['depth_20bp_by_end']);word=all(q['T'][k][0]>=2 for k in ('q20_exact_templates','distinct_mate_sequences','distinct_starts'));spl=g['T']['HQ_SA_split_templates']>=2 and g['T']['graph_and_SA']>=1;actual=g['T']['two_observed_mates_supporting_geometry']>=2
    if not flank or not absent:tier='ambiguous_or_ordinary_reference'
    elif not normal:tier='local_PBMC_support'
    elif not depth:tier='limited_normal_opportunity'
    elif not word or not spl:tier='unresolved_graph_nomination'
    elif not test:tier=SUPPORTED[1]
    elif actual:tier=SUPPORTED[0]
    else:tier='unresolved_graph_nomination'
    assert tier==row['tier'];return tier,dict(nonunique_40nt_reporting_reference_flank=not flank,any_reference_panel_junction_word=not absent,any_local_PBMC_evidence=not normal,insufficient_two_window_PBMC_depth=not depth,insufficient_tumour_word_diversity=not word,insufficient_tumour_split_or_intersection=not spl,testable_but_insufficient_tumour_pairs=test and not actual)

def tsv(rows):
    cols='id tier signature end1_chr end1_cut0 end1_retained end2_chr end2_cut0 end2_retained intervening_bp equivalent_cut_counts genes1 genes2 sense_compatible_distinct_gene_pairs graph_templates_T graph_mate_sequences_T graph_start_proxies_T graph_templates_N HQ_split_T HQ_split_start_proxies_T HQ_geometry_pairs_T HQ_exact_word_T split_and_pair_T split_and_exact_T pair_and_exact_T all_three_T distinct_local_union_T graph_and_HQ_split_T graph_and_local_union_T Q20_short_word_all_MQ_T Q20_long_word_all_MQ_T Q20_short_word_distinct_starts_T Q20_short_word_distinct_sequences_T HQ_split_N HQ_geometry_pairs_N HQ_exact_word_N distinct_local_union_N Q20_short_word_all_MQ_N Q20_long_word_all_MQ_N PBMC_min_depth_end1 PBMC_min_depth_end2 tumour_min_depth_end1 tumour_min_depth_end2'.split();out=io.StringIO();w=csv.writer(out,delimiter='\t',lineterminator='\n');w.writerow(cols)
    for v in sorted(rows,key=lambda x:(SUPPORTED.index(x['tier']),x['class'],x['id'])):
        t,n=(v['alignment_geometry'][r] for r in 'TN');qt,qn=(v['local_Q20'][r] for r in 'TN');a,b=v['end1'],v['end2'];end=lambda x:[x[0].split('#',2)[2],x[1],x[2]];graph=v['graph_T'];vs=[v['id'],v['tier'],','.join(v['class']),*end(a),*end(b),v['insert_nt'],','.join(map(str,graph['reps'])),','.join(v['genes1']) or '.',','.join(v['genes2']) or '.',','.join('>'.join(x) for x in v['sense_compatible_pairs']) or '.',graph['names'],graph['seqs'],graph['starts'],v['graph_N']['names'],t['HQ_SA_split_templates'],t['SA_unique_start_proxies'],t['two_observed_mates_supporting_geometry'],t['HQ_primary_Q20_join_templates'],t['SA_and_pair'],t['SA_and_exact'],t['pair_and_exact'],t['all_three'],t['local_union_unique_templates'],t['graph_and_SA'],t['graph_and_local_union'],*qt['q20_exact_templates'],qt['distinct_starts'][0],qt['distinct_mate_sequences'][0],n['HQ_SA_split_templates'],n['two_observed_mates_supporting_geometry'],n['HQ_primary_Q20_join_templates'],n['local_union_unique_templates'],*qn['q20_exact_templates'],*(d['min'] for q in (qn,qt) for d in q['depth_20bp_by_end'])];assert len(vs)==len(cols);w.writerow(vs)
    return out.getvalue()

def main():
    os.umask(0o077);assert __debug__ and st.gate();d=H/'audit-all';final=J(O/'audited-genome.json');cfg=J(O/'audit-configuration.json');bind=st.sha(O/'audit-configuration.json');rec=J(d/'complete.json');assert st.sha(d/'complete.json')==final['private_audit_receipt_sha256'] and final['configuration']==rec['config']==bind and cfg['joint_sha256']==st.sha(H/'joint-v1/receipt.json');nomination=J(O/'nomination-summary.json');assert nomination['sources_sha256']['audit_config']==bind;frozen=J(O/'joint-background.json');assert frozen['positive_control_passed'];ctrl={v['id'] for v in frozen['positive_control']};prior=frozen['pilot_recovered_after_unrestricted_nominations'];order=[];support=[];counts=collections.Counter();reason=collections.Counter();bysig=collections.defaultdict(collections.Counter);genes=collections.defaultdict(collections.Counter);spatial=collections.defaultdict(collections.Counter);primary=collections.Counter();old=collections.defaultdict(collections.Counter);coord=set();chromosomes=set();seen=set();required_batches=(cfg['events']+cfg['checkpoint_events']-1)//cfg['checkpoint_events'];assert set(rec['groups'])=={f'group-{i:06d}.json' for i in range(required_batches)} and set(rec['groups'])=={p.name for p in d.glob('group-*.json')}
    for name,sha in sorted(rec['groups'].items()):
        p=d/name;assert st.sha(p)==sha;z=J(p);assert z['bind']==bind and [r['id'] for r in z['rows']]==z['ids'] and z['rows_sha256']==hashlib.sha256(json.dumps(z['rows'],sort_keys=True,separators=(',',':')).encode()).hexdigest()
        for r in z['rows']:
            eid=r['id'];assert eid not in seen;seen.add(eid);order.append(eid);tier,flags=checked_tier(r);counts[tier]+=1;reason.update(k for k,v in flags.items() if v);cls,=r['class'];bysig[cls][tier]+=1
            if eid in prior:old[prior[eid]['prior_pilot_tier']][tier]+=1
            if tier not in SUPPORTED:continue
            support.append(r);ctx=nom.context(dict(genes1=r['genes1'],genes2=r['genes2'],orientation_compatible_5prime_3prime_gene_pairs=r['sense_compatible_pairs']));genes[tier][ctx]+=1;a,b=r['end1'],r['end2'];coord.add((tuple(a),tuple(b)));cn=[v[0].split('#',2)[2] for v in (a,b)];chromosomes.update(cn);spatial[tier][' / '.join(cn)]+=1;primary.update(set(cn))
    assert len(order)==final['strict_split_candidates']==cfg['events']==nomination['strict_primary_axis_exact_splits'] and order==sorted(order,key=lambda x:(x not in ctrl,x)) and hashlib.sha256(('\n'.join(order)+'\n').encode()).hexdigest()==cfg['order_sha256'];assert counts==final['tier_counts'] and support==final['supported_events'];assert {k+':'+t:n for k,v in bysig.items() for t,n in v.items() if t in SUPPORTED}==final['supported_by_class'];assert len(ctrl)==1 and ctrl<={r['id'] for r in support if r['tier']==SUPPORTED[0]};missing_pilot=set(prior)-seen;assert all(prior[e]['whole_graph']['N']['names']>0 for e in missing_pilot)
    text=tsv(support);write_text(O/'supported-junctions.tsv',text);output={'case_scope':'One whole-library matched tumour/PBMC WGS pair; high-specificity, short-read, primary-axis junction census. Not all SVs, not reconstructed derivative chromosomes or independent somatic validation.', 'source_sha256':{'audited_genome':st.sha(O/'audited-genome.json'),'configuration':bind,'final_private_seal':st.sha(d/'complete.json'),'joint_reduction':st.sha(O/'joint-background.json'),'supported_tsv':st.sha(O/'supported-junctions.tsv'),'exporter':st.sha(__file__)},'verified_audit_groups':required_batches,'strict_nominees':len(order),'mutually_exclusive_primary_tiers':counts,'overlapping_failure_flags_not_additive':reason,'signature_by_tier':dict(bysig),'gene_context_by_supported_tier':dict(genes),'primary_chromosomes_with_supported_ends':len(chromosomes),'supported_distinct_oriented_cut_pairs_ignoring_intervening_bases':len(coord),'supported_models_incident_to_each_chromosome_not_additive':primary,'chromosome_pairs_by_supported_tier':dict(spatial),'prior_noncontrol_pilot_tiers_vs_current':dict(old),'previous_pilot_not_in_strict_audit_due_to_whole_PBMC':len(missing_pilot),'supported_outside_control_and_previous_28':sum(r['id'] not in ctrl and r['id'] not in prior for r in support),'coordinates':'GRCh38 0-based interbase retained L (lower) or R (higher) side, canonical order not RNA direction. T/N counts are distinct templates within each evidence set. HQ split/pair/exact union excludes double counting; do not add graph counts or aggregate templates across models.'};put(O/'final-support-summary.json',output,0o644);print('GENOME AUDIT VERIFIED AND EXPORTED',len(order),'audited,',len(support),'supported rows in two strata',flush=True)

if __name__=='__main__':main()
