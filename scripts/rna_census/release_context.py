#!/usr/bin/env python3
"""Final RNA evidence handoff: two aggregate TSVs, separately bound private ranking views.
Read sealed results and verify review provenance. Never export sequences, cut coordinates, or record IDs.
"""
from collections import Counter
import csv
import gzip
import os
from pathlib import Path
import tempfile
from heldout_inputs import H,O,j,put,sha,unit

HERE=Path(__file__).resolve().parent
LIBS=('BG_F4','BG_F1','BG_F2','BG_F3','BG_L1','BG_L2','PER_S10','PER_S11')
SOURCES=('short-unfiltered-configuration','short-unfiltered-summary','full-RNA-surveys-closed','full-short-RNA-series',
         'post-RNA-DNA-configuration','post-RNA-DNA-context','RNA-DNA-joint-witness-audit')
REVIEW='99cee9ecee8e8217c1e41aef9f00a615935533f3532c51ef6ed049d548368f35'
SUPPORT={'paired_DNA_supported','split_supported_pair_geometry_not_testable'}


def readtab(p):
    with (gzip.open if p.suffix=='.gz' else open)(p,'rt') as f:yield from csv.DictReader(f,delimiter='\t')


def write_rows(p,rows):
    with p.open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)


def copy_aggregate(source,out):
    data=source.read_bytes()
    if out.exists():assert out.read_bytes()==data;return
    fd,partial=tempfile.mkstemp(dir=out.parent)
    with os.fdopen(fd,'wb') as f:f.write(data);f.flush();os.fsync(f.fileno())
    os.chmod(partial,0o644);os.replace(partial,out)


def prepare(d,s):
    survey=s['short-unfiltered-summary'];closed=s['full-RNA-surveys-closed'];ser=s['full-short-RNA-series'];joint=s['post-RNA-DNA-context'];audit=s['RNA-DNA-joint-witness-audit'];libs=list(LIBS);assert libs==ser['library_order']==[r['library'] for r in survey['per_library']]
    for k,h in closed['receipts'].items():assert sha(O/(k+'.json'))==h
    code=ser['configuration'];assert code['surveys_closed']==sha(O/'full-RNA-surveys-closed.json') and code['code']==sha(HERE/'short_series.py')
    assert survey['configuration']==sha(O/'short-unfiltered-configuration.json') and joint['binding']==sha(O/'post-RNA-DNA-configuration.json') and audit['configuration']=={'method':sha(HERE/'check_joint_context.py'),'joint':sha(O/'post-RNA-DNA-context.json'),'series':sha(O/'full-short-RNA-series.json')}
    assert s['post-RNA-DNA-configuration']['surveys_closed']==code['surveys_closed'];reports=[];total=Counter()
    for lib,z in zip(libs,survey['per_library'],strict=True):
        p=O/('short-library-check-'+lib+'.json');a=j(p);assert z==j(H/'short-unfiltered-v1'/lib/'complete.json') and a['library_complete_sha256']==sha(H/'short-unfiltered-v1'/lib/'complete.json');assert code['per_library_checks'][lib]==sha(p) and a['checker']==sha(HERE/'check_short_library.py') and a['model_status']==z['model_specific_by_status'] and a['family_status']==z['families_by_status'];x=a['models_by_long_class_including_overlapping_subsets']['recurrent_physical_split'];cc=a['known_control'];assert cc['archived_strict_IDs_and_pair_proxies_identical'] and cc['state']==z['archived_control_state'] and cc['strict_Q20_fragments']==z['archived_strict_control'];assert x['assessed']==5274
        f,m=a['family_status'],a['model_status'];pcount=lambda v:v.get('one_pair_sequence',0)+v.get('two_distinct_pair_sequences',0)
        reports.append({'library':lib,'lanes':a['lanes'],'original_pairs':a['original_pairs'],'usable_pairs':a['usable_pairs'],'compressed_inputs_with_publisher_MD5':a['publisher_MD5_checked_inputs'],'exact_families':pcount(f),'exact_shared_families':pcount(a['family_status_shared_subset']),'model_specific_positive':pcount(m),'model_specific_two_distinct_pair_sequences':m.get('two_distinct_pair_sequences',0),'recurrent_physical_specific_positive':x['with_exact_fragment'],'recurrent_physical_two_distinct_pair_sequences':x['with_two_or_more_distinct_pair_sequences'],'model_zero_weaker_flank_below_10':m.get('zero_low_flank_opportunity',0),'model_zero_both_flanks_sampled':m.get('zero_with_both_flanks_sampled',0),'model_zero_no_length_opportunity':m.get('unmeasurable_read_length',0),'control_strict_Q20_fragments':cc['strict_Q20_fragments'],'control_strict_distinct_pair_sequences':cc['strict_distinct_pair_sequences'],'control_strict_state':cc['state'],'control_71nt_shared_family_fragments':cc['blind_short_family_exact_Q20_fragments'],'control_71nt_distinct_pair_sequences':cc['short_family_distinct_pair_sequences'],'control_strict_and_71nt_same_fragments':cc['short_family_and_archived_strict']})
        total.update({k:reports[-1][k] for k in ('lanes','original_pairs','usable_pairs','compressed_inputs_with_publisher_MD5')})
    assert (total['lanes'],total['original_pairs'],total['usable_pairs'],total['compressed_inputs_with_publisher_MD5'])==(21,survey['input_pairs'],survey['usable_pairs'],20);write_rows(d/'short-library-summary.tsv',reports)
    root=H/'RNA-DNA-joint-witness-audit-v1';idx=H/'full-short-RNA-series-v1';p=root/'links-with-long-and-short-evidence.tsv.gz';m=idx/'model-by-library.tsv.gz';assert sha(root/'seal.json')==audit['private_seal'] and sha(p)==j(root/'seal.json')['files'][p.name] and sha(m)==ser['matrix_hashes'][m.name] and sha(idx/'seal.json')==ser['seal'];links={}
    for row in readtab(p):
        if row['RNA_disposition']=='recurrent_physical_split' and (row['same_cuts_and_insert']=='1' or row['transcript_span']=='1'):
            # More than one link is permitted; it is one RNA model, not additional expression.
            links.setdefault(row['RNA'],[]).append(row)
    ranked=[]
    for row in readtab(m):
        for link in links.get(row['id'],()):
            assert row['RNA_evidence']==link['RNA_disposition'] and row['n_libs_diverse']==link['diverse_model_specific_short_libraries'];ranked.append({**link,'N_split_ZMW':row['N_split_ZMW'],'N_exact_ZMW':row['N_exact_ZMW'],'N_walk_ZMW':row['N_walk_ZMW'],'distinct_screened_full_length_sequences':row['distinct_screened_full_length_sequences'],**{k:row[k] for lib in libs for k in (lib+'_Q20_fragments',lib+'_distinct_pair_sequences',lib+'_status')}})
    # These enriched views are kept private, not in the aggregate file-copy allowlist below.
    assert ranked and {r['RNA'] for r in ranked}==links.keys();ranked.sort(key=lambda r:(r['original_tier'],r['geometry'],-int(r['diverse_model_specific_short_libraries']),-int(r['N_split_ZMW']),r['RNA'],r['DNA']));write_rows(d/'private-linked-recurrent.tsv',ranked)
    rows=[];g=audit['groups_with_nonexclusive_witness_classes'];groups=('supported_recurrent_physical_split','supported_recurrent_physical_any_specific_short','supported_recurrent_physical_multiple_specific_short','supported_recurrent_physical_diverse_short_in_multiple_libraries','supported_recurrent_physical_matched_April_specific_short','other_recurrent_physical_split');classes={'any':None,'direct':'same_cuts_and_insert','same_observed_word':'matched_DNA_word','span_without_direct':'transcript_span','both_exon_edges':'both_exon_boundaries'}
    for group in groups:
        eligible=[]
        for r in ranked:
            if (r['original_tier'] in SUPPORT)!=group.startswith('supported_'):continue
            if group.endswith('_any_specific_short') and int(r['any_model_specific_short_libraries'])<1:continue
            if group.endswith('_multiple_specific_short') and int(r['any_model_specific_short_libraries'])<2:continue
            if group.endswith('_diverse_short_in_multiple_libraries') and int(r['diverse_model_specific_short_libraries'])<2:continue
            if group.endswith('_matched_April_specific_short') and int(r['fragment_evidence_in_April'])<1:continue
            eligible.append(r)
        for role,col in classes.items():
            hit=[r for r in eligible if (col is None or r[col]=='1') and (role!='span_without_direct' or r['same_cuts_and_insert']=='0')];cs={'links':len(hit),'RNA_models':len({r['RNA'] for r in hit}),'DNA_models':len({r['DNA'] for r in hit})};assert cs==g.get(group,{}).get(role,dict.fromkeys(cs,0));rows.append({'RNA_and_DNA_subset':group,'link_rule_nonexclusive':role,**cs})
    write_rows(d/'recurrent-RNA-DNA-summary.tsv',rows);assert len(rows)==len(classes)*len(groups)
    control=audit['known_control_diagnostic'];assert not joint['control_links_to_frozen_DNA'] and joint['control_DNA_coupled_coordinate_transfer']==[5,5] and control['direct_same_insert']==0 and control['both_arms_same_transcript_exonic_and_retained']==0 and control['per_arm_combinations_not_molecules']['TACC3_arm']['retained_side_ok']==0 and control['prior_GRCh38_three_piece_spelling_rechecked'] and sum(control['targeted_portions_bp'])==112
    return {**total,'libraries':len(reports),'short_model_family_tables_reconciled':True,'separate_control_limit_rechecked':True,'all_positive_witness_table_strata_reconciled':True,'private_recurrent_link_rows_including_other_nominees':len(ranked)}


def main():
    assert __debug__ and os.environ['TMPDIR']==str(H) and sha(O/'review-final-context.md')==REVIEW;os.umask(0o077);s={k:j(O/(k+'.json')) for k in SOURCES};cfg={'method_sha256':sha(__file__),'aggregate_sources':{k:sha(O/(k+'.json')) for k in SOURCES},'aggregate_only_review_sha256':REVIEW};tag='RNA-short-and-DNA-release-v1';u=unit(tag,cfg,lambda d:prepare(d,s));files=('short-library-summary.tsv','recurrent-RNA-DNA-summary.tsv');d=H/tag
    for name in files:copy_aggregate(d/name,O/name)
    put(O/'RNA-short-and-DNA-release.json',{'binding':cfg,'private_seal':sha(d/'seal.json'),'aggregate_tables':{n:sha(O/n) for n in files},'checks':u['checks'],'limits':'Computational context only. No read IDs, sequences, coordinates or private link rows exported, no retiering, no independent phasing, biological-event count, protein or clinical inference.'},0o644);print('FINAL SHORT RNA AND FROZEN DNA CONTEXT AGGREGATES RECONCILED',flush=True)


if __name__=='__main__':main()
