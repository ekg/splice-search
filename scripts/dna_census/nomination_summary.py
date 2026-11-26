#!/usr/bin/env python3
"""Aggregate a *frozen* whole-genome nomination ledger. No read IDs, allele sequence or PBMC variant inventory in output.
Gene annotations describe candidate locations; they do not change membership or indicate expression.
"""
import collections
import gzip
import hashlib
import json
from pathlib import Path
from preflight import H, J, O, put, st, pilot
import check_candidates as ck


def context(row):
    a,b=row['genes1'],row['genes2']
    if not a and not b:return 'neither_end_in_transcript'
    if not a or not b:return 'one_end_in_transcript'
    if not any(x!=y for x in a for y in b):return 'same_gene_only'
    if not row['orientation_compatible_5prime_3prime_gene_pairs']:return 'different_labels_without_5to3_pair'
    return 'at_least_one_distinct_5to3_pair'


def main():
    assert __debug__ and st.gate()
    frozen=H/'joint-v1';receipt=J(frozen/'receipt.json');pub=J(O/'joint-background.json');audit=J(O/'audit-configuration.json');scan=J(O/'scanned-pair.json');comp=st.PUBLIC/'public-gencode37/comp.gz'
    assert pub['bindings']==receipt['bindings']==[st.sha(O/'reduction-configuration.json'),st.sha(O/'scanned-pair.json')]
    assert pub==J(frozen/'aggregate.json') and st.sha(frozen/'aggregate.json')==receipt['hashes']['aggregate.json'] and pub['positive_control_passed']
    for r in 'TN':
        fate=pub['fates'][r];counts=scan['roles'][r]['counts'];pairs=pub['pair_fates'][r]
        assert pub['input_role_pairs'][r]==counts['complete_pairs'] and fate['base_resolved_rows']+fate['not_base_resolved']==counts['split_for_review']
        assert sum(pairs.values())==fate['pair_rows']==counts['pair_discordant'] and pairs['review']==counts['discordant_for_review']
    assert st.sha(comp)==audit['genes']=='ad58c411b78a113aba68509cf4cba569815d17617dc902d768c0f3283be2e9ad' and audit['joint_sha256']==st.sha(frozen/'receipt.json')
    q=pub['joint_counts'];classes=collections.Counter();strata=collections.Counter();nt=collections.Counter();genic=collections.Counter();cx=collections.defaultdict(collections.Counter);cutpairs=set();touched=set();ids=set();ins_count=0
    with gzip.open(comp,'rt') as f:labels=ck.transcript_labels(f)
    path=frozen/'recurrent-split.jsonl';assert st.sha(path)==receipt['hashes'][path.name]
    with path.open() as stream:
        for line in stream:
            e=json.loads(line);t,n=(e['support'][r] for r in 'TN');assert t['names']>=3 and min(t['seqs'],t['starts'])>=2 and e['normal_seen']==bool(n['names'])
            stratum=f"S:recurrent_T_{'both' if e['normal_seen'] else 'T_only'}:primary_{e['primary']}";strata[stratum]+=1
            if not e['primary'] or e['normal_seen']:continue
            k=e['key'];eid=e['id'];assert eid==pilot.event_id(k) and eid not in ids;ids.add(eid);a,b,ins=k;cutpairs.add((tuple(a),tuple(b)));ins_count+=int(bool(ins));touched.update([a[0],b[0]]);cls,=t['classes'];assert cls in ('trans','cis_flip','cis_skip','cis_backtrack') and (a[0]!=b[0])==(cls=='trans');classes[cls]+=1
            bucket='3' if t['names']==3 else '4' if t['names']==4 else '5-9' if t['names']<10 else '10+';nt[bucket]+=1
            g=context(ck.annotated({'end1':a,'end2':b},labels));genic[g]+=1;cx[cls][g]+=1
    assert dict(strata)=={k:v for k,v in q.items() if k.startswith('S:recurrent_T_')}
    ctrl={v['id'] for v in pub['positive_control']};order=sorted(ids,key=lambda e:(e not in ctrl,e));assert hashlib.sha256(('\n'.join(order)+'\n').encode()).hexdigest()==audit['order_sha256']
    assert len(ids)==sum(nt.values())==sum(genic.values())==sum(classes.values())==audit['events']==q['S:recurrent_T_T_only:primary_True']
    old=pub['pilot_recovered_after_unrestricted_nominations'];pilot_retained={k for k,v in old.items() if v['meets_T_recurrence'] and v['primary'] and not v['whole_graph']['N']['names']};assert ids&set(old)==pilot_retained
    assert all(q[typ+':both']+q[typ+':T_only']+q[typ+':N_only']==q[typ+':primary_False']+q[typ+':primary_True'] for typ in ('S','P'))
    out={'stage':'graph nomination, not biological validation; a cut pair is not necessarily a simple SV or expressed fusion',
         'sources_sha256':{'joint_background':st.sha(O/'joint-background.json'),'audit_config':st.sha(O/'audit-configuration.json'),'GENCODE_v37_transcripts':st.sha(comp),'code':st.sha(__file__)},
         'strict_primary_axis_exact_splits':len(ids),'strata_all_recurrent_splits':strata,'signature':classes,'tumour_template_bucket':nt,'has_intervening_bases':ins_count,
         'distinct_oriented_cut_pairs_ignoring_intervening_bases':len(cutpairs),'primary_chromosomes_touched':len(touched),'post_freeze_retained_base_annotation':genic,'annotation_by_signature':dict(cx),
         'annotation_definition':'one partition per exact model at the representative pair of cuts. Each retained base must lie in an actual GENCODE v37 transcript span. An orientation-compatible pair requires different gene labels and complementary 5-prime/3-prime retained sides on their strands; it is not transcript, ORF or protein evidence.',
         'all_exact_models_including_singletons_shared_Tonly_Nonly':[q['S:'+s] for s in ('both','T_only','N_only')],
         'coarse_1kb_pair_cell_strata':{k:v for k,v in q.items() if k.startswith('P:recurrent_T_')},'pair_caution':pub['pair_warning'],
         'positive_control':pub['positive_control'],'prior_noncontrol_models_recovered':len(old),'prior_noncontrol_still_strict':len(pilot_retained),'prior_with_matching_whole_PBMC_split':sum(bool(v['whole_graph']['N']['names']) for v in old.values()),'strict_not_in_prior_28_or_control':len(ids-set(old)-ctrl)}
    put(O/'nomination-summary.json',out,0o644)
    print('VERIFIED FROZEN GENOME NOMINATIONS',len(ids),'split candidates;',dict(classes),'signatures;',dict(genic),'positional annotation only',flush=True)

if __name__=='__main__':main()
