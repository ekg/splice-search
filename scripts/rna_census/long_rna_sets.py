#!/usr/bin/env python3
"""Resolve aggregate-review questions by counting ID-set intersections, not subtracting marginal totals."""
from collections import Counter, defaultdict
import csv
import gzip
import os
from heldout_inputs import H,O,j,put,sha
from collect_rna import jsonl


def cells(universe, sets):
    """Bit order matches the supplied sets; zero cells included for reproducibility."""
    assert all(s <= universe for s in sets)
    n = len(sets)
    ans = {format(i,f'0{n}b'):0 for i in range(2**n)}
    for k in universe: ans[''.join('1' if k in s else '0' for s in sets)] += 1
    return ans


def main():
    assert __debug__ and os.environ['TMPDIR'] == str(H); os.umask(0o077)
    rs = O/'full-RNA-molecule-reconciliation.json'; a = j(rs); r = j(O/'full-RNA-recount.json'); t = j(O/'full-RNA-description.json')
    assert sha(O/'full-RNA-recount.json') == a['recount_sha256'] == t['binding']['recount']
    old = a['known_control']; p = H/'full-postfreeze-assays-v2'; root = H/'full-long-recount-v2';cat = H/'full-RNA-catalogue-v1'
    assert r['assay_sha256'] == sha(p/'seal.json') and r['complete_sha256'] == sha(root/'complete.json') and sha(cat/'seal.json') == j(O/'full-RNA-freeze.json')['result_seal']; ps = j(p/'seal.json'); target = set(ps['checks']['control_family_ids']); cm = set(ps['checks']['control_base_model_ids'])
    assert sha(p/'sequence-families.jsonl.gz') == ps['files']['sequence-families.jsonl.gz'] and sha(p/'assays.jsonl.gz') == ps['files']['assays.jsonl.gz']
    family = {v['id'] for v in jsonl(p/'sequence-families.jsonl.gz')}; lengths = sorted(len(v['word']) for v in jsonl(p/'assays.jsonl.gz') if v['id'] in target)
    origin = set(); short = set(); long = set(); three = set(); anytile = set(); exact_any = set(); exact_specific = set(); by_route = defaultdict(set)
    src = cat/'screened-observations.jsonl.gz'; assert sha(src) == j(cat/'seal.json')['files'][src.name]
    for mid,z,k,route,bad in jsonl(src):
        if k in family: origin.add(z)
        if mid in cm: by_route[route].add(z)
    for tag,h in j(root/'complete.json')['sealed_units'].items():
        block=root/tag; assert sha(block/'seal.json') == h; votes=block/'molecule-votes.jsonl.gz';assert sha(votes) == j(block/'seal.json')['files'][votes.name]
        for z,models,seqs,ctrl in jsonl(votes):
            if seqs: exact_any.add(z)
            if any('N_exact_bridge' in vv for vv in models.values()): exact_specific.add(z)
            if target.intersection(seqs): short.add(z)
            if 'C112' in ctrl: long.add(z)
            cs=set(ctrl)-{'C112'}
            if cs: anytile.add(z)
            if cs=={'C6','C17','C42'}: three.add(z)
    assert len(exact_any)==a['distinct_ZMW_with_any_countable_bridge'] and len(exact_specific)==a['distinct_ZMW_with_any_specific_bridge'] and len(origin)==a['distinct_ZMW_originating_these_pairs']
    scope=cells(exact_any,[origin,exact_specific]);control=cells(anytile|short|long,[short,long,three,anytile]);proposers=set().union(*by_route.values());assert len(proposers)==old['blind_base_model_provisional_ZMW'] and len(proposers&long)==old['provisional_with_full112'] and len(short)==old['short_family_union_ZMW'] and len(long)==old['full_112nt'] and len(three)==r['known_control']['three_same_orientation_spacing'] and len(anytile)==old['any_stored_tile'];assert len(target)==len(lengths)==old['distinct_short_bridge_families_from_control_models']
    unit=H/'full-RNA-description-v1';assert sha(unit/'seal.json')==t['private_unit_sha256'];fn=unit/'recurrent-physical.tsv';assert sha(fn)==t['tables'][fn.name];recurrent=set();diverse=set();oriented=set();different=set();stored=set()
    with fn.open() as f:
        for v in csv.DictReader(f,delimiter='\t'):
            i=v['id'];assert i not in recurrent and int(v['N_split_ZMW'])>=2;recurrent.add(i)
            if int(v['distinct_screened_full_length_sequences'])>=2: diverse.add(i)
            if (label:=v['unique_exonic_sense_pair_all_cuts'])!='.':
                oriented.add(i);g,h=label.split('|');
                if g!=h:different.add(i)
            if v['N_walk_ZMW']!='NA':stored.add(i)
    assert len(recurrent)==t['RNA_disposition']['recurrent_physical_split'] and len(oriented)==t['recurrent_physical_with_one_unambiguous_exonic_sense_gene_pair_across_all_cuts'] and len(stored)==t['recurrent_physical_with_an_assessable_balanced_stored_63mer'] and len(diverse)==t['recurrent_physical_with_at_least_two_distinct_full_length_sequences'];assert different<=oriented
    fn=unit/'model-context.tsv.gz';assert sha(fn)==t['tables'][fn.name]
    with gzip.open(fn,'rt') as f:counts=Counter((v['N_exact_ZMW']!='NA',v['N_walk_ZMW']!='NA') for v in csv.DictReader(f,delimiter='\t'))
    assert counts[False,True]==0 and counts[True,True]==r['models_with_scoreable_stored_tile'] and counts[True,True]+counts[True,False]==r['models_with_specific_observed_bridge'] and sum(counts.values())==t['model_rows']
    put(O/'full-RNA-set-intersections.json',{
        'inputs':{s:sha(O/(s+'.json')) for s in ('full-RNA-recount','full-RNA-description','full-RNA-molecule-reconciliation')},'method':sha(__file__),
        'within_all_exact_family_molecules_bits_originating_any_family_and_carrying_any_model_specific_bridge':scope,
        'recurrent_physical_bits_diverse_screened_complete_sequences_single_oriented_exonic_pair_scoreable_stored_tile':cells(recurrent,[diverse,oriented,stored]),
        'recurrent_physical_unique_exonic_pair_with_different_gene_labels':len(different),'unique_different_labels_and_diverse_sequences':len(different&diverse),
        'models_with_exact_assay_but_no_scoreable_stored_tag':counts[True,False],
        'control_bits_exact_short_exact112_three_stored_any_stored':control,'control_short_family_word_lengths':lengths,'control_provisional_distinct_ZMW_by_route_not_additive':{k:len(v) for k,v in by_route.items()},
        'scope':'Sets compared by molecule or by local model within the explicitly named universe. A shared word is literal in multiple observed model contexts. Recurrence, annotation, genome mechanism, distinct extraction and protein are separate.'},0o644)
    print('LONG RNA ACTUAL COHORT AND CONTROL INTERSECTIONS VERIFIED',flush=True)


if __name__=='__main__':main()
