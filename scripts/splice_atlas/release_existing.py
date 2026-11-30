#!/usr/bin/env python3
"""Export aggregate-only tables for the two existing-material analyses (targeted DNA, 10x scan)."""
import csv
import json
import os
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent; REPO=HERE.parents[1]
sys.path.insert(0,str(HERE));sys.path.insert(0,str(REPO/'scripts'))
from splice_atlas.build import H,O,REPO,checked,j,put,sha

OUT=REPO/'reports/splice-search'
DATA=REPO/'data/derived'


def main():
    assert __debug__ and os.environ['TMPDIR']==str(H);os.umask(0o077)
    a=j(O/'splice-search-targeted-dna.json');b=j(O/'splice-search-10x.json')
    for rec,d in ((a,'splice-search-targeted-dna-v1'),(b,'splice-search-10x-v1')):
        s=j(checked(H/d/'seal.json',rec['private_seal_sha256']))
        for f,h in s['files'].items():checked(H/d/f,h)
    r=a['refined'];w=a['refined_wide_pass']
    rows=[
     {'analysis':'DNA opposite-strand chr19 join','measure':'caller_nominated_pairs_tested','value':a['distinct_breakpoint_pairs'],'unit':'pairs'},
     {'analysis':'DNA opposite-strand chr19 join','measure':'reads_examined_at_caller_breakpoints','value':a['records_in_windows'],'unit':'reads'},
     {'analysis':'DNA opposite-strand chr19 join','measure':'caller_breakpoints_tumour_templates','value':a['tumour_with_split']+a['tumour_with_pair'],'unit':'templates'},
     {'analysis':'DNA opposite-strand chr19 join','measure':'caller_breakpoints_blood_templates','value':a['normal_with_split']+a['normal_with_pair'],'unit':'templates'},
     {'analysis':'DNA opposite-strand chr19 join','measure':'wide_window_tumour_split_templates','value':w['templates'],'unit':'templates'},
     {'analysis':'DNA opposite-strand chr19 join','measure':'refined_junction_tumour_split_templates','value':r['T']['split'],'unit':'templates'},
     {'analysis':'DNA opposite-strand chr19 join','measure':'refined_junction_tumour_mate_pair_templates','value':r['T']['pair'],'unit':'templates'},
     {'analysis':'DNA opposite-strand chr19 join','measure':'refined_junction_tumour_distinct_templates','value':r['T']['union'],'unit':'templates'},
     {'analysis':'DNA opposite-strand chr19 join','measure':'refined_junction_blood_split_templates','value':r['N']['split'],'unit':'templates'},
     {'analysis':'DNA opposite-strand chr19 join','measure':'refined_junction_blood_mate_pair_templates','value':r['N']['pair'],'unit':'templates'},
     {'analysis':'DNA opposite-strand chr19 join','measure':'clipped_bases_checked','value':r['T']['clips_checked'],'unit':'reads'},
     {'analysis':'DNA opposite-strand chr19 join','measure':'clipped_bases_matching_partner_reference','value':r['T']['clips_verified'],'unit':'reads'},
    ]
    for lib,v in b['libraries'].items():
        for k in ('fragments','qc_fragments','families_hit','models_hit','models_hit_in_PER_S10' if lib.endswith('A') else 'models_hit_in_PER_S11','models_hit_here_only','models_hit_in_PER_S10_only' if lib.endswith('A') else 'models_hit_in_PER_S11_only'):
            if k in v:rows.append({'analysis':'10x 3-prime GEX platform scan','measure':f'{lib}_{k}','value':v[k],'unit':'count'})
    for lib,dd in b['candidate_models'].items():
        for mid,v in dd.items():
            rows.append({'analysis':'10x 3-prime GEX platform scan','measure':f'{lib}_C19orf47_ZNF227_fragments','value':v['fragments'],'unit':'fragments'})
    # Sanitised receipts for the repository: counts only, no coordinates, model IDs or read names.
    pub_a={'observations':a['observations'],'distinct_breakpoint_pairs':a['distinct_breakpoint_pairs'],'records_in_windows':a['records_in_windows'],
           'caller_breakpoint_templates':{'tumour':a['tumour_with_split']+a['tumour_with_pair'],'blood':a['normal_with_split']+a['normal_with_pair']},
           'wide_window_templates':a['refined_wide_pass']['templates'],'refined':a['refined'],'clips':{'checked':a['clips_checked'],'verified':a['clips_verified']},
           'note':'Breakpoint coordinates, per-observation rows and clipped bases are retained only in the host ledger.'}
    pub_b={'libraries':b['libraries'],'words':b['words'],'models_with_proposing_family':b['models_with_proposing_family'],
           'candidate_model_detail':{'C19orf47_ZNF227':{lib:{'families_hit':v['families_hit'],'fragments':v['fragments']} for lib,dd in b['candidate_models'].items() for v in dd.values()}},
           'note':'Per-family tallies and read-level evidence remain on the host.'}
    for name,obj in (('rna_syng_final_targeted_dna.json',pub_a),('rna_syng_final_10x.json',pub_b)):
        q=DATA/name;new=(json.dumps(obj,sort_keys=True,indent=2)+'\n').encode()
        if q.exists():assert q.read_bytes()==new,name+' differs'
        else:q.write_bytes(new);q.chmod(0o644)
    p=OUT/'existing-material-summary.tsv';cols=['analysis','measure','value','unit']
    new=('\t'.join(cols)+'\n'+''.join('\t'.join(str(r[k]) for k in cols)+'\n' for r in rows)).encode()
    if p.exists():assert p.read_bytes()==new,'existing export differs'
    else:p.write_bytes(new);p.chmod(0o644)
    put(OUT/'existing-material-release.json',{'targeted_dna_receipt_sha256':sha(DATA/'rna_syng_final_targeted_dna.json'),'tenx_receipt_sha256':sha(DATA/'rna_syng_final_10x.json'),'targeted_dna_private_receipt_sha256':sha(O/'splice-search-targeted-dna.json'),'tenx_private_receipt_sha256':sha(O/'splice-search-10x.json'),'targeted_dna_private_seal':a['private_seal_sha256'],'tenx_private_seal':b['private_seal_sha256'],'programs':{k:sha(HERE/k) for k in ('targeted_dna.py','tenx_scan.py','release_existing.py')},'table_sha256':sha(p),'rows':len(rows),
        'checks':['both private seals and every sealed file rehashed','exported receipts contain counts only: no coordinates, model IDs, read names or sequences','refined breakpoint is derived from the specimen reads, not copied from the caller','no sequence, read name, model ID or per-read row exported'],
        'scope':'Aggregate counts only. The targeted DNA result is a hypothesis-driven re-look at an outside caller\'s nominated locus, not part of the frozen 741-model census and not a change to any DNA tier. The 10x scan is a platform replication of frozen family sequences in the same two nodules, not independent material and not de novo discovery.'})
    print('EXISTING-MATERIAL AGGREGATES RELEASED',len(rows),flush=True)


if __name__=='__main__':main()
