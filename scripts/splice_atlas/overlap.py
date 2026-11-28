#!/usr/bin/env python3
"""Post-review intersections for the recurrent stratum; each cell is a count of distinct models."""
from collections import Counter
from itertools import combinations_with_replacement
import os
import sqlite3
from pathlib import Path
from tempfile import TemporaryDirectory
from build import H,LIBS,NAME,O,REPO,checked,j,put,sha,tsv
from check_report import OUT,write_table


def main():
    assert __debug__ and os.environ['TMPDIR']==str(H) and len(os.sched_getaffinity(0))<=2;os.umask(0o077)
    acceptance=j(O/'splice-search-atlas-report-acceptance.json');checked(OUT/'report-release.json',acceptance['report_receipt_sha256']);r=H/NAME;s=j(checked(r/'seal.json',acceptance['private_seal_sha256']));checked(r/'atlas.sqlite',s['files']['atlas.sqlite']);db=sqlite3.connect('file:'+str(r/'atlas.sqlite')+'?mode=ro&immutable=1',uri=True);db.execute('PRAGMA temp_store=MEMORY')
    cols=['id','n_other_DNA_compatible','n_supported_DNA_compatible',*[lib+'_distinct_pair_sequences' for lib in LIBS]];cur=db.execute('SELECT '+','.join(cols)+" FROM candidate WHERE RNA_evidence='recurrent_physical_split'");exact={l:set() for l in LIBS};div={l:set() for l in LIBS};groups=Counter();seen=set()
    for key,other,supported,*row in cur:
        assert key not in seen and not (other and supported);seen.add(key)
        for l,n in zip(LIBS,row,strict=True):
            if n>0:exact[l].add(key)
            if n>=2:div[l].add(key)
        group='supported_DNA' if supported else 'other_DNA' if other else 'no_compatible_DNA';groups[group,'models']+=1;groups[group,'any_short_hit']+=max(row)>0;groups[group,'diverse_short_in_multiple_libs']+=sum(v>=2 for v in row)>=2
    db.close();assert len(seen)==5274
    # Independent source-set membership from the original eight short tables; compare IDs, not marginals.
    series=j(checked(O/'full-short-RNA-series.json',j(O/'RNA-short-and-DNA-release.json')['binding']['aggregate_sources']['full-short-RNA-series']));t=j(checked(O/'short-unfiltered-summary.json',series['configuration']['short_summary']));table_sha={v['library']:v['model_table_sha256'] for v in t['per_library']};assert set(table_sha)==set(LIBS)
    for lib in LIBS:
        src=checked(H/'short-unfiltered-v1'/lib/'models.tsv',table_sha[lib]);a=set();b=set();present=set()
        for v in tsv(src):
            k=v['model']
            if k not in seen:continue
            assert k not in present;present.add(k);n=int(v['distinct_paired_sequences']);assert (n>0)==(int(v['Q20_union_fragments'])>0)
            if n:a.add(k)
            if n>=2:b.add(k)
        assert present==seen and a==exact[lib] and b==div[lib]
    rows=[dict(library_a=a,library_b=b,exact_in_both=len(exact[a]&exact[b]),diverse_in_both=len(div[a]&div[b])) for a,b in combinations_with_replacement(LIBS,2)];assert len(set.union(*exact.values()))==440 and len(set.union(*div.values()))==316 and len(set.union(*(div[a]&div[b] for a,b in combinations_with_replacement(LIBS,2) if a!=b)))==227
    with TemporaryDirectory(dir=H) as temp:
        p=Path(temp)/'library-overlap.tsv';write_table(p,['library_a','library_b','exact_in_both','diverse_in_both'],rows);target=OUT/p.name
        if target.exists():assert p.read_bytes()==target.read_bytes()
        else:target.write_bytes(p.read_bytes());target.chmod(0o644)
    result={'atlas_report_sha256':acceptance['report_receipt_sha256'],'checker_sha256':sha(__file__),'library_overlap_tsv_sha256':sha(target),'sets_checked_against_original_per_library_model_tables':8,'recurrent_classes_in_this_comparison':{cls:{k:groups[cls,k] for k in ('models','any_short_hit','diverse_short_in_multiple_libs')} for cls in ('supported_DNA','other_DNA','no_compatible_DNA')},'scope':'Distinct April recurrent physical RNA models, pairwise intersections of original short-library model sets. Lanes within a library do not count as distinct libraries; paired-sequence diversity is not independent material.'};put(OUT/'overlap-check.json',result,0o644);print('ORIGINAL SHORT TABLES MATCH ALL RECURRENT ID SETS IN OVERLAP MATRIX',result['recurrent_classes_in_this_comparison'],flush=True)


if __name__=='__main__':main()
