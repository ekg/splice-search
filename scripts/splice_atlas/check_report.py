#!/usr/bin/env python3
"""Host acceptance of report views. Only allowlisted aggregate cells, no candidate matrix, enter Git."""
from collections import Counter, defaultdict
import csv
import itertools
import os
from pathlib import Path
import re
import sqlite3
import sys
from tempfile import TemporaryDirectory
from build import DATA,H,HERE,LIBS,NAME,O,PINS,REPO,checked,from_seal,j,put,sha,tsv
from figures import draw

OUT=REPO/'reports/splice-search'; COUNT_COLS=('disposition','models','with_specific_short_assay','any_library_exact','multiple_libraries_exact','diverse_in_multiple_libraries','with_supported_DNA_geometry')
PAIR_COLS=('chr1','chr2','models','touch_peak','not_flagged'); SCALE_COLS=('subset','width_bp','origin_offset_bp','models','occupied_windows','distinct_window_pairs','components','one_model_components','largest_component_models','models_with_bin_pair_dependent_on_coupled_cut')


def write_table(p,cols,rows):
    with p.open('w') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(cols);w.writerows([[r[k] for k in cols] for r in rows])


def tables(db,root):
    n=0
    for name,sql in [('rna_candidates.tsv.gz','SELECT * FROM candidate ORDER BY id'),('rna_equivalent_cuts.tsv.gz','SELECT * FROM representation ORDER BY model,cut_no'),('sequence_families.tsv.gz','SELECT * FROM family_candidate ORDER BY family_id'),('family_contexts.tsv.gz','SELECT * FROM family_context ORDER BY family_id,model'),('dna_candidates.tsv.gz','SELECT * FROM dna_candidate ORDER BY id'),('aligned_gaps.tsv','SELECT * FROM aligned_gap ORDER BY id'),('rna_dna_links.tsv','SELECT * FROM link ORDER BY RNA,DNA')]:
        cur=db.execute(sql);cols=[c[0] for c in cur.description];rows=0
        for text,record in itertools.zip_longest(tsv(root/name),cur):
            assert record is not None and text is not None and list(text)==cols and list(text.values())==['NA' if x is None else str(x) for x in record],name+' does not round-trip'
            rows+=1
        assert rows;n+=rows
    return n


def short_rows(db,series,root):
    counts=Counter();groups=defaultdict(Counter);material=Counter();model_ids=set()
    for role,idname,fn,tab in [('model','id','model-by-library.tsv.gz','candidate'),('family','family_id','family-by-library.tsv.gz','family_candidate')]:
        src=from_seal(H/'full-short-RNA-series-v1',series['seal'],fn);cur=None
        for r in tsv(src):
            if cur is None:cur=iter(db.execute('SELECT '+','.join('"'+k+'"' for k in r)+' FROM '+tab+' ORDER BY '+idname))
            assert ['NA' if x is None else str(x) for x in next(cur)]==list(r.values()),'original series cells differ'
            counts[role]+=1
            if role=='family':continue
            model_ids.add(r[idname]);cl=r['RNA_evidence'];g=groups[cl];g['models']+=1
            if r['n_libs_exact']=='NA':
                assert all(r[l+'_status']=='no_model_specific_assay' for l in LIBS);continue
            hits={l for l in LIBS if int(r[l+'_Q20_fragments'])};div={l for l in LIBS if int(r[l+'_distinct_pair_sequences'])>=2};assert len(hits)==int(r['n_libs_exact']) and len(div)==int(r['n_libs_diverse']) and div<=hits
            g['with_specific_short_assay']+=1;g['any_library_exact']+=bool(hits);g['multiple_libraries_exact']+=len(hits)>=2;g['diverse_in_multiple_libraries']+=len(div)>=2
            if cl=='recurrent_physical_split':
                f=bool(div&{'BG_F1','BG_F2','BG_F3','BG_F4'});l=bool(div&{'BG_L1','BG_L2','PER_S10','PER_S11'});material['both' if f and l else 'femur_short_only' if f else 'lung_short_only' if l else 'neither_meets_diversity']+=1
        assert next(cur,None) is None
    html=set();listed=(root/'index.html').read_text();pages=list((root/'pages').glob('*.html'))
    for p in pages:
        assert listed.count('href="pages/'+p.name+'"')==1
        found=re.findall('<tr id="(M[0-9a-f]+)">',p.read_text());assert 1<=len(found)<=500 and len(set(found))==len(found) and not html.intersection(found);html.update(found)
    assert html==model_ids
    return groups,dict(material),dict(counts),len(pages)


def genome_check(root,g):
    """Independently reconstruct bin components by traversal from original supported-event TSV, not sqlite/union-find."""
    ev=list(tsv(DATA/'dna_syng_genome_events.tsv'));assert len(ev)==741;ends=defaultdict(dict)
    for r in tsv(DATA/'dna_syng_genome_breakends.tsv'):ends[r['id']][int(r['end'])]=r
    assert len(ends)==len(ev);pairs=defaultdict(Counter);observed=[]
    for e in ev:
        xy=[];peak=False
        for i in (1,2):
            v=ends[e['id']][i];c=v['chr'];p=int(v['cut0'])-(v['retained_side']=='L');assert c==e[f'end{i}_chr'] and v['retained_side']==e[f'end{i}_retained'] and int(v['cut0'])==int(e[f'end{i}_cut0']);flag=v['T_narrow_peak']=='True';assert flag==(e[f'T_end{i}_depth_context']=='narrow_peak');peak|=flag;xy.append((c,p))
        observed.append((xy,peak));key=frozenset(c for c,p in xy);pairs[key]['models']+=1;pairs[key]['touch_peak']+=peak
    for r in g['chromosome_pairs']:
        for k in ('models','touch_peak'):assert r[k]==pairs[frozenset([r['chr1'],r['chr2']])][k]
    for s in g['scales']:
        bins=Counter();adj=defaultdict(set);w=s['width_bp'];off=s['origin_offset_bp']
        for xy,peak in observed:
            if s['subset']=='not_flagged_at_either_end' and peak:continue
            a,b=[(c,(p-off)//w) for c,p in xy];bins[frozenset([a,b])]+=1;adj[a].add(b);adj[b].add(a)
        todo=set(adj);groups=[]
        while todo:
            first=todo.pop();seen={first};stack=[first]
            while stack:
                v=stack.pop();more=adj[v]&todo;todo-=more;seen|=more;stack.extend(more)
            groups.append(sum(n for pair,n in bins.items() if pair<=seen))
        assert (len(adj),len(bins),len(groups),groups.count(1),max(groups),sum(groups))==tuple(s[k] for k in ('occupied_windows','distinct_window_pairs','components','one_model_components','largest_component_models','models'))
    return {e['id']:peak for e,(_,peak) in zip(ev,observed,strict=True)}


def main():
    assert __debug__ and os.environ['TMPDIR']==str(H) and len(os.sched_getaffinity(0))<=2;os.umask(0o077);root=H/NAME;receipt=O/'splice-search-atlas.json';q=j(receipt);seal=j(checked(root/'seal.json',q['private_seal_sha256']));launch=j(checked(O/('splice-search-atlas-launch-'+sha(HERE/'build.py')[:16]+'.json'),q['configuration']));assert launch==seal['binding'] and launch['roots']==PINS and all(sha(HERE/f)==v for f,v in launch['code'].items());files=seal['files'];assert {p.relative_to(root).as_posix() for p in root.rglob('*') if p.is_file() and p!=root/'seal.json'}==set(files)
    for rel,h in files.items():checked(root/rel,h);assert (root/rel).stat().st_mode&0o077==0
    assert root.stat().st_mode&0o077==0 and (root/'pages').stat().st_mode&0o077==0
    rel=j(checked(O/'RNA-short-and-DNA-release.json',PINS['rna']));sources=rel['binding']['aggregate_sources'];series=j(checked(O/'full-short-RNA-series.json',sources['full-short-RNA-series']));audit=j(checked(O/'RNA-DNA-joint-witness-audit.json',sources['RNA-DNA-joint-witness-audit']));gen=j(root/'genome.json');guide=j(root/'reading-guide-counts.json');db=sqlite3.connect('file:'+str(root/'atlas.sqlite')+'?mode=ro&immutable=1',uri=True);db.execute('PRAGMA temp_store=MEMORY');db.execute('PRAGMA cache_size=-400000');assert db.execute('PRAGMA integrity_check').fetchall()==[('ok',)] and not db.execute('PRAGMA foreign_key_check').fetchone();n=tables(db,root);groups,material,counts,pages=short_rows(db,series,root);assert pages==q['model_HTML_pages'] and material==guide['recurrent_physical_diverse_short_by_material'];assert counts=={'family':q['tables']['family_candidate'],'model':q['tables']['candidate']};by=genome_check(root,gen)
    ls=from_seal(H/'RNA-DNA-joint-witness-audit-v1',audit['private_seal'],'links-with-long-and-short-evidence.tsv.gz');good=defaultdict(set);recurrent=set();lcount=0
    for l in tsv(ls):
        rr=db.execute('SELECT '+','.join('"'+k+'"' for k in l)+' FROM link WHERE RNA=? AND DNA=?',(l['RNA'],l['DNA'])).fetchone();assert ['NA' if x is None else str(x) for x in rr]==list(l.values());lcount+=1
        if l['DNA'] not in by or not (int(l['same_cuts_and_insert']) or int(l['transcript_span'])):continue
        good[l['RNA_disposition']].add(l['RNA']);
        if l['RNA_disposition']=='recurrent_physical_split':recurrent.add(l['DNA'])
    assert lcount==q['tables']['link'] and len(recurrent)==26 and not any(by[e] for e in recurrent)
    for d in guide['frozen_dispositions']:
        c=d['disposition'];groups[c]['with_supported_DNA_geometry']=len(good[c]);assert all(d[k]==groups[c][k] for k in COUNT_COLS[1:]);
    assert sum(len(v) for v in good.values())==125
    db.close()
    # Publish only explicit aggregate fields. No private rows, gene lists, precise cut bins, reads or sequences.
    assets=['candidate-counts.tsv','chromosome-pairs.tsv','window-sensitivity.tsv','genome-map.svg'];assert OUT.is_dir()
    with TemporaryDirectory(dir=H) as tmp:
        d=Path(tmp);write_table(d/assets[0],COUNT_COLS,guide['frozen_dispositions']);write_table(d/assets[1],PAIR_COLS,[{**r,'not_flagged':r['models']-r['touch_peak']} for r in gen['chromosome_pairs']]);write_table(d/assets[2],SCALE_COLS,gen['scales']);(d/assets[3]).write_text(draw(gen['chromosome_pairs']))
        release={'source_release_roots':PINS,'private_atlas_seal_sha256':q['private_seal_sha256'],'atlas_builder_receipt_sha256':sha(receipt),'programs_sha256':{k:sha(HERE/k) for k in ('build.py','genome.py','figures.py','check_report.py','GUIDE.md')},'public_report_assets_sha256':{k:sha(d/k) for k in assets},'host_table_sizes':q['tables'],'private_html_pages_verified':pages,'rows_in_seven_SQL_TSV_round_trips':n,'reading_groups':q['reading_lanes'],'diverse_short_by_material_in_recurrent_April_models':material,'checks':['all atlas files rehashed; SQLite integrity and foreign keys','all model and family short-library cells vs original matrices','all frozen IDs displayed once in private HTML','140 witness summary rows vs original and coupled class gates','both original breakend rows per supported event; 300 chromosome-pair counts and 14 scale/subset maps checked independently'],'scope':'Post-freeze report only. Proximity is not phase; zeros are not universal absence; no patient sequence, coordinate, model ID, normal inventory or row-level matrix in these exports.'};put(d/'report-release.json',release)
        for name in [*assets,'report-release.json']:
            dest=OUT/name;new=(d/name).read_bytes()
            if dest.exists():assert dest.read_bytes()==new,'existing report export differs: '+name
            else:dest.write_bytes(new);dest.chmod(0o644)
    put(O/'splice-search-atlas-report-acceptance.json',{'report_receipt_sha256':sha(OUT/'report-release.json'),'private_seal_sha256':q['private_seal_sha256'],'checker':sha(__file__),'counts':counts,'html_pages':pages},0o644);print('REPORT VIEWS AND AGGREGATE-ONLY EXPORTS VERIFIED',counts,pages,flush=True)


if __name__=='__main__':main()
