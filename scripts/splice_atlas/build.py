#!/usr/bin/env python3
"""Build a complete, private evidence atlas from pinned output ledgers. No FASTQ, BAM or new inference."""
from collections import Counter, defaultdict
import csv
import fcntl
import gzip
from html import escape
import itertools
import json
import os
from pathlib import Path
import re
import sqlite3
import sys

HERE=Path(__file__).resolve().parent; REPO=HERE.parents[1]
sys.path.insert(0,str(HERE));sys.path.insert(0,str(REPO/'scripts/rna_census'))
from heldout_inputs import H,O,R,j,put,sha,unit
from genome import describe,heatmap

DATA=REPO/'data/derived'; DH=H.parent/'dna-syng-v1/whole-genome-v1'; DO=R/'results/dna-syng-genome-v1'
NAME='splice-search-atlas-v1';LIBS=('BG_F4','BG_F1','BG_F2','BG_F3','BG_L1','BG_L2','PER_S10','PER_S11')
SUP={'paired_DNA_supported','split_supported_pair_geometry_not_testable'}
PINS={'rna':'cac45f69174dc2fc19f1b4489a2c7c368fe93ad2c50a3a83a37de6cab067f159','dna':'5bbc1b25387a7c5b8607311b79dda066dc43efb2eb1d162b2e370442f035d100','panel':'9ba0a9c8512b5c85cdc3df6350aab5abacd66d74bcdc7302f982b421497030dd','aligned_gaps':'48c7ea675ba9f22cb5412d9cbb2bc0a88c09d94db093015876e5f6aca968ad81'}
CSS='<style>body{font:16px system-ui,sans-serif;margin:2em;color:#1e303d}main{max-width:95em}p{max-width:82ch}table{border-collapse:collapse}td,th{padding:.27em .5em;border:1px solid #ccd6da;vertical-align:top}th{background:#e7f0f1}code{overflow-wrap:anywhere}a{color:#075d77}tr:nth-child(even){background:#f6f9fa}</style>'


def checked(p,h):
    assert sha(p)==h,'source SHA mismatch: '+p.name
    return p


def from_seal(folder,seal_hash,file):
    s=j(checked(folder/'seal.json',seal_hash));return checked(folder/file,s['files'][file])


def tsv(p):
    with (gzip.open if p.suffix=='.gz' else open)(p,'rt') as f:yield from csv.DictReader(f,delimiter='\t')


def jl(p):
    with (gzip.open if p.suffix=='.gz' else open)(p,'rt') as f:
        for line in f:yield json.loads(line)


def compact(x):return json.dumps(x,separators=(',',':'),ensure_ascii=False)


def quote(s):
    assert re.fullmatch('[A-Za-z][A-Za-z0-9_]*',s);return '"'+s+'"'


def numeric(k):
    return k in {'lanes','original_pairs','usable_pairs','compressed_inputs_with_publisher_MD5','exact_families','exact_shared_families','any_model_specific_short_libraries','diverse_model_specific_short_libraries','fragment_evidence_in_April','HQ_word_T','word_and_gap_T','CIGAR_templates_N','nearby_gap_N','full_short_word','full_long_word','full_join40_placements','full_join96_placements','all_three_T','one_physical_split','recurrent_physical_split','one_colinear_chain','recurrent_colinear_chain','ordinary_or_competing_signature','no_qualified_bridge'} or (k.startswith(('N_','model_specific_','recurrent_physical_','model_zero_','control_','HQ_','graph_templates','graph_mate','graph_start','distinct_local_','PBMC_min_depth','tumour_min_depth','n_','distinct_','within_stratum_','diagnostic_','equivalent_cut_pairs','unassigned_nt','max_shared_family','with_','BG_','PER_','exact_per_million','stored_walk_per_million','discovery_ZMW','exact_family_per_million','full_sets_')) and not k.endswith(('status','state','or_shared'))) or k in {'proposing','cut_no','cut1','cut2','cut1_0','cut2_0','equivalent_pairs','insert_nt','component_10kb','touch_peak','touch_chr18_peak','all_coupled_cuts','projectable_coupled_cuts','same_cuts_and_insert','matched_DNA_word','transcript_span','both_exon_boundaries','same_cuts_other_insert','has_shared_bridge_family','graph_T','graph_N','split_T','split_N','pair_T','pair_N','hq_union_T','hq_union_N','word_T','word_N','PBMC_min1','PBMC_min2','sequence_nt','templates_T','nt','start0','graph_seq_T','graph_starts_T'}


def load(db,table,records,keys,foreign=(),columns=None):
    """Typed TSV import. SQL NULL is NA, not 0. Keep empty inserts distinct from missing evidence."""
    it=iter(records);first=next(it);cols=list(first) if columns is None else list(columns)
    spec=[quote(c)+(' NUMERIC' if numeric(c) else ' TEXT') for c in cols];spec+=['PRIMARY KEY ('+','.join(map(quote,keys))+')'];spec+=['FOREIGN KEY ('+quote(k)+') REFERENCES '+quote(t)+'('+quote(f)+')' for k,t,f in foreign];db.execute('CREATE TABLE '+quote(table)+'('+','.join(spec)+') WITHOUT ROWID');sql='INSERT INTO '+quote(table)+' VALUES('+','.join('?' for _ in cols)+')';db.executemany(sql,(tuple(None if row[k]=='NA' else row[k] for k in cols) for row in itertools.chain([first],it)));return cols


def save_query(db,p,sql):
    cur=db.execute(sql)
    with (gzip.open(p,'wt',compresslevel=1) if p.suffix=='.gz' else p.open('w')) as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow([c[0] for c in cur.description]);w.writerows([('NA' if v is None else v) for v in row] for row in cur)


def dicts(db,sql):
    c=db.execute(sql);names=[v[0] for v in c.description]
    for row in c:yield dict(zip(names,row,strict=True))


def inputs():
    p=j(checked(O/'RNA-short-and-DNA-release.json',PINS['rna']));sources={k:j(checked(O/(k+'.json'),hh)) for k,hh in p['binding']['aggregate_sources'].items()};dna=j(checked(DO/'release.json',PINS['dna']));panel=j(checked(DATA/'dna_syng_full_panel_acceptance.json',PINS['panel']));
    for n,h in dna['release_files'].items():checked(DATA/n,h)
    tr=sources['post-RNA-DNA-context'];ser=sources['full-short-RNA-series'];audit=sources['RNA-DNA-joint-witness-audit'];closed=sources['full-RNA-surveys-closed'];fr=j(checked(O/'full-RNA-freeze.json',closed['receipts']['full-RNA-freeze']));recount=j(checked(O/'full-RNA-recount.json',closed['receipts']['full-RNA-recount']));des=j(checked(O/'full-RNA-description.json',ser['configuration']['long_description']));assert recount['frozen_RNA_sha256']==closed['receipts']['full-RNA-freeze'] and ser['library_order']==list(LIBS)
    desc=H/'full-RNA-description-v1';series=H/'full-short-RNA-series-v1';pd=H/'full-postfreeze-assays-v2';l=H/'post-RNA-DNA-comparison-v1';cat=H/'full-RNA-catalogue-v1';files={}
    for k,folder,h,n in [('models',cat,fr['result_seal'],'models.jsonl.gz'),('model_info',desc,des['private_unit_sha256'],'model-context.tsv.gz'),('short_model',series,ser['seal'],'model-by-library.tsv.gz'),('short_family',series,ser['seal'],'family-by-library.tsv.gz'),('family_map',pd,recount['assay_sha256'],'sequence-families.jsonl.gz'),('assays',pd,recount['assay_sha256'],'assays.jsonl.gz'),('rna_matches',l,tr['RNA_DNA_link_seal_sha256'],'RNA-match-status.tsv.gz'),('dna_matches',l,tr['RNA_DNA_link_seal_sha256'],'DNA-match-status.tsv'),('links',H/'RNA-DNA-joint-witness-audit-v1',audit['private_seal'],'links-with-long-and-short-evidence.tsv.gz')]:files[k]=from_seal(folder,h,n)
    files['dna_alleles']=checked(DH/'assembly-panel-query-v1/models.jsonl',sources['post-RNA-DNA-configuration']['DNA_source_sha256']);files['panel']=checked(DATA/'dna_syng_full_panel_context.tsv',panel['context_table_sha256']);assert sha(files['panel'])==sources['post-RNA-DNA-configuration']['frozen_tiers_sha256'];files['libraries']=checked(O/'short-library-summary.tsv',p['aggregate_tables']['short-library-summary.tsv']);support=j(DATA/'dna_syng_genome_support.json');dr=j(checked(DH/'audit-all/complete.json',support['source_sha256']['final_private_seal']));gap=j(checked(DATA/'dna_genome_aligned_gaps.json',PINS['aligned_gaps']));gr=j(checked(DH/'aligned-gap-v1/complete.json',gap['private_complete_sha256']));return files,dr,gr,des,ser,tr,gap


def insert_models(db,p):
    db.executescript('CREATE TABLE representation(model TEXT REFERENCES rna(id),cut_no INTEGER,chr1 TEXT,strand1 TEXT,cut1_0 INTEGER,chr2 TEXT,strand2 TEXT,cut2_0 INTEGER,unassigned_bases TEXT NOT NULL,PRIMARY KEY(model,cut_no)) WITHOUT ROWID; CREATE TABLE screen(model TEXT PRIMARY KEY REFERENCES rna(id),veto_flags_on_provisional_words TEXT) WITHOUT ROWID; CREATE TABLE gene(model TEXT REFERENCES rna(id),label TEXT,context TEXT,PRIMARY KEY(model,label,context)) WITHOUT ROWID;')
    batch=[];screen=[]
    def flush():
        db.executemany('INSERT INTO representation VALUES(?,?,?,?,?,?,?,?,?)',batch);db.executemany('INSERT INTO screen VALUES(?,?)',screen);batch.clear();screen.clear()
    for m in jl(p):
        alts=m['equivalent_cuts'];assert alts and m['id'].startswith('M');screen.append((m['id'],','.join(m['veto_flags_on_provisional_words']) or '.'))
        for i,(a,s,x,b,t,y,ins) in enumerate(alts,1):
            assert a.startswith('CHM13#0#') and b.startswith('CHM13#0#') and s in '+-' and t in '+-' and type(ins)==str;batch.append((m['id'],i,a.rsplit('#',1)[-1],s,x,b.rsplit('#',1)[-1],t,y,ins))
        if len(screen)>=2000:flush()
    flush()
    def genes():
        for m,ex,sp in db.execute('SELECT id,retained_base_exon_labels,retained_base_span_labels FROM rna'):
            for v,kind in ((ex,'exon'),(sp,'span')):
                for g in v.split(','):
                    if g and g!='.':yield m,g,kind
    db.executemany('INSERT INTO gene VALUES(?,?,?)',genes());db.execute('CREATE INDEX gene_label ON gene(label,context,model)');assert not db.execute('SELECT r.id FROM rna r LEFT JOIN (SELECT model,count(*) n FROM representation GROUP BY model) c ON c.model=r.id WHERE c.n IS NULL OR c.n!=r.equivalent_cut_pairs LIMIT 1').fetchone()


def families(db,files):
    load(db,'family',tsv(files['short_family']),['family_id']);db.executescript('CREATE TABLE family_context(family_id TEXT REFERENCES family(family_id),model TEXT REFERENCES rna(id),proposing INTEGER,PRIMARY KEY(family_id,model)) WITHOUT ROWID;CREATE TABLE family_word(family_id TEXT PRIMARY KEY REFERENCES family(family_id),word TEXT NOT NULL) WITHOUT ROWID;')
    def ctx():
        for r in jl(files['family_map']):
            a=set(r['proposing_models']);b=set(r['observed_context_models']);assert a and a<=b
            for m in b:yield r['id'],m,int(m in a)
    db.executemany('INSERT INTO family_context VALUES(?,?,?)',ctx());db.executemany('INSERT INTO family_word VALUES(?,?)',((v['id'],v['word']) for v in jl(files['assays']) if v.get('family')));db.execute('CREATE INDEX family_model ON family_context(model,proposing)');assert not db.execute('SELECT family_id FROM family LEFT JOIN (SELECT family_id,count(*) n FROM family_context GROUP BY family_id) USING(family_id) WHERE n IS NULL OR n!=n_context_models_including_proposers OR ((n>1)!=(model_specific_or_shared=\'shared\')) LIMIT 1').fetchone()


def dna(db,files,dr,gr,gap):
    alleles={v['id']:v for v in jl(files['dna_alleles'])};seen=set();whole=[]
    for n,h in sorted(dr['groups'].items()):
        g=j(checked(DH/'audit-all'/n,h));assert g['bind']==dr['config'] and g['ids']==[v['id'] for v in g['rows']]
        for v in g['rows']:
            eid=v['id'];assert eid not in seen;seen.add(eid);a=alleles[eid];p,q=v['end1'],v['end2'];assert (p,q)==(a['end1'],a['end2']) and len(a['insert'])==v['insert_nt'] and [p[1],q[1]] in a['coupled'];t,n=(v['alignment_geometry'][k] for k in 'TN');test=v['checks']['pair_testable_by_frozen_rule'];gg=v['graph_T'];flags=','.join(k for k,ok in v['checks'].items() if not ok) or '.'
            whole.append(dict(id=eid,tier=v['tier'],signature=','.join(v['class']),chr1=p[0].rsplit('#',1)[-1],cut1_0=p[1],side1=p[2],chr2=q[0].rsplit('#',1)[-1],cut2_0=q[1],side2=q[2],inserted_bases=a['insert'],coupled_GRCh38_cuts=compact(a['coupled']),gene_spans1=','.join(v['genes1']) or '.',gene_spans2=','.join(v['genes2']) or '.',possible_oriented_DNA_labels=','.join('|'.join(z) for z in v['sense_compatible_pairs']) or '.',nonpassing_or_inapplicable_checks=flags,graph_T=gg['names'],graph_seq_T=gg['seqs'],graph_starts_T=gg['starts'],graph_N=v['graph_N']['names'],split_T=t['HQ_SA_split_templates'],pair_T=t['two_observed_mates_supporting_geometry'] if test else 'NA',word_T=t['HQ_primary_Q20_join_templates'],hq_union_T=t['local_union_unique_templates'],split_N=n['HQ_SA_split_templates'],pair_N=n['two_observed_mates_supporting_geometry'] if test else 'NA',word_N=n['HQ_primary_Q20_join_templates'],hq_union_N=n['local_union_unique_templates'],PBMC_min1=v['local_Q20']['N']['depth_20bp_by_end'][0]['min'],PBMC_min2=v['local_Q20']['N']['depth_20bp_by_end'][1]['min']))
    counts=Counter(v['tier'] for v in whole);assert seen==alleles.keys() and len(seen)==1423 and dict(counts)==j(DATA/'dna_syng_genome_support.json')['mutually_exclusive_primary_tiers'];load(db,'dna',whole,['id']);load(db,'panel',tsv(files['panel']),['id'],[('id','dna','id')]);load(db,'dna_match',tsv(files['dna_matches']),['DNA'],[('DNA','dna','id')]);load(db,'supported_event',tsv(DATA/'dna_syng_genome_events.tsv'),['id'],[('id','dna','id')]);load(db,'breakend',tsv(DATA/'dna_syng_genome_breakends.tsv'),['id','end'],[('id','dna','id')]);load(db,'link',tsv(files['links']),['RNA','DNA'],[('RNA','rna','id'),('DNA','dna','id')]);load(db,'rna_match',tsv(files['rna_matches']),['model'],[('model','rna','id')]);db.execute('CREATE INDEX dna_link ON link(DNA,RNA)')
    def gaps():
        for eid,h in sorted(gr['audited'].items()):
            g=j(checked(DH/'aligned-gap-v1/events'/(eid+'.json'),h));assert g['id']==eid and g['bind']==gr['config_sha256'];c,p,op,n,_=g['key'];yield dict(id=eid,chromosome=c.rsplit('#',1)[-1],start0=p,operation=op,nt=n,tier=g['tier'],templates_T=g['CIGAR_templates_T'],HQ_word_T=g.get('HQ_word_T'),word_and_gap_T=g.get('HQ_word_and_gap_T'),CIGAR_templates_N=g['CIGAR_templates_N'],nearby_gap_N=g['similar_neighbouring_CIGAR_N_templates'])
    load(db,'aligned_gap',gaps(),['id']);assert dict(db.execute('SELECT tier,count(*) FROM aligned_gap GROUP BY tier'))==gap['audit_tiers'];return alleles


def genome_map(db,alleles):
    links=defaultdict(set);div=defaultdict(set)
    for r,e,n in db.execute("SELECT RNA,DNA,diverse_model_specific_short_libraries FROM link WHERE RNA_disposition='recurrent_physical_split' AND (same_cuts_and_insert=1 OR transcript_span=1)"):
        links[e].add(r)
        if int(n)>=2:div[e].add(r)
    opp=dict(db.execute('SELECT DNA,projectable_coupled_cuts FROM dna_match'));summary=[]
    for r in dicts(db,'SELECT * FROM supported_event'):
        eid=r['id'];a=alleles[eid];peak=r['T_end1_depth_context']=='narrow_peak' or r['T_end2_depth_context']=='narrow_peak';p18=str(r['touches_premeasured_chr18_peak']).lower();assert p18 in ('true','false','0','1');summary.append(dict(id=eid,tier=r['tier'],signature=r['signature'],ends=[(k[0].rsplit('#',1)[-1],k[1],k[2]) for k in (a['end1'],a['end2'])],coupled=a['coupled'],peak=peak,peak18=p18 in ('true','1'),rna=links[eid],rna_div=div[eid],projectable=opp[eid]))
    stats,mem=describe(summary);assert len(summary)==741 and stats['subsets']['touch_narrow_tumour_peak']['models']==220 and stats['subsets']['touch_known_chr18_peak_overlapping_subset']['models']==127 and stats['subsets']['all']['with_recurrent_physical_RNA']==26 and stats['subsets']['all']['distinct_recurrent_RNA_models']==28
    load(db,'neighborhood',({'id':e['id'],'component_10kb':mem[e['id']],'touch_peak':int(e['peak']),'touch_chr18_peak':int(e['peak18'])} for e in summary),['id'],[('id','dna','id')]);return stats


REVIEW_SQL="""CASE
 WHEN r.RNA_evidence='recurrent_physical_split' AND m.n_supported_transcript_span>0 THEN '01_splice_compatible_supported_DNA'
 WHEN r.RNA_evidence='recurrent_physical_split' AND m.n_supported_exact_cuts_and_insert>0 THEN '02_direct_supported_DNA'
 WHEN r.RNA_evidence='recurrent_physical_split' AND m.n_other_DNA_compatible>0 THEN '03_other_DNA_nominee_not_promoted'
 WHEN r.RNA_evidence='recurrent_physical_split' AND s.n_libs_diverse>=2 THEN '04_recurrent_RNA_multiple_diverse_libraries_no_DNA_link'
 WHEN r.RNA_evidence='recurrent_physical_split' AND s.n_libs_exact>=1 THEN '05_other_recurrent_RNA_short_hit_no_DNA_link'
 WHEN r.RNA_evidence='recurrent_physical_split' THEN '06_recurrent_RNA_no_specific_short_hit_or_DNA_link'
 WHEN r.RNA_evidence='recurrent_colinear_chain' THEN '07_recurrent_colinear_not_physical_split'
 WHEN r.RNA_evidence='one_physical_split' THEN '08_single_physical_molecule'
 WHEN r.RNA_evidence='one_colinear_chain' THEN '09_single_colinear_chain'
 WHEN r.RNA_evidence='ordinary_or_competing_signature' THEN '10_ordinary_or_competing'
 WHEN r.RNA_evidence='no_qualified_bridge' THEN '11_no_qualified_bridge' END"""


def views(db,short_cols):
    joinshort=','.join('s.'+quote(c) for c in short_cols if c!='id')
    db.execute('CREATE VIEW candidate AS SELECT r.*,p.chr1,p.strand1,p.cut1_0,p.chr2,p.strand2,p.cut2_0,f.veto_flags_on_provisional_words,'+joinshort+',m.n_supported_DNA_compatible,m.n_other_DNA_compatible,m.n_cuts_only_insert_diff,m.n_supported_exact_cuts_and_insert,m.n_supported_same_genomic_bridge,m.n_supported_transcript_span,'+REVIEW_SQL+' AS review_lane FROM rna r JOIN short_rna s USING(id) JOIN representation p ON p.model=r.id AND p.cut_no=1 JOIN screen f ON f.model=r.id JOIN rna_match m ON m.model=r.id')
    db.execute('CREATE VIEW dna_candidate AS SELECT d.*,p.full_short_word,p.full_long_word,p.full_placement_status,m.projectable_coupled_cuts,m.all_coupled_cuts,m.recurrent_physical_split AS n_compatible_recurrent_RNA,m.one_physical_split AS n_compatible_singleton_RNA,n.component_10kb,n.touch_peak,n.touch_chr18_peak FROM dna d JOIN panel p USING(id) JOIN dna_match m ON m.DNA=d.id LEFT JOIN neighborhood n USING(id)');db.execute('CREATE VIEW family_candidate AS SELECT f.*,w.word FROM family f JOIN family_word w USING(family_id)')


def browse(db,d):
    sub=d/'pages';sub.mkdir();index=[];lane=Counter();cur=dicts(db,'SELECT id,review_lane,unique_exonic_sense_pair_all_cuts AS label,geometry,chr1,cut1_0,chr2,cut2_0,N_split_ZMW,N_colinear_ZMW,N_exact_ZMW,N_walk_ZMW,n_libs_exact,n_libs_diverse,n_supported_DNA_compatible FROM candidate ORDER BY review_lane,n_libs_diverse DESC,N_screened_ZMW DESC,distinct_screened_full_length_sequences DESC,id');n=0
    for group,it in itertools.groupby(cur,lambda r:r['review_lane']):
        assert group;pages=[]
        while batch:=list(itertools.islice(it,500)):
            n+=1;filename=f'candidates-{n:04d}.html';pages.append(filename);lane[group]+=len(batch)
            with (sub/filename).open('w') as f:
                f.write('<!doctype html><html lang="en"><meta charset="utf-8"><title>RNA candidate table</title>'+CSS+'<main><a href="../index.html">Atlas index</a><h1>'+escape(group)+'</h1><p>Model-specific counts only. NULL/NA is not zero. Coordinates: representative CHM13 interbase cuts in canonical order. Full alternatives, retained sides, flags, family relationships and counts per library are in the TSVs and database.</p><table><tr>'+''.join('<th>'+h+'</th>' for h in ['Model','Exonic pair (if unique)','Geometry','Cut 1','Cut 2','Split molecules','Colinear molecules','Exact molecules','Stored path molecules','Short libs exact','Short libs diverse','Supported DNA models'])+'</tr>')
                for r in batch:
                    vs=[r['id'],r['label'],r['geometry'],f"{r['chr1']}:{r['cut1_0']}",f"{r['chr2']}:{r['cut2_0']}",*[r[k] for k in ('N_split_ZMW','N_colinear_ZMW','N_exact_ZMW','N_walk_ZMW','n_libs_exact','n_libs_diverse','n_supported_DNA_compatible')]];f.write('<tr id="'+escape(r['id'])+'">'+''.join('<td>'+escape('NA' if v is None else str(v))+'</td>' for v in vs)+'</tr>\n')
                f.write('</table></main></html>')
        index.append((group,pages))
    text=['<!doctype html><html lang="en"><meta charset="utf-8"><title>Splice Search — complete candidate atlas</title>'+CSS+'<main><h1>Splice Search: all frozen candidates</h1><p>Private offline report. Every April long-RNA local model occurs once in the paginated tables, including singletons, failed screens and models without a unique assay. Pages are grouped for reading, not new evidence tiers or driver rankings. Multiple libraries means separate short-read libraries, not multiple DNA samples.</p><p><a href="genome-map.html">Chromosome map and window sensitivity</a> · <a href="GUIDE.md">File and query guide</a> · <a href="rna_candidates.tsv.gz">All RNA models</a> · <a href="sequence_families.tsv.gz">Sequence families</a> · <a href="dna_candidates.tsv.gz">All DNA nominees</a> · <a href="atlas.sqlite">SQLite database</a></p><p>Read the companion interpretation and methods in the repository under <code>reports/splice-search/</code>. For all cases in a lane click its numbered pages (up to 500 rows each). A dot means no unique exonic pair, not absence of a junction.</p><table><tr><th>Reading lane</th><th>Models</th><th>Pages</th></tr>']
    for g,ps in index:text.append('<tr><td>'+escape(g)+'</td><td>'+f'{lane[g]:,}'+'</td><td>'+ ' '.join(f'<a href="pages/{p}">{i}</a>' for i,p in enumerate(ps,1))+'</td></tr>')
    (d/'index.html').write_text(''.join(text)+'</table></main></html>\n');return dict(lane),n


def characterize(db):
    # These are descriptive subgroups, not new filters or retiering. No candidate ID or bases in summaries.
    named=[]
    for v in dicts(db,"SELECT unique_exonic_sense_pair_all_cuts label, geometry, N_split_ZMW, N_exact_ZMW, N_walk_ZMW,distinct_screened_full_length_sequences, n_libs_exact,n_libs_diverse,n_supported_transcript_span,n_supported_same_genomic_bridge,BG_F4_Q20_fragments FROM candidate WHERE RNA_evidence='recurrent_physical_split' AND distinct_screened_full_length_sequences>=2 AND n_libs_exact>=2 AND unique_exonic_sense_pair_all_cuts!='.' ORDER BY n_libs_diverse DESC,N_split_ZMW DESC,label"):
        if len(set(v['label'].split('|')))==2:named.append(v)
    splice=[]
    for v in dicts(db,"SELECT d.gene_spans1,d.gene_spans2,d.possible_oriented_DNA_labels,l.exonic_orientation_labels AS RNA_unique_pair,c.N_split_ZMW,c.N_exact_ZMW,c.distinct_screened_full_length_sequences,c.n_libs_exact,c.n_libs_diverse,c.BG_F4_Q20_fragments,l.both_exon_boundaries FROM link l JOIN candidate c ON l.RNA=c.id JOIN dna d ON l.DNA=d.id WHERE c.RNA_evidence='recurrent_physical_split' AND l.transcript_span=1 AND l.same_cuts_and_insert=0 AND d.tier IN ('paired_DNA_supported','split_supported_pair_geometry_not_testable') ORDER BY c.n_libs_diverse DESC,c.N_split_ZMW DESC,d.gene_spans1,d.gene_spans2"):
        splice.append(v)
    assert len(splice)==7 and sum(int(r['both_exon_boundaries']) for r in splice)==6 and len(named)==5
    rows=[]
    for cl,n,assessed,hit,multi,div,dna in db.execute("SELECT RNA_evidence, count(*),count(n_libs_exact),sum(CASE WHEN n_libs_exact>=1 THEN 1 ELSE 0 END),sum(CASE WHEN n_libs_exact>=2 THEN 1 ELSE 0 END),sum(CASE WHEN n_libs_diverse>=2 THEN 1 ELSE 0 END),sum(CASE WHEN n_supported_DNA_compatible>0 THEN 1 ELSE 0 END) FROM candidate GROUP BY RNA_evidence ORDER BY RNA_evidence"):
        rows.append(dict(disposition=cl,models=n,with_specific_short_assay=assessed,any_library_exact=hit,multiple_libraries_exact=multi,diverse_in_multiple_libraries=div,with_supported_DNA_geometry=dna))
    tissue=Counter()
    for r in dicts(db,"SELECT "+','.join(quote(l+'_distinct_pair_sequences') for l in LIBS)+" FROM candidate WHERE RNA_evidence='recurrent_physical_split'"):
        f=any(r[l+'_distinct_pair_sequences']>=2 for l in ('BG_F1','BG_F2','BG_F3','BG_F4'));lung=any(r[l+'_distinct_pair_sequences']>=2 for l in ('BG_L1','BG_L2','PER_S10','PER_S11'));tissue['both' if f and lung else 'femur_short_only' if f else 'lung_short_only' if lung else 'neither_meets_diversity']+=1
    return dict(frozen_dispositions=rows,recurrent_physical_diverse_short_by_material=dict(tissue),named_different_exonic_pair_recurrent_with_diverse_long_and_multiple_short_exact=named,splice_compatible_supported_DNA_recurrent_not_direct=splice)


def build(d):
    files,dr,gr,desc,series,_,gap=inputs();db=sqlite3.connect(d/'atlas.sqlite');db.execute('PRAGMA foreign_keys=ON');db.execute('PRAGMA temp_store=MEMORY');db.execute('PRAGMA journal_mode=DELETE');db.execute('PRAGMA synchronous=NORMAL');load(db,'rna',tsv(files['model_info']),['id']);cols=['id','n_libs_exact','n_libs_diverse',*[l+'_'+k for l in LIBS for k in ('Q20_fragments','distinct_pair_sequences','status')]];load(db,'short_rna',tsv(files['short_model']),['id'],[('id','rna','id')],cols);insert_models(db,files['models']);families(db,files);load(db,'library',tsv(files['libraries']),['library']);alleles=dna(db,files,dr,gr,gap);g=genome_map(db,alleles);views(db,cols);db.commit();db.execute('CREATE INDEX rna_evidence ON rna(RNA_evidence)');db.execute('CREATE INDEX rna_pair ON rna(unique_exonic_sense_pair_all_cuts)');db.execute('CREATE INDEX cuts_region ON representation(chr1,cut1_0)');db.execute('CREATE INDEX cuts_region2 ON representation(chr2,cut2_0)');db.commit();assert not db.execute('PRAGMA foreign_key_check').fetchone() and db.execute('PRAGMA integrity_check').fetchall()==[('ok',)]
    counts={t:db.execute('SELECT count(*) FROM '+quote(t)).fetchone()[0] for t in ['candidate','family_candidate','dna_candidate','aligned_gap','link','representation','family_context','supported_event','library']};assert (counts['candidate'],counts['family_candidate'],counts['dna_candidate'],counts['aligned_gap'],counts['supported_event'],counts['library'],counts['link'])==(desc['model_rows'],desc['family_rows'],1423,27,741,8,140);assert db.execute('SELECT count(*) FROM candidate WHERE n_libs_exact IS NULL').fetchone()[0]==series['model']['row_types']['unassignable_model'];assert not db.execute('SELECT id FROM candidate WHERE review_lane IS NULL LIMIT 1').fetchone();print('ATLAS ROWS AND FOREIGN KEYS VERIFIED',counts['candidate'],flush=True)
    for file,sql in [('rna_candidates.tsv.gz','SELECT * FROM candidate ORDER BY id'),('rna_equivalent_cuts.tsv.gz','SELECT * FROM representation ORDER BY model,cut_no'),('sequence_families.tsv.gz','SELECT * FROM family_candidate ORDER BY family_id'),('family_contexts.tsv.gz','SELECT * FROM family_context ORDER BY family_id,model'),('dna_candidates.tsv.gz','SELECT * FROM dna_candidate ORDER BY id'),('aligned_gaps.tsv','SELECT * FROM aligned_gap ORDER BY id'),('rna_dna_links.tsv','SELECT * FROM link ORDER BY RNA,DNA')]:save_query(db,d/file,sql)
    rna=characterize(db);lanes,pages=browse(db,d);assert sum(lanes.values())==counts['candidate'] and lanes['01_splice_compatible_supported_DNA']==7 and lanes['02_direct_supported_DNA']==21;db.close();(d/'genome-map.html').write_text(heatmap(g));(d/'GUIDE.md').write_bytes((HERE/'GUIDE.md').read_bytes());put(d/'genome.json',g);put(d/'reading-guide-counts.json',rna);return {'tables':counts,'reading_lanes':lanes,'model_HTML_pages':pages,'integrity_and_foreign_keys':'ok','evidence_report_scope':'All frozen local RNA models, countable families, original DNA nominees and the separate alignment-gap track. Descriptive views on the same material, not new discoveries, independent events, purity, copy number or clinical interpretation.'}


def main():
    assert __debug__ and os.environ['TMPDIR']==str(H) and H.stat().st_mode&0o077==0 and len(os.sched_getaffinity(0))<=2;os.umask(0o077);lock=(H/(NAME+'.lock')).open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB);bind={'roots':PINS,'code':{n:sha(HERE/n) for n in ('build.py','genome.py','GUIDE.md')},'mode':'post-freeze descriptive atlas, no raw sample rescan','deadline':None};launch=O/('splice-search-atlas-launch-'+bind['code']['build.py'][:16]+'.json');put(launch,bind,0o644);q=unit(NAME,bind,build);seal=H/NAME/'seal.json';put(O/'splice-search-atlas.json',{'configuration':sha(launch),'private_seal_sha256':sha(seal),**q['checks']},0o644);print('FULL PRIVATE SPLICE SEARCH ATLAS SEALED',str(H/NAME),flush=True)


if __name__=='__main__':main()
