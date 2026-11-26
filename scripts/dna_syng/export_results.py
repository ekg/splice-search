#!/usr/bin/env python3
"""Export aggregate-only DNA discovery/validation. Do not publish private names, sequences or the normal variant inventory."""
import collections,csv,gzip,io,json,os,sys
from pathlib import Path
import pilot,check_candidates as ck,streams as st

def read(p):return json.loads(p.read_bytes())
def put(p,b):
    if p.exists():assert p.read_bytes()==b,'refuse to replace a frozen aggregate';return
    q=p.with_suffix(p.suffix+'.part');q.write_bytes(b);q.chmod(0o644);q.rename(p)
def eligible(r):return r['T_distinct_templates']>=3 and r['N_distinct_templates_discovery_stream']==0 and min(r['T_distinct_mate_sequences'],r['T_distinct_alignment_start_proxies'])>=2 and 'unplaced_or_other_path' not in r['class']
def make():
    root=st.PUBLIC/'pilot-v1';units=('survey19','survey12','prefix');summ={k:read(root/(k+'.json')) for k in (*units,'control4')};assert summ['control4']['gate_passed']
    audit_name='audit-'+'-'.join(units);an=read(root/(audit_name+'.json'));a={v['discovery']['id']:v for v in an['output']};g={v['id']:v for v in read(root/'geometry-ten-plus-control.json')['events']};rna=read(root/'after-freeze-rna-context.json')['events'];assert set(a)==set(rna) and set(a)<=set(g) and len(a)==len(an['output'])==10
    with gzip.open(st.PUBLIC/'public-gencode37/comp.gz','rt') as f:ann=ck.transcript_labels(f)
    rows=[];ids=set();tiers=collections.Counter()
    def check_union(s):assert s['local_union_unique_templates']==s['HQ_SA_split_templates']+s['two_observed_mates_supporting_geometry']+s['HQ_primary_Q20_join_templates']-s['SA_and_pair']-s['SA_and_exact']-s['pair_and_exact']+s['all_three']
    for u in units:
        private=st.PRIVATE/f'candidates-{u}.json';assert st.sha(private)==an['input_receipts'][u]['candidate_table_sha256'] and st.sha(root/(u+'.json'))==an['input_receipts'][u]['summary_sha256'];count=0
        for e in read(private):
            r=e['row'];eid=r['id'];assert eid==pilot.event_id(e['key']);
            if not eligible(r):continue
            assert eid not in ids,'resolve recruitment overlap, do not sum distinct units';ids.add(eid);count+=1;r=ck.annotated(r,ann);classes=r['class'];x={'id':eid,'recruitment':u,'class':','.join(classes),'end1_0based_retained_side':r['end1'],'end2_0based_retained_side':r['end2'],'genes1':r['genes1'],'genes2':r['genes2'],'sense_5_to_3_compatible_pairs':r['orientation_compatible_5prime_3prime_gene_pairs'],'intervening_DNA_bases':r['insert_nt'],'equivalent_cut_counts':r['equivalent_cut_counts'],'graph_T_templates':r['T_distinct_templates'],'graph_T_sequences':r['T_distinct_mate_sequences'],'graph_T_start_proxies':r['T_distinct_alignment_start_proxies'],'graph_N_templates_in_stream':r['N_distinct_templates_discovery_stream'],'evidence_tier':'graph_nomination_only','audit':None,'deposited_RNA':None}
            if eid in a:
                v=a[eid];assert v['discovery']['T_distinct_templates']==x['graph_T_templates'];z=g[eid];rna_rows=rna[eid];labs=lambda rows,field:sorted({k for y in rows for k in y[field]});sense=[rr for rr in rna_rows if rr['fits_retained_sides_and_RNA_strands'] and rr['ordinary_gene_strand_5to3_compatible']];x['deposited_RNA']={'gene_pair_retained_tables':labs(rna_rows,'available_retained_libraries'),'sense_compatible_tables':labs(sense,'available_retained_libraries'),'sense_compatible_literal_consensus_tables':labs(sense,'literal_consensus_word_libraries'),'rows':rna_rows}
                if 'local_WGS' not in v or 'samples' not in z:x['evidence_tier']='not_assessable';x['audit']={'status':v['status']}
                else:
                    s=z['samples'];t,n=s['T'],s['N'];check_union(t);check_union(n);assert t['graph_split_discovery_templates']>=x['graph_T_templates']
                    for sample in ('T','N'):assert v['local_WGS'][sample]['q20_exact_templates'][0]>=s[sample]['HQ_primary_Q20_join_templates']
                    panel_ok=v['status']=='tumour-enriched DNA adjacency for review';geom_ok=min(t['HQ_SA_split_templates'],t['two_observed_mates_supporting_geometry'])>=2 and t['graph_and_SA']>=1 and n['local_union_unique_templates']==0
                    x['evidence_tier']='paired_DNA_supported' if panel_ok and geom_ok else ('insufficient_independent_placement_geometry' if panel_ok else 'specificity_or_normal_opportunity_unresolved');x['audit']={'status':v['status'],'q20_words_in_both_BAMs':v['local_WGS'],'literal_four_set_counts':v['literal_public_panel_counts'],'unique_GRCh38_40bp_flanks':v['unique_GRCh38_flanks'],'short_word_absent_from_four_sets':v['short_word_absent_from_four_assemblies'],'PBMC_depth_gate':v['normal_opportunity_gate'],'alignment_and_template_overlaps':s,'exon_context':z['exon_context']}
            rows.append(x);tiers[x['evidence_tier']]+=1
        assert count==summ[u]['T_enriched_models_requiring_review']
    assert len(rows)==28 and set(a)<=ids
    rows.sort(key=lambda x:(x['evidence_tier']!='paired_DNA_supported',x['audit'] is None,-x['graph_T_templates'],x['id']));ctrl_id,=set(g)-ids
    return {'scope':'one April tumour/PBMC WGS pair, two full-depth RNA-informed regions with unrestricted DNA partners plus two shallow paired FASTQ prefixes; no unassayed-region negatives, no protein or clinical assertion','assemblies':['GRCh38','CHM13','HG00097#1','HG00097#2'],'coordinates':'GRCh38 0-based interbase; retained lower (L) or higher (R) side, canonical order not transcriptional order','tier_definition':'paired_DNA_supported: >=3 T graph templates, >=2 sequences/start proxies, exact Q20 local rerecruitment, intact normal breakend coverage, both GRCh38 flanks unique and no ordinary short join on four assemblies, >=2 high-MAPQ split and >=2 actual geometry-supporting mate pairs in T, graph/SA intersection >=1 and none in N; same WGS, not independent material. Not all rearrangements are expressed fusions.','discovery':{u:{'recruitment':x['recruitment'],'input_T_N':{r:c['fragments_or_single_records'] for r,c in x['stream_counts'].items()},'T_enriched_models':x['T_enriched_models_requiring_review']} for u,x in summ.items()},'positive_control':{'id':ctrl_id,'graph':summ['control4']['control_TN_template_counts'],'geometry':g[ctrl_id]['samples']},'tier_counts':dict(tiers),'source_sha256':{u:st.sha(root/(u+'.json')) for u in (*units,'control4',audit_name,'geometry-ten-plus-control','after-freeze-rna-context')},'events':rows}

def as_tsv(out):
    cols='id recruitment class end1_chr_cut0_side end2_chr_cut0_side end1_genes end2_genes sense_compatible_gene_pairs insert_nt graph_T graph_N evidence_tier HQ_split_T HQ_pair_T HQ_exact_T HQ_union_T HQ_union_N PBMC_min_depth1 PBMC_min_depth2 RNA_retained_tables RNA_sense_compatible_tables'.split();s=io.StringIO();w=csv.writer(s,delimiter='\t',lineterminator='\n');w.writerow(cols)
    for r in out['events']:
        e=lambda n:':'.join(map(str,[r[n][0].split('#',2)[2],*r[n][1:]]));a=r['audit'];z=r['deposited_RNA'];geom=None if not a else a.get('alignment_and_template_overlaps');d=['NA']*7 if not geom else [*(geom['T'][k] for k in ('HQ_SA_split_templates','two_observed_mates_supporting_geometry','HQ_primary_Q20_join_templates','local_union_unique_templates')),geom['N']['local_union_unique_templates'],*(x['min'] for x in a['q20_words_in_both_BAMs']['N']['depth_20bp_by_end'])];w.writerow([r['id'],r['recruitment'],r['class'],e('end1_0based_retained_side'),e('end2_0based_retained_side'),','.join(r['genes1']) or '.',','.join(r['genes2']) or '.',','.join('>'.join(x) for x in r['sense_5_to_3_compatible_pairs']) or '.',r['intervening_DNA_bases'],r['graph_T_templates'],r['graph_N_templates_in_stream'],r['evidence_tier'],*d,len(z['gene_pair_retained_tables']) if z is not None else 'NA',len(z['sense_compatible_tables']) if z is not None else 'NA'])
    return s.getvalue().encode()
if __name__=='__main__':
    assert len(sys.argv)==2;assert st.gate();out=make();d=Path(sys.argv[1]);assert d.is_dir();put(d/'dna_syng_pilot_v1.json',(json.dumps(out,indent=2,sort_keys=True)+'\n').encode());put(d/'dna_syng_pilot_v1.tsv',as_tsv(out));print('DNA SYNG aggregate export',out['tier_counts'])
