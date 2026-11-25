#!/usr/bin/env python3
"""Reference-check a secondary FGFR3/TACC3 RNA model from deposited *retained* tables, after freezing the primary gate. No new FASTQ counts."""
import csv,sys
from pathlib import Path
import markers
from export_targeted_timeline import R,H,O,src_labels,put,fmt,load,sha
from run_rna import controls

def run(dest):
    c=load(O/'internal-handoff-v1/arriba-target-only.json')['results'];track=load(O/'controls-v1/hg38-gencode37-locus.json')['wgEncodeGencodeCompV37'];f,t=1806934,1737240;ent=markers.read_fai(H/'reference-only.fai')['GRCh38#0#chr4']
    with (R/'indexes/syng/chm13-grch38-flnc-v1/inputs/references.fa').open('rb') as ref:
        fetch=lambda a,b:markers.fetch_interval(ref,ent,a+1,b);word=fetch(f-31,f)+fetch(t,t+32)
    # Plus-strand reference CDS base counts before each interbase cut.
    kept=[]
    for gene,tx,cut,side in [('FGFR3','ENST00000440486.8',f,1),('TACC3','ENST00000313288.9',t,0)]:
        q,=[z for z in track if z['name2']==gene and z['name']==tx];exons=list(zip(map(int,q['exonStarts'].rstrip(',').split(',')),map(int,q['exonEnds'].rstrip(',').split(','))));assert q['strand']=='+' and any(v[side]==cut for v in exons);kept.append(sum(max(0,min(b,q['cdsEnd'],cut)-max(a,q['cdsStart'])) for a,b in exons))
    assert kept==[2274,1748] and kept[0]%3!=kept[1]%3;assert word not in [s for k,s in controls() if k in ('J','JANY','ALT583','ALT648')];rows=[]
    for lib,(date,site) in src_labels.items():
        stem='BG_'+date.replace('-','') if lib.startswith('BG_') else 'E023_'+lib.split('_')[-1];v=c[lib]['retained'];row={'library':lib,'retained_table_available':v is not None,'exact_consensus_entries':None};rows.append(row)
        if v is None:continue
        group='bostongene-ffpe' if lib.startswith('BG_') else 'personalis-frozen';p=R/'raw/contributed/will-gibson'/group/'arriba'/stem/(stem+'_fusions.tsv');assert sha(p)==v['source_sha256'];rr=[]
        for x in csv.DictReader(p.open(),delimiter='\t'):
            if (x['#gene1'],x['gene2'],x['breakpoint1'],x['breakpoint2'])!=('FGFR3','TACC3',f'chr4:{f}',f'chr4:{t+1}'):continue
            a,b=x['fusion_transcript'].upper().split('|');assert a[-31:]+b[:32]==word and x['reading_frame']=='out-of-frame';rr.append({k:x[k] for k in ('split_reads1','split_reads2','discordant_mates','confidence','reading_frame')})
        row['exact_consensus_entries']=len(rr);row['caller_rows']=rr;row['source_sha256']=sha(p)
    out=dict(scope='Post-freeze reference and table audit, not original-read validation. One candidate secondary RNA isoform, not an independently proved new genomic fusion, protein or somatic mutation.',reference='GRCh38 / GENCODE v37',FGFR3_last_retained1=f,TACC3_first_retained1=t+1,FGFR3_CDS_kept=kept[0],TACC3_CDS_start1=kept[1]+1,predicted_frame='out-of-frame for the direct splice on these transcript versions',different_from_primary_and_both_frozen_ex17_controls=True,retained_table_results=rows);b=fmt(out);put(O/'internal-handoff-v1/deposited-secondary-splice.json',b);put(dest/'deposited_secondary_splice.json',b);print('Secondary direct-splice consensus rows in',sum((r['exact_consensus_entries'] or 0)>0 for r in rows),'of',sum(r['retained_table_available'] for r in rows),'available retained tables; no change to frozen calls.')
if __name__=='__main__':run(Path(sys.argv[1]))
