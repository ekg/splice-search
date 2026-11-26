#!/usr/bin/env python3
"""Post-DNA-freeze only. Compare deposited RNA rows to the measured breakends, without making gene pairs into DNA observations."""
import collections,csv,json,os
from pathlib import Path
import check_candidates as ck,refine,streams as st,pilot
SAMPLES={'BG_F1':'BG_20240918','BG_F2':'BG_20241212','BG_F3':'BG_20260305','BG_F4':'BG_20260409','BG_L1':'BG_20260424','PER_S10':'E023_S10','PER_S11':'E023_S11'}
def word(f,bp1,bp2,s,t):
    c,n=bp1.split(':');d,m=bp2.split(':');c='GRCh38#0#'+c;d='GRCh38#0#'+d;n=int(n);m=int(m)
    left=f.segment(c,n-31,n) if s=='+' else refine.rc(f.segment(c,n-1,n+30));right=f.segment(d,m-1,m+31) if t=='+' else refine.rc(f.segment(d,m-32,m));don=f.segment(c,n,n+2) if s=='+' else refine.rc(f.segment(c,n-3,n-1));acc=f.segment(d,m-3,m-1) if t=='+' else refine.rc(f.segment(d,m,m+2));return left,right,don+'-'+acc

def can_traverse(ends,bps,signs):
    for (n,p,side),bp,strand,i in zip(ends,bps,signs,(1,2)):
        c,z=bp.split(':');q=int(z)-1
        if n!='GRCh38#0#'+c or (q<p)!=(side=='L') or (strand=='+')!=((side=='L') if i==1 else (side=='R')):return False
    return True

def main():
    os.umask(0o077);assert st.gate();chosen,_=ck.select(['survey19','survey12','prefix']);f=refine.Fasta(pilot.W/'inputs/paths.fa');root=st.R/'raw/contributed/will-gibson';r=st.R/'results/fusion-census-v1/pilot-01-review-v2';known=st.R/'results/longitudinal-v1/internal-handoff-v1/arriba-target-only.json';pinned=json.loads(known.read_bytes())['results'];assert pinned['BG_L2']['retained'] is None
    # Check, do not expose, the existing blind pilot's modal *RNA* window, not two new molecules.
    with (r/'events.tsv').open() as fp:em,=[v for v in csv.DictReader(fp,delimiter='\t') if v['tier']=='recurrent_split_for_review' and v['oriented_gene_labels']=='ACTN4|DPY19L3'];assert em['N_model_with_modal_window']=='2' and em['n_modal_window_ties']=='1'
    z=(r/'junction-windows.fa').read_text().splitlines();window,=[z[i+1].upper() for i in range(len(z)-1) if z[i].split()[0].rstrip('|')=='>M7f4af48ba39b8e72de83e454' or z[i].startswith('>M7f4af48ba39b8e72de83e454|')];out={v['row']['id']:{} for v in chosen};hashes={}
    for lib,stem in SAMPLES.items():
        group='bostongene-ffpe' if lib.startswith('BG_') else 'personalis-frozen';path=root/group/'arriba'/stem/(stem+'_fusions.tsv');hashes[lib]=st.sha(path);assert hashes[lib]==pinned[lib]['retained']['source_sha256']
        with path.open() as fp:
            for x in csv.DictReader(fp,delimiter='\t'):
                a,b=x['#gene1'],x['gene2'];bps=x['breakpoint1'],x['breakpoint2'];sign=tuple(x[k].split('/')[-1] for k in ('strand1(gene/fusion)','strand2(gene/fusion)'))
                for v in chosen:
                    d=v['row'];poss=[]
                    for i,j in ((1,2),(2,1)):
                        if a in d[f'genes{i}'] and b in d[f'genes{j}']:poss.append((d[f'end{i}'],d[f'end{j}']))
                    if not poss:continue
                    assert all(t in ('+','-') for t in sign);l,rr,motif=word(f,*bps,*sign);cons=x['fusion_transcript'].upper().split('|');match=len(cons)==2 and cons[0][-31:]==l and cons[1][:32]==rr
                    k=(a,b,*bps,*sign,x['reading_frame'],x['type']);rec=out[d['id']].setdefault(k,{'gene1':a,'gene2':b,'RNA_retained_bases1':bps,'RNA_strands':sign,'caller_frame':x['reading_frame'],'caller_type':x['type'],'motif_if_spliced':motif,'fits_retained_sides_and_RNA_strands':any(can_traverse(ends,bps,sign) for ends in poss),'ordinary_gene_strand_5to3_compatible':(a,b) in d['orientation_compatible_5prime_3prime_gene_pairs'],'available_retained_libraries':[],'literal_consensus_word_libraries':[],'same_63nt_word_in_existing_ACTN4_blind_IsoSeq_modal_window':(a,b)==('ACTN4','DPY19L3') and (l+rr in window or refine.rc(l+rr) in window)})
                    if lib not in rec['available_retained_libraries']:rec['available_retained_libraries'].append(lib)
                    if match and lib not in rec['literal_consensus_word_libraries']:rec['literal_consensus_word_libraries'].append(lib)
    rows={k:[v[i] for i in sorted(v)] for k,v in sorted(out.items())};res={'source_sha256':hashes,'dna_summary_sha256':{u:st.sha(st.PUBLIC/f'pilot-v1/{u}.json') for u in ('survey19','survey12','prefix')},'modal_RNA_pilot_ledger_sha256':st.sha(r/'events.tsv'),'scope':'7 retained RNA tables; exact gene label rows only; unavailable BG_L2 not a negative; no fresh RNA census or protein measurement. Placeability on a compatible derivative is not phasing. Gene and fusion strands can differ. Frame labels are the caller annotations for the individual RNA joins.','events':rows};dst=st.PUBLIC/'pilot-v1/after-freeze-rna-context.json';assert not dst.exists();tmp=dst.with_suffix('.json.part');tmp.write_text(json.dumps(res,indent=2)+'\n');tmp.chmod(0o644);tmp.rename(dst);print('RNA table comparison complete on DNA nominations',flush=True)
if __name__=='__main__':main()
