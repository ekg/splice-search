#!/usr/bin/env python3
"""Post-audit comparison of supported DNA adjacencies with existing RNA evidence; never nominates or upgrades DNA models.
Do not print sequences, template IDs, ambiguous-nearest-gene inventory or source RNA records. No new RNA read sweep.
"""
import collections, csv, gzip, hashlib, io, itertools, os, tempfile
from pathlib import Path
from preflight import H,J,O,R,W,put,st
from finalize import SUPPORTED,write_text
from scan_all import lock
import audit_all,refine,rna_context as rc


def coupled(ref,event):
    """Start at canonical min cut. Advance the OTHER end in lockstep, never take the Cartesian product.
    To transfer a base between arms, it must spell the same derivative base on both sides.
    """
    a,b=map(tuple,(event['end1'],event['end2']));longest=max(event['graph_T']['reps']);assert longest>=1 and (not event['insert_nt'] or longest==1)
    pairs=[(a,b)];dq=1 if a[2]!=b[2] else -1
    for _ in range(1,longest):
        (c,p,s),(d,q,t)=pairs[-1];x=ref.get(c,p,p+1);y=ref.get(d,q,q+1) if dq==1 else refine.rc(ref.get(d,q-1,q));assert x in 'ACGT' and x==y,'not a literal coupled microhomology shift';pairs.append(((c,p+1,s),(d,q+dq,t)))
    return pairs


def direct_ends(bps,signs):
    cs=[]
    for i,(bp,sg) in enumerate(zip(bps,signs)):
        c,r=bp.split(':');side='L' if (sg=='+')==(i==0) else 'R';cs.append(('GRCh38#0#'+c,int(r) if side=='L' else int(r)-1,side))
    return tuple(cs)


def transcripts(comp,genes):
    tx=collections.defaultdict(list)
    with gzip.open(comp,'rt') as stream:
        for s in stream:
            x=s.rstrip('\n').split('\t');assert len(x)==16
            if x[12] not in genes:continue
            ex=tuple(zip(map(int,x[9].rstrip(',').split(',')),map(int,x[10].rstrip(',').split(','))));tx[x[2],x[12],x[3]].append((int(x[4]),int(x[5]),ex))
    return tx


def gene_arm(db,end,bp,g,sg):
    path,p,side=end;c,r=bp.split(':');assert path.split('#',2)[2]==c;dna=p-int(side=='L');rna=int(r)-1
    # Same particular transcript spans both coordinates on this arm, not a symbol envelope. RNA can retain intron.
    x=[ex for lo,hi,ex in db.get((c,g,sg),()) if lo<=min(dna,rna) and max(dna,rna)<hi];return bool(x),any(a<=rna<b for ex in x for a,b in ex)


def fasta(stream):
    name=None;s=[]
    for line in stream:
        if line.startswith(b'>'):
            if name is not None:yield name,b''.join(s).upper()
            name=line[1:].split()[0].decode();s=[]
        else:s.append(line.strip())
    if name is not None:yield name,b''.join(s).upper()


def pc_counts(path,words):
    with path.open('rb') as f:assert hashlib.file_digest(f,'md5').hexdigest()=='76d5016c71e1e2c4f7320109438056c3'
    patterns={w:{w.encode(),refine.rc(w).encode()} for w in words};out=collections.Counter();n=0
    with gzip.open(path,'rb') as f:
        for _,s in fasta(f):
            n+=1
            for w,ors in patterns.items():
                if any(x in s for x in ors):out[w]+=1
    assert n==104760;return out


def prior_windows():
    d=R/'results/fusion-census-v1/pilot-01-review-v2'
    with (d/'events.tsv').open() as f:rows={r['model_id']:r for r in csv.DictReader(f,delimiter='\t') if r['tier']=='recurrent_split_for_review' and int(r['N_model_with_modal_window'])>=2 and r['n_modal_window_ties']=='1'}
    out=[]
    with (d/'junction-windows.fa').open('rb') as f:
        for name,s in fasta(f):
            m=name.split('|')[0];r=rows.get(m)
            if r:out.append((r['oriented_gene_labels'],s.decode(),m,int(r['N_model_with_modal_window'])))
    return out,{'ledger':st.sha(d/'events.tsv'),'windows':st.sha(d/'junction-windows.fa')}


def fixture():
    class Rf:
        seq={'c':'GGACGTTT','d':'TCACGTCA','e':'ACACGTTT'}
        def get(self,c,p,q):return self.seq[c][p:q]
    r=Rf();e={'end1':['c',2,'L'],'end2':['d',2,'R'],'graph_T':{'reps':[3]},'insert_nt':0};assert [(a[1],b[1]) for a,b in coupled(r,e)]==[(2,2),(3,3),(4,4)];e.update(end2=['e',6,'L']);assert [(a[1],b[1]) for a,b in coupled(r,e)]==[(2,6),(3,5),(4,4)];assert direct_ends(('chr1:11','chr2:21'),('+','-'))==(('GRCh38#0#chr1',11,'L'),('GRCh38#0#chr2',21,'L'));assert direct_ends(('chr1:11','chr2:21'),('-','+'))==(('GRCh38#0#chr1',10,'R'),('GRCh38#0#chr2',20,'R'))
    db={('chr1','G','+'):[(0,20,[(0,5)]),(70,100,[(80,90)])]};assert gene_arm(db,('x#0#chr1',90,'L'),'chr1:5','G','+')==(False,False)


def main():
    os.umask(0o077);assert __debug__ and st.gate();fixture();report=J(O/'audited-genome.json');final=J(O/'final-support-summary.json');assert final['source_sha256']['audited_genome']==st.sha(O/'audited-genome.json');events={e['id']:e for e in report['supported_events']};assert len(events)==sum(report['tier_counts'][k] for k in SUPPORTED);root=H/'rna-after-DNA-audit-v1';root.mkdir(exist_ok=True,mode=0o700);owner=lock(root/'owner.lock');d=Path(tempfile.mkdtemp(dir=root,prefix='session-'));f=refine.Fasta(W/'inputs/paths.fa');comp=st.PUBLIC/'public-gencode37/comp.gz';assert st.sha(comp)==J(O/'audit-configuration.json')['genes'];pinned=J(R/'results/longitudinal-v1/internal-handoff-v1/arriba-target-only.json')['results'];assert pinned['BG_L2']['retained'] is None
    db=transcripts(comp,{g for e in events.values() for g in e['genes1']+e['genes2']});bygenes=collections.defaultdict(set);bydirect=collections.defaultdict(set);cuts={}
    for eid,e in events.items():
        cuts[eid]=coupled(f,e)
        for i,j in ((1,2),(2,1)):
            for g,h in itertools.product(e[f'genes{i}'],e[f'genes{j}']):
                if g!=h:bygenes[g,h].add((eid,i==2))
        if not e['insert_nt']:
            for a,b in cuts[eid]:bydirect[a,b].add((eid,False));bydirect[b,a].add((eid,True))
    meta={};matches=[];by_label=collections.defaultdict(set);by_geom=collections.defaultdict(set);word_by_row={};row_dna=collections.defaultdict(set);na=collections.Counter()
    for lib,stem in rc.SAMPLES.items():
        path=R/'raw/contributed/will-gibson'/('bostongene-ffpe' if lib.startswith('BG_') else 'personalis-frozen')/'arriba'/stem/(stem+'_fusions.tsv');sha=st.sha(path);assert sha==pinned[lib]['retained']['source_sha256'];n=0
        with path.open() as stream:
            for n,x in enumerate(csv.DictReader(stream,delimiter='\t'),1):
                genes=(x['#gene1'],x['gene2']);bps=(x['breakpoint1'],x['breakpoint2']);signs=tuple(x[k].split('/')[-1] for k in ('strand1(gene/fusion)','strand2(gene/fusion)'));label=bygenes.get(genes,set());
                for eid,_ in label:by_label[eid].add(lib)
                if not all(s in ('+','-') for s in signs):na['unspecified_fusion_strand']+=1;continue
                de=direct_ends(bps,signs);direct=bydirect.get(de,set());cand=label|direct
                if not cand:continue
                ref5,ref3,motif=rc.word(f,*bps,*signs);sig=(genes,bps,signs);w=ref5+ref3;cons=x['fusion_transcript'].upper().split('|');literal=len(cons)==2 and len(w)==63 and set(w)<=set('ACGT') and cons[0][-31:]==ref5 and cons[1][:32]==ref3
                byid=collections.defaultdict(list)
                for eid,rev in cand:
                    for idx,pair in enumerate(cuts[eid]):
                        ends=pair[::-1] if rev else pair
                        if not rc.can_traverse(ends,bps,signs):continue
                        by_geom[eid].add(lib);is_direct=ends==de and (eid,rev) in direct
                        tx=[gene_arm(db,end,bp,g,sg) for end,bp,g,sg in zip(ends,bps,genes,signs)] if (eid,rev) in label else [(False,False)]*2
                        fits_tx=all(v[0] for v in tx);exonic=all(v[1] for v in tx)
                        if is_direct or fits_tx:byid[eid].append((idx,is_direct,fits_tx,exonic))
                for eid,variants in byid.items():
                    src=(lib,n,eid);word_by_row[src]=w;row_dna[sig].add(eid);s1,s2,pm=map(int,(x['split_reads1'],x['split_reads2'],x['discordant_mates']));matches.append({'event':eid,'tier':events[eid]['tier'],'library':lib,'row':n,'gene1':genes[0],'gene2':genes[1],'bp1':bps[0],'bp2':bps[1],'strand1':signs[0],'strand2':signs[1],'caller_type':x['type'],'caller_frame':x['reading_frame'],'split_field1':s1,'split_field2':s2,'discordant_mates':pm,'literal_consensus_31plus32':bool(literal),'direct_coupled_DNA_cuts_zero_insert':any(v[1] for v in variants),'both_arms_same_parental_transcript_spans':any(v[2] for v in variants),'both_RNA_bases_annotated_exonic':any(v[3] for v in variants),'requires_nonrepresentative_coupled_cut':all(v[0]!=0 for v in variants),'motif_at_RNA_sites':motif})
        meta[lib]={'source_sha256':sha,'retained_rows':n}
    cfg={'DNA_audit_sha256':st.sha(O/'audited-genome.json'),'per_event_export_sha256':final['source_sha256']['supported_tsv'],'RNA_tables':meta,'GENCODE_v37':st.sha(comp),'code_sha256':st.sha(__file__),'word_and_traversal_helpers':st.sha(rc.__file__),'scope':'Only after accepted whole-WGS DNA tiers. Exact whole gene labels, simple sense/traversable retained sides with each DNA cut and RNA retained base spanned by a common parental transcript on that arm, OR both RNA retained bases at one coupled no-insert DNA cut pair. Do not treat nearest/parenthetical gene labels alone as matches. Reading frame from individual submitted RNA caller row only. No raw RNA read recount.'};put(O/'rna-after-audit-config.json',cfg,0o644)
    words={audit_all.canon(word_by_row[v['library'],v['row'],v['event']]) for v in matches if v['literal_consensus_31plus32']};ld=d/'literal';ld.mkdir();binary=audit_all.panel_tool(d);lp=audit_all.literal(binary,W/'inputs/paths.fa',f,words,ld) if words else {};pcfile=R/'results/syng-flnc-v1/annotation/gencode.v37.pc_transcripts.fa.gz';pcs=pc_counts(pcfile,words);windows,whash=prior_windows();summ=collections.defaultdict(lambda:collections.defaultdict(set));iso=set()
    for v in matches:
        eid=v['event'];sig=((v['gene1'],v['gene2']),(v['bp1'],v['bp2']),(v['strand1'],v['strand2']));v['compatible_supported_DNA_model_count_for_RNA_signature']=len(row_dna[sig]);w=word_by_row[v['library'],v['row'],eid];lit=v['literal_consensus_31plus32'];word=audit_all.canon(w);v['four_assembly_genomic_word_occurrences']=sum(lp[word].values()) if lit else 'NA';v['GENCODE_v37_pc_transcript_word_entries']=pcs.get(word,0) if lit else 'NA';v['literal_with_reported_split_and_no_checked_ordinary_word']=bool(lit and (v['split_field1'] or v['split_field2']) and not lp[word] and not pcs.get(word,0));blind=[(m,n) for names,seq,m,n in windows if lit and (w in seq or refine.rc(w) in seq) and names in ('|'.join(sig[0]),'|'.join(sig[0][::-1]))];v['prior_blind_recurrent_IsoSeq_window_models']=','.join(m for m,_ in blind) or '.';v['prior_blind_modal_window_ZMWs_per_model']=','.join(str(n) for _,n in blind) or '.'
        if blind:iso.add(eid)
        summ[eid]['compatible_libraries'].add(v['library'])
        if lit:summ[eid]['literal_libraries'].add(v['library'])
        if v['literal_with_reported_split_and_no_checked_ordinary_word']:summ[eid]['literal_split_no_ordinary_word_libraries'].add(v['library'])
    def positive(g,h,bp1,bp2,expected):
        m=[v for v in matches if (v['gene1'],v['gene2'],v['bp1'],v['bp2'])==(g,h,bp1,bp2) and v['literal_consensus_31plus32']];assert {v['library'] for v in m}==set(expected),'deposited RNA positive-control mismatch';return m
    positive('FGFR3','TACC3','chr4:1806934','chr4:1737241',('BG_F3','BG_F4','BG_L1','PER_S10','PER_S11'));p=positive('ACTN4','DPY19L3','chr19:38647907','chr19:32477522',('BG_F2','BG_F3','BG_F4','BG_L1','PER_S10','PER_S11'));assert any(v['prior_blind_recurrent_IsoSeq_window_models']!='.' for v in p)
    text=io.StringIO();writer=csv.DictWriter(text,fieldnames=list(matches[0]),delimiter='\t',lineterminator='\n');writer.writeheader();writer.writerows(sorted(matches,key=lambda v:(v['event'],v['bp1'],v['bp2'],v['library'],v['row'])));write_text(O/'deposited-compatible-RNA.tsv',text.getvalue());out={'scope':cfg['scope'],'source_config_sha256':st.sha(O/'rna-after-audit-config.json'),'supported_DNA_models_checked':len(events),'available_retained_tables':meta,'unavailable':['BG_L2'],'compatible_RNA_TSV_sha256':st.sha(O/'deposited-compatible-RNA.tsv'),'pc_transcript_fasta_sha256':st.sha(pcfile),'prior_blind_1pct_IsoSeq_ledger_sha256':whash,'DNA_models_with_exact_label_row':len(by_label),'DNA_models_with_any_side_and_strand_traversal':len(by_geom),'DNA_models_with_transcript_consistent_or_direct_RNA':len(summ),'DNA_models_with_literal_RNA_consensus':sum(bool(v['literal_libraries']) for v in summ.values()),'DNA_models_with_literal_reported_split_and_no_checked_ordinary_word':sum(bool(v['literal_split_no_ordinary_word_libraries']) for v in summ.values()),'those_with_at_least_two_reporting_libraries':sum(len(v['literal_split_no_ordinary_word_libraries'])>=2 for v in summ.values()),'DNA_models_with_matching_prior_blind_recurrent_IsoSeq_window':len(iso),'unique_compatible_RNA_signatures':len(row_dna),'compatible_RNA_signatures_assigned_to_multiple_supported_DNA':sum(len(v)>1 for v in row_dna.values()),'events':{eid:{k:sorted(libs) for k,libs in v.items()} for eid,v in summ.items()},'interpretation':'Different RNA coordinates can represent processing of one DNA junction. Same-splice agreement between a deposited consensus and reference flanks, plus reported split fields, is not a new raw RNA read count. No retained row/word is not a biological negative. A match in another lesion is RNA context, not DNA proof in that lesion. No identified protein or treatment conclusion.'};put(O/'deposited-compatible-RNA.json',out,0o644);owner.close();print('POST-AUDIT DEPOSITED RNA COMPARISON COMPLETE',len(summ),'DNA models with geometrically compatible rows;',out['DNA_models_with_literal_reported_split_and_no_checked_ordinary_word'],'with literal/split/reference checks',flush=True)

if __name__=='__main__':main()
