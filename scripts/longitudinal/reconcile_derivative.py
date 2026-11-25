#!/usr/bin/env python3
"""Audit the proposed RNA splice against assembled DNA, exact molecule intersections and GENCODE v37. No private reads in published output."""
import csv,hashlib,json,os,subprocess as sp,tempfile
from pathlib import Path
from statistics import median
import paired_sv as sv
import local_dna_model as lm
import markers


def main():
    os.umask(0o077);O,H=lm.O,lm.H;assert Path(os.environ['TMPDIR'])==H;mp=O/'D-dna-v1/local-model.json';m=lm.J(mp);rg=lm.J(O/'controls-v1/regions.json');cand,=m['candidates'];assert cand['state']=='read_assembled' and cand['cross_k_same_cut_models']==3
    bams={k:v['bam'] for k,v in lm.J(H/'inputs.json')['wgs'].items()};sag=sorted((p,s) for p,s in cand['oriented_SA_cuts']);(ta,side_t),(fg,side_f)=sag;assert (side_t,side_f)==('higher','lower');fx,ty=cand['equivalent_GRCh38_interbase_pairs'][-1];c,=cand['RNA_spliced_derivative_models'];n=c['RNA_prefix_nt'];don,acc=c['genomic_donor_interbase0'],c['acceptor_interbase0'];q=lm.J(lm.R/'results/syng-flnc-v1/junction/junction.json')['modal_nt'];entry=markers.read_fai(lm.FAI)['GRCh38#0#chr4'];
    with lm.REF.open('rb') as f:
        fetch=lambda a,b:markers.fetch_interval(f,entry,a+1,b);k0=n-(don-ty);left=fetch(fx-k0,fx);exonic=fetch(ty,don);right=fetch(acc,acc+len(q)-n);assert left+exonic+right==q and k0==51 and exonic==q[51:64] and exonic.startswith('GTGGGATGG');assert fetch(don,don+2)+'-'+fetch(acc-2,acc)=='GT-AG'
        data={t:lm.collect(bams[t],fg,ta) for t in ('T','N')};recon,qs=lm.local_model(data,fg,ta,fetch);assert recon['unitig_sha256']==cand['unitig_sha256'];word=qs['DNA_bridge'];counts={}
        for t in ('T','N'):
            run=sv.SampleRun(t,bams[t],sv.Params(),rg,{'4':0});cmd=['samtools','view','-M','-F','3844','-q','20',bams[t],*[f'4:{p-899}-{p+900}' for p in (ta,fg)]];raw=set();strand=set()
            with sp.Popen(cmd,stdout=sp.PIPE,text=True) as p:
                for line in p.stdout:
                    fields=line.rstrip('\n').split('\t');seq=fields[9];
                    if word in seq or lm.RC(word) in seq:raw.add(fields[0]);strand.add('-' if int(fields[1])&16 else '+')
                    run.consume_line(line)
                if p.wait():raise RuntimeError('BAM stream failed')
            sa={x.template for x in run.junctions if x.contig1==x.contig2=='4' and (x.side1,x.side2)==('higher','lower') and abs(x.pos1-ta)<=15 and abs(x.pos2-fg)<=15};assert len(sa)==cand['SA_templates_'+t];ex=lm.votes(data[t],[word]);pa=lm.outward_pairs(data[t],fg,ta);assert len(ex)==cand['counts'][t]['exact_DNA63_Q20'] and ex<=raw;counts[t]=dict(SA=len(sa),exact_Q20=len(ex),exact_before_baseQ_filter=len(raw),exact_orientations=len(strand),paired=len(pa),SA_and_exact=len(sa&ex),SA_and_paired=len(sa&pa),exact_and_paired=len(ex&pa),all_three=len(sa&ex&pa),any_distinct_QNAME=len(sa|ex|pa))
    annot=lm.J(O/'controls-v1/hg38-gencode37-locus.json')['wgEncodeGencodeCompV37'];tacc=[r for r in annot if r['name2']=='TACC3'];exons=lambda r:list(zip(map(int,r['exonStarts'].rstrip(',').split(',')),map(int,r['exonEnds'].rstrip(',').split(','))));inside=sum(any(a<=ty and don<=b for a,b in exons(r)) for r in tacc);donors=sum(any(b==don for a,b in exons(r)) for r in tacc);acceptors=sum(any(a==acc for a,b in exons(r)) for r in tacc);assert all(r['strand']=='+' for r in tacc)
    bins=lm.tsv(O/'D-dosage-v1/chr4-bins.tsv');width=fx-ty;buckets={}
    for name,lo,hi in [('upstream',ty-width,ty),('backtracked_segment',ty,fx),('downstream',fx,fx+width)]:
        z=[r for r in bins if lo<=int(r['start0']) and int(r['end0'])<=hi and r['relative_ratio']!='NA'];buckets[name]=dict(complete_2kb_bins=len(z),median_normalized_T_N=median(float(r['relative_ratio']) for r in z),median_GC=median(float(r['gc_fraction']) for r in z))
    out=dict(model_sha256=lm.sha(mp),span_bp=width,counts=counts,sequence_resolution=dict(representative_cut0=[fx,ty],RNA_prefix_from_F=left.__len__(),RNA_bp_from_intronic_T_before_donor=len(exonic),cDNA_unassigned_9nt_matches_first_9bp=exonic[:9]=='GTGGGATGG',following_4bp_matches=exonic[9:]=='GCAG',RNA_bp_after_splice=len(right),all_112_bases_reconstructed=True,intron_excised_bp=acc-don,donor_interbase0=don,acceptor_interbase0=acc,motif='GT-AG',TACC3_v37_comprehensive_transcripts=len(tacc),transcripts_with_13bp_in_annotated_exon=inside,transcripts_with_annotated_donor=donors,transcripts_with_annotated_acceptor=acceptors),regional_dosage=buckets,interpretation='Exact DNA adjacency plus a compatible splice reproduces the observed RNA; 9 cDNA-intervening bases need not be untemplated DNA. A duplicate-like backtrack plus relative local dosage is not proof of a simple tandem duplication, repair pathway, copy multiplicity, WGD or phase. Assays are not on the same physical molecule.');dest=mp.with_name('derivative-audit.json');assert not dest.exists();tmp=dest.with_suffix('.new');tmp.write_text(json.dumps(out,indent=2)+'\n');tmp.chmod(0o644);tmp.rename(dest);print('Derivative reconciliation passed; template sets reconciled, 112/112 RNA bases accounted for.')
if __name__=='__main__':main()
