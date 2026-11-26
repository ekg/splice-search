#!/usr/bin/env python3
"""Complement to SYNG, not an input or a vote: collapse all eligible >=50-bp aligned I/Ds across the two WGS BAMs.
Normalize on the bound GRCh38 strand. Compare physical templates; keep any individual PBMC-only/shared inventory private.
"""
import bisect
import collections
import csv
import gzip
import json
import os
import subprocess as sp
import tempfile
from pathlib import Path
from preflight import H, J, O, W, put, st, pilot
from scan_all import lock
import audit_all, refine, check_candidates as ck


def normalize(ref, path, pos, op, n, ins):
    """Leftmost equivalent representation. BAM insertion is ALREADY on the reference strand, including for reverse reads."""
    L = ref.d[path][0]
    assert op in ('I', 'D') and n > 0 and 0 <= pos <= L
    if op == 'I':
        assert len(ins) == n and set(ins) <= set('ACGT')
        # Rotating the inserted motif and moving one base left must preserve the alternate haplotype.
        while pos and ref.get(path, pos-1, pos) == ins[-1]:
            pos -= 1
            ins = ins[-1] + ins[:-1]
    else:
        assert ins == '.' and pos+n <= L
        while pos:
            c = ref.get(path, pos-1, pos)
            if c not in 'ACGT' or c != ref.get(path, pos+n-1, pos+n):
                break
            pos -= 1
    return path, pos, op, n, ins


def key_for_words(k):
    path, pos, op, n, ins = k
    return (path, pos, 'L'), (path, pos + (n if op == 'D' else 0), 'R'), (ins if op == 'I' else '')


def wordsets(ref, k):
    key = key_for_words(k)
    w = [refine.junction_word(ref, key, width) for width in (20, 31)]
    fl = [ck.flank(ref, key[j], not j, 40) for j in (0, 1)]
    valid = not any(set(s)-set('ACGT') for s in w+fl)
    if k[2] == 'D':
        valid = valid and not (set(ref.get(k[0], k[1], k[1]+k[3]))-set('ACGT'))
    return w, fl, valid


def fixture():
    class Ref:
        s = 'GGACACACACTTAGG'
        d = {'chr': (len(s),)}
        def get(self, name, a, b): return self.s[a:b]
    ref = Ref()
    def spell(k):
        _,p,o,n,ins = k
        return ref.s[:p]+(ins+ref.s[p:] if o == 'I' else ref.s[p+n:])
    for op in ('I','D'):
        ks = []
        for pos in (2,3,4,5):
            k = 'chr',pos,op,2,('AC' if pos%2==0 else 'CA') if op=='I' else '.'
            norm = normalize(ref,*k)
            assert spell(k)==spell(norm)
            ks.append(norm)
        assert len(set(ks))==1 and ks[0][1]==2
    assert normalize(ref,'chr',0,'I',1,'A')[1]==0
    assert normalize(ref,'chr',1,'D',1,'.')[1]==0


def hq_literal_names(bam, source, k, word):
    regions=[]
    for path,pos,side in key_for_words(k)[:2]:
        c=source['nuclear'][path.split('#',2)[-1]];L=source['header'][c]
        regions.append(f'{c}:{max(1,pos-999)}-{min(L,pos+1000)}')
    names=set();seqs=set();starts=set();spellings={word,refine.rc(word)}
    p=sp.Popen(['samtools','view','-M','-F','3844','-q','20',str(bam),*dict.fromkeys(regions)],stdout=sp.PIPE,text=True)
    try:
        for line in p.stdout:
            x=line.rstrip('\n').split('\t',11);s=x[9];quality=x[10]
            if len(s)!=len(quality) or quality=='*' or int(x[4])==255:continue
            ok=False
            for w in spellings:
                j=s.find(w)
                while j>=0:
                    if min(quality[j:j+len(w)])>='5':ok=True;break
                    j=s.find(w,j+1)
                if ok:break
            if ok:names.add(x[0]);seqs.add(min(s,refine.rc(s)));starts.add((x[2],int(x[3]),int(x[1])&16))
    finally:
        p.stdout.close();status=p.wait()
    if status:raise RuntimeError('incomplete exact-word re-recruitment')
    return names,len(seqs),len(starts)


def main():
    os.umask(0o077)
    assert __debug__ and st.gate() and len(os.sched_getaffinity(0))<=6
    fixture();src=J(H/'sources.json');opp=O/'opportunity';root=H/'aligned-gap-v1';root.mkdir(mode=0o700,exist_ok=True);held=lock(root/'owner.lock');summary=J(O/'opportunity-summary.json');whole=J(opp/'complete.json');cb=summary['configuration_sha256']
    assert summary['complete_sha256']==st.sha(opp/'complete.json') and cb==whole['config_sha256']==st.sha(opp/'configuration.json')
    assert J(O/'preflight.json')['private_source_manifest_sha256']==st.sha(H/'sources.json')
    fa=W/'inputs/paths.fa';ref=refine.Fasta(fa);work=Path(tempfile.mkdtemp(prefix='session-',dir=root));binary=audit_all.panel_tool(work)
    cfg={'input_complete_sha256':st.sha(opp/'complete.json'),'input_summary_sha256':st.sha(O/'opportunity-summary.json'),'source_sha256':st.sha(__file__),'literal_binary_sha256':st.sha(binary),'audit_helpers':{Path(mod.__file__).name:st.sha(mod.__file__) for mod in (refine,ck,audit_all)},'discovery':'All two-20-bp-arm/Q20 >=50-bp primary alignment gap ops. Normalize I/D sequence or interval on plus-reference; same template votes once; at least three tumour names, two alignment start/strand proxies, zero same normalized PBMC gap => audit every such model, no gene/length/top-N selector. Not a graph call or independent sample.'}
    put(O/'aligned-gap-configuration.json',cfg,0o644);bind=st.sha(O/'aligned-gap-configuration.json');bams={r:st.sources(r)[0] for r in 'TN'}
    assert all([b.stat().st_size,b.stat().st_mtime_ns]==src[r]['bam_stat'] for r,b in bams.items())
    g={r:collections.defaultdict(lambda:{'names':set(),'starts':set(),'raw_cuts':set(),'ops':0}) for r in 'TN'};opcounts={r:collections.Counter() for r in 'TN'}
    for chrom,h in whole['chromosomes'].items():
        pub=opp/f'{chrom}.json';v=J(pub);path='GRCh38#0#'+chrom;assert st.sha(pub)==h and v['config_sha256']==cb and v['length']==ref.d[path][0]
        for r in 'TN':
            d=H/'opportunity'/f'{chrom}-{r}';pr=J(d/'receipt.json');assert st.sha(d/'receipt.json')==v['private_receipt_sha256'][r] and pr['bound']=={'role':r,'bind':cb,'chr':chrom,'L':v['length']}
            assert st.sha(d/'gaps.tsv')==pr['hashes']['gaps.tsv']
            total=0
            with (d/'gaps.tsv').open() as stream:
                for row in csv.DictReader(stream,delimiter='\t'):
                    p=int(row['cut0']);n=int(row['length']);o=row['op'];assert n>=50 and row['mate'] in ('1','2') and row['rev'] in ('0','1');k=normalize(ref,path,p,o,n,row['insert']);z=g[r][k];z['ops']+=1;z['names'].add(row['name']);z['starts'].add((int(row['start0']),int(row['rev'])));z['raw_cuts'].add(p);opcounts[r][o]+=1;total+=1
            assert total==v['role_qc'][r]['CIGAR_ID_ge50_Q20_arms']
    assert all(sum(opcounts[r].values())==summary['role_QC_counts'][r]['CIGAR_ID_ge50_Q20_arms'] for r in 'TN')
    fate=collections.Counter();chosen={};patterns=set();allkeys=g['T'].keys()|g['N'].keys();near=collections.defaultdict(list);positions={}
    for k in g['N']:near[k[0],k[2]].append((k[1],k))
    for k,lst in near.items():lst.sort();positions[k]=[x[0] for x in lst]
    for k in sorted(allkeys):
        t=g['T'].get(k);n=g['N'].get(k);presence='both' if t and n else 'T_only' if t else 'N_only';fate[k[2]+':'+presence]+=1
        if not t or len(t['names'])<3 or len(t['starts'])<2:continue
        fate[k[2]+':recurrent_T:'+presence]+=1
        if n:continue
        w,fl,ok=wordsets(ref,k);eid=pilot.event_id(key_for_words(k));assert eid not in chosen;chosen[eid]=(k,w,fl,ok)
        if ok:patterns.update(w+fl)
    frozen={eid:{'key':v[0],'templates_T':len(g['T'][v[0]]['names'])} for eid,v in chosen.items()};put(root/'frozen.json',frozen,0o600)
    print(f'ALIGNED I/D NORMALIZATION: all operations reconciled; {len(chosen)} recurrent exact-normal-zero candidates queued (not calls)',flush=True)
    panel=root/'panel';freeze=st.sha(root/'frozen.json')
    if panel.exists():
        receipt=J(panel/'receipt.json');assert receipt['configuration']==bind and receipt['frozen']==freeze and receipt['counts']==st.sha(panel/'counts.json');lit=J(panel/'counts.json')
    else:
        d=Path(tempfile.mkdtemp(prefix='panel-part-',dir=root));lit=audit_all.literal(binary,fa,ref,patterns,d) if patterns else {};put(d/'counts.json',lit,0o600);put(d/'receipt.json',{'configuration':bind,'frozen':freeze,'counts':st.sha(d/'counts.json')},0o600);d.rename(panel)
    assert set(lit)=={audit_all.canon(s) for s in patterns};comp=st.PUBLIC/'public-gencode37/comp.gz';assert st.sha(comp)=='ad58c411b78a113aba68509cf4cba569815d17617dc902d768c0f3283be2e9ad'
    with gzip.open(comp,'rt') as stream:at=ck.transcript_labels(stream)
    prv=root/'events';prv.mkdir(exist_ok=True,mode=0o700);supported=[];tiers=collections.Counter();seals={}
    for eid,(k,w,fl,ok) in sorted(chosen.items()):
        path,p,o,n,ins=k;key=key_for_words(k);z=g['T'][k];dst=prv/f'{eid}.json'
        if dst.exists():
            row=J(dst);assert row['id']==eid and row['bind']==bind and row['key']==list(k)
        else:
            # The neighbouring PBMC gap must be the same op, within 50 normalized bp at start and within 10 bp in length.
            region=positions.get((path,o),[]);sl=slice(bisect.bisect_left(region,p-50),bisect.bisect_right(region,p+50));other=[v for _,v in near[path,o][sl] if abs(v[3]-n)<=10];nn=set().union(*(g['N'][v]['names'] for v in other))
            row={'id':eid,'key':k,'bind':bind,'CIGAR_templates_T':len(z['names']),'CIGAR_starts_T':len(z['starts']),'CIGAR_templates_N':0,'similar_neighbouring_CIGAR_N_templates':len(nn),'raw_to_leftmost_max_shift_T':max(z['raw_cuts'])-p}
            if not ok:row['tier']='uncertain_reference_or_edge'
            else:
                refs={'join':[lit[audit_all.canon(s)] for s in w],'flanks':[lit[audit_all.canon(s)] for s in fl]};row['literal_counts']=refs
                q={r:ck.exact_hits(bam,key,w,ref) for r,bam in bams.items()};names,div,starts=hq_literal_names(bams['T'],src['T'],k,w[0]);inter=len(names&z['names']);assert len(names)<=q['T']['q20_exact_templates'][0] and inter<=len(z['names']);row.update(local=q,HQ_word_T=len(names),HQ_word_T_sequences=div,HQ_word_T_starts=starts,HQ_word_and_gap_T=inter,HQ_word_or_gap_T=len(names|z['names']))
                checks={'unique_GRCh38_flanks':all(x.get('GRCh38#0',0)==1 for x in refs['flanks']),'no_panel_join':not any(refs['join']),'normal_min20_both_ends':all(d['width']==20 and d['min']>=20 for d in q['N']['depth_20bp_by_end']),'no_PBMC_exact_or_nearby_gap':not any(q['N']['q20_exact_templates']) and not nn,'same_tumour_templates_spell_alt':min(inter,div,starts)>=2};row['checks']=checks
                if all(checks.values()):row['tier']='aligned_gap_and_literal_supported'
                elif not checks['unique_GRCh38_flanks'] or not checks['no_panel_join']:row['tier']='ambiguous_or_reference_allele'
                elif not checks['no_PBMC_exact_or_nearby_gap']:row['tier']='PBMC_local_evidence_or_related_gap'
                elif not checks['normal_min20_both_ends']:row['tier']='limited_PBMC_opportunity'
                else:row['tier']='no_specific_multi_template_literal_confirmation'
            put(dst,row,0o600)
        seals[eid]=st.sha(dst);tiers[row['tier']]+=1
        if row['tier']=='aligned_gap_and_literal_supported':
            # No patient-derived sequence, read name, or germline variant inventory in aggregate.
            ann=ck.annotated({'end1':key[0],'end2':key[1]},at);supported.append({'id':eid,'chr':path.split('#',2)[2],'cut0':p,'op':o,'length':n,'genes1':ann['genes1'],'genes2':ann['genes2'],'distinct_CIGAR_templates_T_N':[row['CIGAR_templates_T'],0],'local_HQ_word_T':row['HQ_word_T'],'word_and_CIGAR_T':row['HQ_word_and_gap_T'],'union_T':row['HQ_word_or_gap_T'],'local_exact_word_N':row['local']['N']['q20_exact_templates'],'min_PBMC_depth':[v['min'] for v in row['local']['N']['depth_20bp_by_end']]})
    assert sum(tiers.values())==len(chosen);put(root/'complete.json',{'config_sha256':bind,'frozen_sha256':st.sha(root/'frozen.json'),'audited':seals},0o600);out={'configuration_sha256':bind,'private_complete_sha256':st.sha(root/'complete.json'),'input_opportunity_sha256':summary['complete_sha256'],'raw_eligible_operations':opcounts,'normalized_exact_models':fate,'audit_tiers':tiers,'strict_audited_models':len(chosen),'aligned_gap_and_literal_supported':supported,'scope':'Alignment-only >=50 bp I/D on 24 GRCh38 nuclear chromosomes with immediate 20-bp Q20 alignment flanks. Same WGS check, not independent material or a graph vote. Cannot estimate total SV burden or long novel insertions. A recurrent normalized CIGAR without a matching normal CIGAR is not by itself evidence of somatic origin.'};put(O/'aligned-gap-summary.json',out,0o644);print('ALIGNED I/D MATCHED REVIEW COMPLETE (separate from SYNG splits)',flush=True);held.close()

if __name__=='__main__':main()
