#!/usr/bin/env python3
"""Post-freeze, bounded DNA audit. Check only tumour-nominated DNA models; no RNA query or patient sequence leaves the host.
Independent local *method* on the same WGS: exact unfiltered words, both-sample recruitment and base-quality depth at both ends.
Does not test ordinary paths across all of HPRC or establish spatial distribution, driver status or isoform.
"""
import collections, gzip, hashlib, json, os, subprocess as sp, sys, tempfile
from pathlib import Path
import pilot,refine,streams as st

def literal_counts(f,words,block=1<<22):
    # Scan every possible start on every public path. Never bridge FASTA records; include both strands once.
    words=set(words);seqs={x.upper().encode():x for x in words};pats={w:tuple({w,refine.rc(w.decode()).encode()}) for w in seqs};maxlen=max(map(len,pats));cnt={v:collections.Counter() for v in words}
    for n,(L,off,lb,lw) in f.d.items():
        axis=n.rsplit('#',1)[0];at=lambda p:off+p//lb*lw+p%lb
        for lo in range(0,L,block):
            hi=min(L,lo+block);end=min(L,hi+maxlen-1);raw=os.pread(f.f.fileno(),at(end-1)-at(lo)+1,at(lo));b=raw.replace(b'\n',b'').replace(b'\r',b'').upper();assert len(b)==end-lo
            for w,orient in pats.items():
                for t in orient:
                    p=b.find(t)
                    while 0<=p<hi-lo:cnt[seqs[w]][axis]+=1;p=b.find(t,p+1)
    return cnt

def flank(f,e,left,w):
    n,a,s=e
    if left:return f.segment(n,a-w,a) if s=='L' else refine.rc(f.segment(n,a,a+w))
    return f.segment(n,a,a+w) if s=='R' else refine.rc(f.segment(n,a-w,a))

def exact_hits(bam,k,seqs,f):
    regs=[];depth=[];header=st.bam_lengths(bam)
    for n,p,side in k[:2]:
        assert n.startswith('GRCh38#0#');L=f.d[n][0];c=st.native_contig(n.split('#',2)[2],L,header);lo,hi=max(0,p-1000),min(L,p+1000);regs.append(f'{c}:{lo+1}-{hi}')
        lo,hi=max(0,p-10),min(L,p+10);raw=sp.check_output(['samtools','depth','-a','-s','-G','3840','-q','20','-Q','20','-r',f'{c}:{lo+1}-{hi}',str(bam)],text=True);z={int(y[1]):int(y[2]) for y in (s.split('\t') for s in raw.splitlines()) if y[0]==c};assert set(z)<=set(range(lo+1,hi+1));v=[z.get(i,0) for i in range(lo+1,hi+1)];depth.append({'width':hi-lo,'min':min(v),'mean':round(sum(v)/len(v),2)})
    names=[set() for _ in seqs];starts=[set() for _ in seqs];div=[set() for _ in seqs];scanned=0
    proc=sp.Popen(['samtools','view','-@','2','-M','-F','3840',str(bam),*regs],stdout=sp.PIPE,text=True)
    try:
        for s in proc.stdout:
            x=s.rstrip('\n').split('\t',11);seq=x[9];qual=x[10];scanned+=1
            if seq=='*' or qual=='*':continue
            assert len(seq)==len(qual)
            for j,word in enumerate(seqs):
                for w in {word,refine.rc(word)}:
                    p=seq.find(w)
                    while p>=0:
                        if min(qual[p:p+len(w)])>='5':names[j].add(x[0]);starts[j].add((x[2],x[3],int(x[1])&0x10));div[j].add(min(seq,refine.rc(seq)));break
                        p=seq.find(w,p+1)
    finally:proc.stdout.close();status=proc.wait()
    if status:raise RuntimeError(f'local BAM recruitment failed: {status}')
    return dict(recruited_primary_records=scanned,depth_20bp_by_end=depth,q20_exact_templates=[len(z) for z in names],distinct_starts=[len(z) for z in starts],distinct_mate_sequences=[len(z) for z in div])

def transcript_labels(rows):
    # One actual transcript must span the retained base. Union overlapping isoforms, never the gap
    # between unrelated copies sharing a symbol (e.g. Y_RNA). This is positional, not expression.
    spans=collections.defaultdict(set)
    for line in rows:
        x=line.rstrip('\n').split('\t');assert len(x)==16 and x[3] in ('+','-')
        spans[x[2],x[12],x[3]].add((int(x[4]),int(x[5])))
    by_chr=collections.defaultdict(list)
    for (c,n,s),segments in spans.items():
        merged=[]
        for lo,hi in sorted(segments):
            assert lo<hi
            if merged and lo<=merged[-1][1]:merged[-1][1]=max(merged[-1][1],hi)
            else:merged.append([lo,hi])
        by_chr[c].extend((lo,hi,n,s) for lo,hi in merged)
    def at(end):
        path,p,side=end;assert path.startswith('GRCh38#0#') and side in ('L','R');q=p-(side=='L')
        return sorted((n,s) for lo,hi,n,s in by_chr[path.split('#',2)[2]] if lo<=q<hi)
    return at

def annotated(row,at):
    r=dict(row);a,b=r['end1'],r['end2'];x,y=at(a),at(b);r['genes1']=sorted({n for n,s in x});r['genes2']=sorted({n for n,s in y})
    retained_five=lambda end,strand:(end[2]=='L')==(strand=='+')
    compatible=set()
    for g,s in x:
        for h,t in y:
            u,v=retained_five(a,s),retained_five(b,t)
            if g!=h and u!=v:compatible.add((g,h) if u else (h,g))
    r['orientation_compatible_5prime_3prime_gene_pairs']=sorted(compatible)
    return r

def select(units):
    comp=st.PUBLIC/'public-gencode37/comp.gz';assert st.sha(comp)=='ad58c411b78a113aba68509cf4cba569815d17617dc902d768c0f3283be2e9ad'
    with gzip.open(comp,'rt') as f:labels=transcript_labels(f)
    by_id={};sources=collections.defaultdict(set)
    for u in units:
        rec=st.PUBLIC/'pilot-v1'/f'{u}.json';assert rec.is_file();assert json.loads(rec.read_bytes())['unit']==u
        for x in json.loads((st.PRIVATE/f'candidates-{u}.json').read_bytes()):
            r=x['row'];eid=r['id'];
            if r['T_distinct_templates']<3 or r['N_distinct_templates_discovery_stream'] or min(r['T_distinct_alignment_start_proxies'],r['T_distinct_mate_sequences'])<2 or 'unplaced_or_other_path' in r['class']:continue
            x={**x,'row':annotated(r,labels)}
            if eid in by_id:assert by_id[eid]['key']==x['key']
            if eid not in by_id or r['T_distinct_templates']>by_id[eid]['row']['T_distinct_templates']:by_id[eid]=x
            sources[eid].add(u)
    order=sorted(by_id.values(),key=lambda x:(-x['row']['T_distinct_templates'],x['row']['id']));groups=[[],[],[],[]]
    for x in order:
        g,h=map(set,(x['row']['genes1'],x['row']['genes2']));gn=bool(g-h and h-g);trans='trans' in x['row']['class'];groups[(0 if gn else 2)+(0 if trans else 1)].append(x)
    # Give both trans and cis, annotated and unannotated events a chance. Excludes normal-only and singleton events. No named RNA lead used.
    chosen=[]
    for i,g in enumerate(groups):chosen.extend(g[:(4 if i<2 else 1)])
    for x in order:
        if len(chosen)>=10:break
        if x not in chosen:chosen.append(x)
    return sorted(chosen,key=lambda x:x['row']['id']),sources

def replay_shortlist(units,chosen,f):
    evidence=collections.defaultdict(dict);pins={}
    for u in units:
        summary=st.PUBLIC/f'pilot-v1/{u}.json';j=json.loads(summary.read_bytes());pins[u]={'summary_sha256':st.sha(summary),'candidate_table_sha256':st.sha(st.PRIVATE/f'candidates-{u}.json')}
        for role in ('T','N'):
            d=st.PRIVATE/f'scan-{u}-{role}';r=d/'receipt.json';assert st.sha(r)==j['sample_checkpoint_sha256'][role];obj=json.loads(r.read_bytes());assert all(st.sha(d/k)==v for k,v in obj['sha256'].items());obs,_=refine.observe(d/'run',f)
            for x in chosen:
                a,b,ins=x['key'];m=obs.get((tuple(a),tuple(b),ins),{});evidence[x['row']['id']].setdefault(u,{})[role]=[len(m.get(col,())) for col in ('names','seqs','starts')]
    for x in chosen:
        row=x['row'];assert any(roles['T']==[row[k] for k in ('T_distinct_templates','T_distinct_mate_sequences','T_distinct_alignment_start_proxies')] and roles['N'][0]==row['N_distinct_templates_discovery_stream'] for roles in evidence[row['id']].values())
    return evidence,pins

def main():
    os.umask(0o077);assert st.gate();units=sys.argv[1:];assert units and set(units)<=set(('prefix','survey12','survey19','control4')) and len(units)==len(set(units));assert json.loads((st.PUBLIC/'pilot-v1/control4.json').read_bytes())['gate_passed'];final=st.PUBLIC/'pilot-v1'/('audit-'+'-'.join(units)+'.json');assert not final.exists()
    f=refine.Fasta(pilot.W/'inputs/paths.fa');chosen,sources=select(units);replayed,pins=replay_shortlist(units,chosen,f);rows=[];pending=[]
    for x in chosen:
        a,b,ins=x['key'];k=tuple(a),tuple(b),ins;r=x['row'];assert pilot.event_id(k)==r['id'];jn=[refine.junction_word(f,k,w) for w in (22,33)];fl=[flank(f,k[0],True,40),flank(f,k[1],False,40)];
        if any(set(w)-set('ACGT') for w in jn+fl):continue
        pending.append((k,r,jn,fl))
    literal=literal_counts(f,{w for k,r,jn,fl in pending for w in jn+fl}) if pending else {};bams={r:st.sources(r)[0] for r in ('T','N')}
    for k,r,jn,fl in pending:
        # No read IDs or patient sequences in aggregate.
        try:q={t:exact_hits(bam,k,jn,f) for t,bam in bams.items()}
        except st.ContigBindingError:
            rows.append(dict(discovery=r,observed_units=sorted(sources[r['id']]),status='not assessable: missing, ambiguous or incompatible BAM path'));continue
        ref={s:[dict(literal[w]) for w in vals] for s,vals in [('join',jn),('flank',fl)]};op=all(y['min']>=20 for y in q['N']['depth_20bp_by_end']);unique=all(literal[w].get('GRCh38#0',0)==1 for w in fl);absent=not literal[jn[0]];support=(q['T']['q20_exact_templates'][0]>=2 and q['T']['distinct_mate_sequences'][0]>=2 and q['T']['distinct_starts'][0]>=2 and q['N']['q20_exact_templates'][0]==0)
        rows.append(dict(discovery=r,observed_units=sorted(sources[r['id']]),literal_public_panel_counts=ref,local_WGS=q,normal_opportunity_gate=op,unique_GRCh38_flanks=unique,short_word_absent_from_four_assemblies=absent,replayed_discovery_by_unit_T_N_names_sequences_starts=replayed[r['id']],status='tumour-enriched DNA adjacency for review' if op and unique and absent and support and all(z['N'][0]==0 for z in replayed[r['id']].values()) else 'unresolved / not sufficiently specific'))
    rec={'units':units,'input_receipts':pins,'limit':10,'rule':'recurrent T-nominated split, gene-label/class stratified, no RNA shortlist; discovery counts are not summed across overlapping units','annotation':'retained base at representative cut must lie in an actual GENCODE v37 transcript span, no distant same-symbol gap filling; strand compatibility is not evidence of transcription','exact_join_flank_widths':[22,33],'public_flank_uniqueness_width':40,'output':rows,'code_sha256':st.sha(__file__),'limit_of_inference':'same WGS as discovery; local BAM retrieval only; not an independent specimen, complete pangenome or clinical call'}
    tmp=final.with_suffix('.json.part');tmp.write_text(json.dumps(rec,indent=2)+'\n');tmp.chmod(0o644);tmp.rename(final);print(f'DNA candidate audit: {len(rows)} reviewed. Do not equate a gene overlap with a translated fusion.',flush=True)
if __name__=='__main__':main()
