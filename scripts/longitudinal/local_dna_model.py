#!/usr/bin/env python3
"""Read-first local de Bruijn assembly and independent base/pair checks of the paired-WGS target nomination. No patient reads leave the host."""
import collections as co,csv,hashlib,json,os,subprocess as sp,tempfile,sys
from pathlib import Path
import markers
from prepare_cd import prepare

R=Path('/moosefs/erikg/fgfr3-tacc3');H=R/'scratch/longitudinal-v1/host-private';O=R/'results/longitudinal-v1';S=H/'dna-v1';REF=R/'indexes/syng/chm13-grch38-flnc-v1/inputs/references.fa';FAI=H/'reference-only.fai';RC=lambda s:s.translate(str.maketrans('ACGTN','TGCAN'))[::-1];sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();J=lambda p:json.loads(p.read_bytes());tsv=lambda p:list(csv.DictReader(p.open(),delimiter='\t'))

def graph(data,k,minimum):
    counts=co.Counter()
    for recs in data.values():
        edges=set()
        for rec in recs:
            s=rec[3]; edges.update(w for i in range(len(s)-k+1) if 'N' not in (w:=s[i:i+k]))
        counts.update(edges | {RC(w) for w in edges}) # at most one vote per template per edge
    outgoing=co.defaultdict(list);incoming=co.Counter();kept={w for w,n in counts.items() if n>=minimum}
    for w in kept:outgoing[w[:-1]].append(w);incoming[w[1:]]+=1
    seen=set(); out=[]
    for w in sorted(kept):
        if w in seen or (len(outgoing[w[:-1]])==1 and incoming[w[:-1]]==1):continue
        path=[w];seen.add(w);v=w[1:]
        while incoming[v]==len(outgoing[v])==1:
            z=outgoing[v][0]
            if z in seen:break
            seen.add(z);path.append(z[-1]);v=z[1:]
        out.append(''.join(path))
    return out,len(kept),len(kept-seen)

def representations(u,fa,ta,lo):
    # fa/ta each centered on nominal F-cut and T-cut: enumerate exact prefix | novel | suffix partitions.
    # Require both terminal arms >=20bp and search both oriented ends within +/-18 of supplied SA cluster.
    left=[];right=[]
    for n in range(20,len(u)-19):
        for offset in range(-18,19):
            i=lo+offset
            if i>=n and fa[i-n:i]==u[:n]:left.append((n,offset))
            if ta[i:i+n]==u[-n:]:right.append((n,offset))
    candidates=[(len(u)-l-r,l,x,y,u[l:len(u)-r]) for l,x in left for r,y in right if l+r<=len(u)]
    if not candidates:return []
    best=min(v[0] for v in candidates);return sorted(x for x in candidates if x[0]==best)

def normseq(seq,qual):
    if seq=='*' or qual=='*':return ''
    assert len(seq)==len(qual);return ''.join(b if b in 'ACGT' and ord(q)>=53 else 'N' for b,q in zip(seq,qual))

def collect(bam,fg,ta,radius=900):
    d=co.defaultdict(list);cmd=['samtools','view','-M','-F','3844','-q','20',bam,*[f'4:{p-radius+1}-{p+radius}' for p in sorted([fg,ta])]]
    with sp.Popen(cmd,stdout=sp.PIPE,text=True) as proc:
        for l in proc.stdout:
            t=l.rstrip('\n').split('\t');flag=int(t[1]);start=int(t[3])-1;seq=normseq(t[9],t[10]);span=sum(int(n) for n,op in __import__('re').findall(r'(\d+)([MIDNSHP=X])',t[5]) if op in 'MDN=X');d[t[0]].append((flag,start,start+span,seq))
        if proc.wait():raise RuntimeError('regional BAM fetch failed')
    return d

def votes(data,words):
    pats=set(words)|{RC(w) for w in words};return {name for name,recs in data.items() if any(w in s for _,_,_,s in recs for w in pats)}

def outward_pairs(data,fg,ta):
    out=set()
    for name,rs in data.items():
        for f,x,y,_ in rs:
            if not(f&1) or f&16 or not(0<=fg-x<=900 and y<=fg+15):continue
            for g,u,v,_ in rs:
                if not g&16 or (f&192)==(g&192) or not(u>=ta-15 and 0<=v-ta<=900):continue
                if fg-x+v-ta<=1000:out.add(name)
    return out

def exact_inventory(words):
    # Count overlapping hits across chunk/FASTA line boundaries, both strands, per assembly.
    entries=markers.read_fai(FAI); maximum=max(map(len,words.values()));ans={k:{'GRCh38':0,'CHM13':0} for k in words};pats={k:{v.encode(),RC(v).encode()} for k,v in words.items()}
    with REF.open('rb') as f:
        for entry in entries.values():
            asm=entry.name.split('#')[0];assert asm in ('CHM13','GRCh38');n=entry.length;raw=(n-1)//entry.line_bases*entry.line_width+(n-1)%entry.line_bases+1;f.seek(entry.offset);t=b'';nb=0
            while raw:
                x=f.read(min(raw,8<<20));assert x;raw-=len(x);s=x.translate(None,b'\r\n').upper();nb+=len(s);q=t+s
                for k,vs in pats.items():
                    for v in vs:
                        i=q.find(v,max(0,len(t)-len(v)+1))
                        while i!=-1:ans[k][asm]+=1;i=q.find(v,i+1)
                t=q[-(maximum-1):]
            assert nb==n
    return ans

def local_model(data,fg,ta,fetch):
    radius=420;fa=fetch(fg-radius,fg+radius);tr=fetch(ta-radius,ta+radius);la=fa[radius-39:radius-16];ra=tr[radius+16:radius+39];assembled=[];ledger=[]
    for k in (41,51,63):
        unitigs,edges,cyclic=graph(data['T'],k,3);u=sorted({s for s in unitigs if la in s and ra in s and s.index(la)<s.index(ra)});ledger.append(dict(edge_length=k,minimum_templates=3,retained_edges=edges,unitigs=len(unitigs),untraversed_cycle_edges=cyclic,oriented_both_anchor_unitigs=len(u),lengths=list(map(len,u))))
        for s in u:assembled.append((k,s))
    if not assembled:return dict(state='no_spanning_unitig',assembly=ledger),{}
    rep_sets=[];details=[];chosen=None
    for k,s in assembled:
        parts=representations(s,fa,tr,radius)
        if not parts:return dict(state='unresolved_unitig_ends',assembly=ledger),{}
        cs={(fg+x,ta+y,ins) for n,l,x,y,ins in parts};rep_sets.append(cs);details.append((k,s,parts))
    if len({frozenset(x) for x in rep_sets})>1:return dict(state='competing_unitig_models',assembly=ledger),{}
    k,s,parts=max(details,key=lambda x:len(x[1]));cuts=sorted(rep_sets[0]);minl=min(p[1] for p in parts);maxl=max(p[1]+len(p[4]) for p in parts);mid=(minl+maxl)//2;word=s[mid-31:mid+32];assert len(word)==63 and minl-mid+31>=20 and mid+32-maxl>=20
    fx,ty,ins=cuts[-1];left=fetch(fx-32,fx+31);right=fetch(ty-32,ty+31);assert word not in (left,right,RC(left),RC(right));out={};
    for sample,d in data.items():
        a=votes(d,[word]);p=outward_pairs(d,fg,ta);out[sample]=dict(templates_in_two_windows=len(d),exact_DNA63_Q20=len(a),distinct_DNA63_supporting_mate_sequences=len({seq for id in a for _,_,_,seq in d[id] if word in seq or RC(word) in seq}),oriented_outward_templates=len(p),both_exact_and_outward=len(a&p),union_templates=len(a|p),intact_F_Q20=votes(d,[left]).__len__(),intact_T_Q20=len(votes(d,[right])))
    # Compare observed RNA to a spliced derivative. No inferred DNA sequence is supplied to the assembler.
    profile=J(R/'results/syng-flnc-v1/junction/junction.json');rna=profile['modal_nt'];lpre=fetch(fx-180,fx);derivative=lpre+ins+fetch(ty,ty+20000);anchors=[];start=derivative.find(rna[:32]);splice=[]
    while start>=0:
        for i in range(32,len(rna)-19):
            if derivative[start:start+i]!=rna[:i]:break
            j=derivative.find(rna[i:],start+i+20)
            while j!=-1:
                d=start+i;accept=j
                if d>=len(lpre)+len(ins) and derivative[d:d+2] in ('GT','GC','AT') and derivative[accept-2:accept] in ('AG','AC'):
                    splice.append(dict(RNA_prefix_nt=i,genomic_donor_interbase0=ty+d-len(lpre)-len(ins),acceptor_interbase0=ty+j-len(lpre)-len(ins),splice_motif=derivative[d:d+2]+'-'+derivative[j-2:j]))
                j=derivative.find(rna[i:],j+1)
        start=derivative.find(rna[:32],start+1)
    p=dict(state='read_assembled',assembly=ledger,cross_k_same_cut_models=len(set(x[0] for x in assembled)),unitig_sha256=hashlib.sha256(s.encode()).hexdigest(),equivalent_GRCh38_interbase_pairs=[[f,t] for f,t,_ in cuts],unassigned_DNA_insert_lengths=sorted({len(x[2]) for x in cuts}),shared_reference_bases=fetch(cuts[0][0],cuts[-1][0]),counts=out,RNA_spliced_derivative_models=splice)
    return p,dict(DNA_bridge=word,FGFR3_arm=fa[radius-50:radius-10],TACC3_arm=tr[radius+10:radius+50],full_unitig=s)

def fixture():
    import random
    rng=random.Random(41);s=''.join(rng.choices('ACGT',k=4000));fg,ta=2600,900;s=s[:ta]+s[fg-4:fg]+s[ta+4:];der=s[fg-150:fg]+s[ta+4:ta+154];d={str(i):[(0,0,0,der[i:i+100])] for i in range(201)};us,_,_=graph(d,41,3);assert any(der[115:185] in u for u in us);f=s[fg-420:fg+420];t=s[ta-420:ta+420];p=representations(der[100:200],f,t,420);assert p and all(x[0]==0 for x in p) and (fg,ta+4,'') in [(fg+x,ta+y,z) for _,_,x,y,z in p]

def main():
    os.umask(0o077);assert Path(os.environ['TMPDIR'])==H;fixture();assert prepare()['dna']=='run';sc=S/'scout';receipt=J(sc/'receipt.json');assert all(sha(sc/k)==v for k,v in receipt['outputs'].items());sel=[r for r in tsv(sc/'clusters.tsv') if r['locus_label']=='inter_arm' and int(r['tumour_templates'])>=2 and int(r['tumour_start_proxies'])>=2];regions=J(O/'controls-v1/regions.json');wgs=J(H/'inputs.json')['wgs'];out=[];queries={};entry=markers.read_fai(FAI)['GRCh38#0#chr4']
    with REF.open('rb') as reference:
        fetch=lambda a,b:markers.fetch_interval(reference,entry,a+1,b)
        for r in sel:
            ends=[(int(r['pos'+str(i)]),r['side'+str(i)]) for i in (1,2)];(fg,fs),=[e for e in ends if regions['arm1'][0]<=e[0]<=regions['arm1'][1]];(ta,ts),=[e for e in ends if regions['arm2'][0]<=e[0]<=regions['arm2'][1]];obs=dict(cluster_id=r['cluster_id'],SA_templates_T=int(r['tumour_templates']),SA_templates_N=int(r['normal_templates']),oriented_SA_cuts=ends,SA_distinct_start_proxy_T=int(r['tumour_start_proxies']),SA_query_gap_min=int(r['gap_min']),SA_query_gap_max=int(r['gap_max']),cut_depths=[{k:x[k] for k in ('sample','interbase0','status','n_positions','mean','min')} for x in tsv(sc/'depth-by-end.tsv') if x['cluster_id']==r['cluster_id']]);
            if (fs,ts)==('lower','higher'):
                data={t:collect(wgs[t]['bam'],fg,ta) for t in ('T','N')};model,qs=local_model(data,fg,ta,fetch);obs.update(model);queries.update({r['cluster_id']+'_'+k:v for k,v in qs.items()})
            else:obs['state']='other_orientation_requires_separate_review'
            out.append(obs)
    counts=exact_inventory(queries) if queries else {};dest=O/'D-dna-v1';dest.mkdir(mode=0o755,exist_ok=True);dest.chmod(0o755);p=dest/'local-model.json';assert not p.exists();data=dict(assembly='GRCh38',basis='reference-free local unitigs selected AFTER assembly by flanks, HQ primary mapped reads locally recruited; conditional not genome-wide',scout_sha256=sha(sc/'receipt.json'),script_sha256=sha(Path(__file__)),total_clusters=J(sc/'qc.json')['clusters']['total'],between_arm_clusters_all=sum(r['locus_label']=='inter_arm' for r in tsv(sc/'clusters.tsv')),candidates=out,reference_exact_counts=counts,note='Four evidence types overlap: SA, assembled k-mers, exact same-read DNA bridge, and outward-facing pairs; do not sum. Copy number or tandem duplication mechanism not proven by a local adjacency.');tmp=p.with_suffix('.new');tmp.write_text(json.dumps(data,indent=2)+'\n');tmp.chmod(0o644);tmp.rename(p);print('LOCAL ASSEMBLY VERIFIED',len(out),'candidates; states',[r['state'] for r in out],flush=True)
if __name__=='__main__':main()
