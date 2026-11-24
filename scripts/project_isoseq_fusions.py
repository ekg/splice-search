#!/usr/bin/env python3
"""Project CHM13 GFF3 exon intervals through a validated syng and compare local junction evidence.

Run after build_isoseq_syng.sh, prepare_chm13_annotation.py and isoseq_junction_probes.py.
Products are published together; the source annotation is never overwritten.
"""
import csv
import gzip
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path
from urllib.parse import quote

READ='CDC001_AprFemur_FLNC#0#'
SRC='CHM13#0#chr4'
G38='GRCh38#0#chr4'
SAFE='.:^*$@!+_?-|'
RC=str.maketrans('ACGTN','TGCAN')


def rows_in(path, header=False):
    with path.open() as f:
        yield from (csv.DictReader if header else csv.reader)(f,delimiter='\t')


def exons(bed, source=SRC):
    out={}
    for path,s,e,name,_,st in rows_in(bed):
        assert name not in out and st in '+-' and path==source
        out[name]=(path,int(s),int(e),name.split('.')[0],st)
    return out


def getseq(fasta, ix, path, s, e):
    n,ofs,bases,width=ix[path]; assert 0<=s<e<=n
    def off(p):return ofs+p//bases*width+p%bases
    fasta.seek(off(s)); seq=b''.join(fasta.read(off(e-1)+1-off(s)).split()).decode().upper(); assert len(seq)==e-s
    return seq


def gene_strand(feature, mapping):
    if feature not in ('+','-') or mapping not in ('+','-'): raise ValueError('unknown strand')
    return '+' if feature==mapping else '-'


def arm_order(hits):
    f,t=hits.get('FGFR3',()),hits.get('TACC3',())
    if not f or not t:return 'one_parent_only' if f or t else 'no_projected_exon'
    ordered={s for a,b,s in f for c,d,u in t if s==u and ((s=='+' and b<=c) or (s=='-' and d<=a))}
    return {'+':'ordered_plus','-':'ordered_minus','+-':'ordered_both_strands','':'two_parents_not_ordered'}[''.join(sorted(ordered))]


def report(stage, annotation, junction, probes, source=SRC, grch38=G38):
    features=exons(annotation/'fusion-exons.bed',source); read_exons=defaultdict(lambda:defaultdict(set)); counts=defaultdict(lambda:defaultdict(set)); support=defaultdict(lambda:defaultdict(set)); originals=defaultdict(set); graph_orients=defaultdict(set)
    with gzip.open(stage/'projected-exons.gff3.gz','wt',compresslevel=1) as g, (stage/'exons.bedpe').open() as rows:
        print('##gff-version 3',file=g)
        for i,r in enumerate(csv.reader(rows,delimiter='\t'),1):
            path,a,b,src,s,e,q,_,strand = r[:9]; a,b,s,e=map(int,(a,b,s,e)); p,s0,e0,gene,fs=features[q]
            # impg syng BEDPE cols 1-3 are the projected homolog; 4-6 are the INPUT window,
            # not CIGAR-aligned source offsets. Never infer percent identity from its NaN tags.
            assert (src,s,e)==(p,s0,e0) and 0<=a<b
            if path==source and a==s and b==e:continue  # implicit identity row
            if path.startswith(READ):kind='flnc'
            elif path==grch38:kind='grch38_chr4'
            elif path.startswith(('GRCh38#','CHM13#')):kind='other_reference'
            else:raise ValueError(f'Unexpected graph path: {path}')
            st=gene_strand(fs,strand); counts[q][kind].add(path)
            if kind=='flnc':read_exons[path][gene].add((a,b,st))
            attrs=f'ID=syng-match-{i};Name={quote(q,safe=SAFE)};source_exon_query={quote(q,safe=SAFE)};gene_symbol={gene};relative_strand={strand}'
            # A projected interval is a nucleotide_match, not a transferred CDS, phase, or whole transcript.
            print(quote(path,safe=SAFE),'impg-syng','nucleotide_match',a+1,b,'.',st,'.',attrs,sep='\t',file=g)
    for g in ('FGFR3','TACC3'):
        if not any(counts[k]['grch38_chr4'] for k in features if features[k][3]==g):raise ValueError(f'No expected GRCh38 chr4 positive control for {g}')
    for r in rows_in(junction/'exact-probe-reads.tsv',header=True):
        k,p,st=r['probe'],r['graph_path'],r['strand'];assert k in probes and p.startswith(READ); support[k]['whole_probe_FLNC'].add(p); originals[p].add(k)
    for r in rows_in(stage/'junction.paf'):
        key,ql,s,e,st,path,n,a,b=r[:9]; k=key.split('@')[0]; s,e,a,b,ql,n=map(int,(s,e,a,b,ql,n)); assert ql==(63 if '@' in key else len(probes[k])) and 0<=s<e<=ql and 0<=a<b<=n
        assert any(x=='sk:i:63' for x in r[12:]); assert st in ('+','-')
        kind='syncmer_FLNC' if path.startswith(READ) else 'reference_path'; support[k][kind].add(path)
        if kind=='syncmer_FLNC':graph_orients[(path,k)].add(st)
    node_ids=defaultdict(set)
    for r in rows_in(stage/'features-and-junctions.gaf'):
        assert 'sk:i:63' in r[12:]; ids=re.findall(r'[<>](\d+)',r[5]);assert len(ids)==int(next(x[5:] for x in r[12:] if x.startswith('an:i:')))
        node_ids[r[0].split('@')[0]].update(ids)
    nodes={k:len(v) for k,v in node_ids.items()}
    with (stage/'exon-coverage.tsv').open('w') as f:
        print('query\tgene\texon_bp\tsyncmer_nodes_in_feature_query\tn_flnc_paths\tn_grch38_chr4_paths\tn_other_ref_paths',file=f)
        for k,(_,s,e,g,_) in features.items():print(k,g,e-s,nodes.get(k,0),*(len(counts[k][c]) for c in ('flnc','grch38_chr4','other_reference')),sep='\t',file=f)
    levels=Counter();union=set(read_exons)|set(originals)|{p for p,_ in graph_orients}; orientations=defaultdict(set)
    for (p,k),v in graph_orients.items():orientations[p].add(k+':'+''.join(sorted(v)))
    summary={}
    with (stage/'junction-coverage.tsv').open('w') as f:
        print('probe\tgraph_nodes\tsyncmer_FLNC_paths\texact_whole_probe_FLNC_paths\tboth\tgraph_only\texact_only\tdistinct_reference_paths_with_syncmer',file=f)
        for k in probes:
            sy,ex=support[k]['syncmer_FLNC'],support[k]['whole_probe_FLNC'];refs=support[k]['reference_path'];summary[k]=dict(nodes=nodes.get(k,0),syncmer_paths=len(sy),whole_probe_paths=len(ex),both=len(sy&ex),references=sorted(refs))
            print(k,nodes.get(k,0),len(sy),len(ex),len(sy&ex),len(sy-ex),len(ex-sy),len(refs),sep='\t',file=f)
    with (stage/'read-evidence.tsv').open('w') as f:
        print('graph_path\tpacbio_qname\texon_evidence\tfgfr3_projected_intervals\ttacc3_projected_intervals\tsyncmer_probes_and_strands\texact_whole_probes',file=f)
        for p in sorted(union):
            hits=read_exons[p];lev=arm_order(hits);levels[lev]+=1
            def enc(g):return ','.join(f'{a}-{b}:{s}' for a,b,s in sorted(hits.get(g,()))) or '.'
            print(p,p[len(READ):],lev,enc('FGFR3'),enc('TACC3'),','.join(sorted(orientations[p])) or '.',','.join(sorted(originals[p])) or '.',sep='\t',file=f)
    return dict(exon_queries=len(features),exon_evidence_within_evidence_union=dict(levels),probes=summary,coordinate_conventions='GFF3 one-based inclusive; BEDPE/PAF/TSV intervals zero-based half-open. GAFs list exact shared syncmers, not base alignments.')


def run(root, base=None, out=None, source=SRC, grch38=G38, scope='all FLNC paths'):
    os.umask(0o022);base=base or root/'indexes/syng/chm13-grch38-flnc-v1'; inp=base/'inputs';out=out or root/'results/syng-flnc-v1';anno=out/'annotation';j=out/'junction';dest=out/'projection';idx=base/'graph/pan';tmp=root/'scratch/isoseq-syng';os.environ.update(TMPDIR=str(tmp),RAYON_NUM_THREADS='8',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1'); assert tmp.is_dir()
    assert subprocess.check_output(['findmnt','-n','-o','TARGET','-T',str(out)],text=True).strip()=='/moosefs'
    if dest.exists():raise FileExistsError('Not replacing a published projection')
    vc=json.loads((base/'graph/validation.json').read_text());pc=json.loads((inp/'path-counts.json').read_text());js=json.loads((j/'junction.json').read_text());assert vc['paths_checked_in_input_order']==pc['ref_contigs']+pc['flnc_paths']
    if scope=='all FLNC paths': assert js['flnc_scanned']==pc['flnc_paths']
    else: assert scope.startswith('locus pilot') and js['flnc_scanned']>=pc['flnc_paths']
    af=json.loads((anno/'annotation.json').read_text()); features=exons(anno/'fusion-exons.bed',source);assert af['distinct_query_exons']==len(features)
    stage=Path(tempfile.mkdtemp(prefix='.projection-',dir=out));stage.chmod(0o755);fai={x[0]:list(map(int,x[1:5])) for line in (anno/'references.fa.fai').read_text().splitlines() if (x:=line.split('\t'))}
    probes={};it=iter((j/'junction-probes.fa').read_text().splitlines());
    for h in it:assert h.startswith('>');probes[h[1:]]=next(it)
    # Also query every 63-nt crossing window. In isolation, the best syncmer orientation
    # of the entire probe can favour one read orientation. Counts are unions by molecule.
    with (stage/'junction-tiles.fa').open('w') as f:
        for k,q in probes.items():
            print('>'+k,q,sep='\n',file=f)
            for pos in range(len(q)-62): print(f'>{k}@{pos}',q[pos:pos+63],sep='\n',file=f)
    with (inp/'references.fa').open('rb') as rf,(stage/'features-and-junctions.fa').open('w') as f:
        for k,(p,s,e,_,st) in features.items():
            seq=getseq(rf,fai,p,s,e);print('>'+k,seq if st=='+' else seq.translate(RC)[::-1],sep='\n',file=f)
        f.write((stage/'junction-tiles.fa').read_text())
    impg=os.environ.get('IMPG') or shutil.which('impg');args=[['map','-a',str(idx),'-q',str(stage/'features-and-junctions.fa'),'-o','gaf','-O',str(stage/'features-and-junctions.gaf'),'--min-anchors','1'],['map','-a',str(idx),'-q',str(stage/'junction-tiles.fa'),'-o','paf','-O',str(stage/'junction.paf'),'--min-anchors','1','--max-hits','0'],['query','-a',str(idx)+'.1khash','-b',str(anno/'fusion-exons.bed'),'-d','0','--syng-padding','0','--syng-extension','0','--syng-min-chain-anchors','1','--syng-extend-budget','64','--syng-seed-drop-top-fraction','0','--sequence-files',str(inp/'paths.fa'),'-o','bedpe']]
    with (stage/'commands.json').open('w') as f:json.dump([[impg,*a,'-t','8','-v','0'] for a in args],f,indent=2)
    for i,a in enumerate(args):
        print('SYNG PROJECTION STEP',i+1,'of 3:',a[0],a[a.index('-o')+1],flush=True)
        with (stage/('exons.bedpe' if i==2 else f'step{i+1}.stdout')).open('wb') as fh,(stage/f'step{i+1}.stderr').open('wb') as err:
            subprocess.run([impg,*a,'-t','8','-v','0'],stdout=fh,stderr=err,check=True,cwd=stage)
    summary=report(stage,anno,j,probes,source,grch38);summary['scope']=scope;(stage/'projection.json').write_text(json.dumps(summary,indent=2)+'\n');stage.rename(dest);print('PROJECTION COMPLETE',dest,flush=True)

if __name__=='__main__':run(Path(sys.argv[1]).resolve())
