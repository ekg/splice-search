#!/usr/bin/env python3
"""Bind RefSeq GFF3 rows to version-matched CHM13 AGC paths and prepare exon queries.

Usage: python3 -B prepare_chm13_annotation.py INPUTS OUTPUT  (both on MooseFS)
No coordinates are lifted to another assembly by simply renaming a sequence.
"""
import gzip
import hashlib
import json
import os
from collections import Counter
from pathlib import Path
import subprocess
import sys
from urllib.parse import quote, unquote
from urllib.request import urlopen

ASM = 'GCF_009914755.1_T2T-CHM13v2.0'
NCBI = f'https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/009/914/755/{ASM}/'
GENCODE = 'https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_37/'
FILES = [(NCBI, ASM+'_assembly_report.txt', '2a979f2ca165fdcf898be504398d6d77'),
         (NCBI, ASM+'_genomic.gff.gz', '31f20d5ce6c0eb7967bfa50bbe62cc23'),
         (GENCODE, 'gencode.v37.pc_transcripts.fa.gz', '76d5016c71e1e2c4f7320109438056c3')]
GENES = {'FGFR3', 'TACC3'}


def fetch(directory, base, name, md5):
    target = directory / name
    path = target if target.exists() else directory / (name+'.part')
    if path != target:
        with urlopen(base+name, timeout=90) as r, path.open('wb') as out:
            while b := r.read(1 << 20): out.write(b)
    h, s = hashlib.md5(), hashlib.sha256()
    with path.open('rb') as fh:
        while b := fh.read(1 << 20): h.update(b); s.update(b)
    if h.hexdigest() != md5: raise ValueError(f'{name}: publisher MD5 mismatch; refusing annotation')
    if path != target: path.replace(target)
    return dict(file=name, url=base+name, publisher_md5=md5, sha256=s.hexdigest(), bytes=target.stat().st_size)


def aliases(report, contigs, sizes):
    versions = {p[0]:p[1] for line in contigs if len(p:=line.split())>1 and p[0].startswith('CHM13#0#')}
    result = {}
    for line in report:
        if line.startswith('#'): continue
        f = line.rstrip('\n').split('\t'); graph = 'CHM13#0#' + f[9]; n = int(f[8]); gb, rel, rs = f[4:7]
        agc = versions[graph]; assert sizes[graph] == n, (graph, sizes[graph], n)
        # The AGC uses rCRS on chrM; e.g. CP068254.1 is NOT NC_012920.1.
        for a in (gb, rs):
            if a != 'na' and (a == agc or (rel == '=' and agc in (gb, rs))): result[a] = (graph,n,agc)
    return result


def gffseq(path):
    # GFF3 requires percent-escaping '#' and '/' in seqids. BED/GAF use literal path names.
    return quote(path, safe='.:^*$@!+_?-|')


def attributes(text):
    return {k:unquote(v) for f in text.split(';') if '=' in f for k,v in [f.split('=',1)]}


def prepare(inp, out):
    os.umask(0o022); out.mkdir(parents=True,exist_ok=True)
    prov = [fetch(out, *spec) for spec in FILES]; (out/'sources.json').write_text(json.dumps(prov,indent=2)+'\n')
    rf = inp/'references.fa'; fai = out/'references.fa.fai'
    subprocess.run(['samtools','faidx','--fai-idx',str(fai),str(rf)],check=True)
    sizes = {f[0]:int(f[1]) for l in fai.read_text().splitlines() if (f:=l.split('\t'))}
    al = aliases((out/FILES[0][1]).read_text().splitlines(), (inp/'agc-contigs.txt').read_text().splitlines(), sizes)
    with (out/'seqid-map.tsv').open('w') as fh:
        print('gff_accession\tgraph_path\tlength\tagc_accession',file=fh)
        for a,(path,n,agc) in sorted(al.items()): print(a,path,n,agc,sep='\t',file=fh)
    counts,skips=Counter(),Counter(); exon_rows={}; gene_ids=set(); region={}; assembly=False
    full=out/'chm13.graph-path.gff3.gz'; bed=out/'fusion-exons.bed'; fmap=out/'fusion-exon-features.tsv'
    with gzip.open(out/FILES[1][1],'rt') as src, gzip.open(str(full)+'.part','wt',compresslevel=1) as dst, (out/'fusion-loci.gff3').open('w') as local, fmap.open('w') as info:
        print('query\tgene\taccession\tstart1\tend1\tstrand\tfeature_id\tparent',file=info)
        for line in src:
            if line.startswith('##FASTA'): raise ValueError('Unexpected embedded FASTA')
            if line.startswith('#'):
                if line.startswith('#!genome-build-accession '): assembly = line.rstrip().endswith('NCBI_Assembly:GCF_009914755.1')
                if line.startswith('##sequence-region '):
                    _,a,s,e=line.split(); region[a]=(int(s),int(e))
                    if a not in al: continue
                    path,n,_=al[a]; assert region[a]==(1,n); line=f'##sequence-region {gffseq(path)} 1 {n}\n'
                    if path=='CHM13#0#chr4': local.write(line)
                elif line.startswith(('##gff-version','#!','##species')): local.write(line)
                dst.write(line); continue
            a,sep,rest=line.partition('\t'); assert sep
            if a not in al: skips[a]+=1; continue
            path,n,_=al[a]; assert region[a]==(1,n)
            # chrY is length-preserving but PAR-masked in this AGC: these are coordinates,
            # not a claim that every annotated base, particularly in masked regions, is present.
            dst.write(gffseq(path)+'\t'+rest); counts[path]+=1
            if path!='CHM13#0#chr4' or ('FGFR3' not in rest and 'TACC3' not in rest): continue
            f=(path+'\t'+rest).rstrip('\n').split('\t'); assert len(f)==9
            attr=attributes(f[8]); g=attr.get('gene');
            if g not in GENES: continue
            s,e=int(f[3]),int(f[4]); assert 1<=s<=e<=n
            local.write(gffseq(path)+'\t'+rest)
            if f[2]=='gene': gene_ids.add(g)
            if f[2]!='exon': continue
            key=(path,s-1,e,g,f[6]); q=f'{g}.{s}.{e}.{f[6]}'
            exon_rows[key]=q
            print(q,g,a,s,e,f[6],attr.get('ID','.'),attr.get('Parent','.'),sep='\t',file=info)
    assert assembly and gene_ids==GENES and {x[3] for x in exon_rows}==GENES
    assert not set(skips)-{'CP068254.1'}, f'Unexpected unmapped GFF3 seqids: {skips}'
    Path(str(full)+'.part').replace(full)
    with bed.open('w') as b:
        for (path,s,e,g,st),q in sorted(exon_rows.items()): print(path,s,e,q,0,st,sep='\t',file=b)
    summary=dict(annotation_scope='Native path annotation, not homology projection', features_per_path=dict(counts), unmapped_features_by_accession=dict(skips), distinct_query_exons=len(exon_rows), chrY='Coordinate track on PAR-masked chrY; not base validation')
    (out/'annotation.json').write_text(json.dumps(summary,indent=2)+'\n'); print('ANNOTATION PREPARED:',sum(counts.values()),'features;',len(exon_rows),'distinct target exons;',dict(skips),'unmapped',flush=True)

if __name__=='__main__': prepare(*(Path(p) for p in sys.argv[1:]))
