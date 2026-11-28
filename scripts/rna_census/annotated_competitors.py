#!/usr/bin/env python3
"""Materialize ordinary, annotated exon paths on the two actual reference FASTAs, not tumour RNA.
Use whole published annotations. No cross-contig stitching, guesses from gene symbols or unchecked liftover.
"""
from collections import Counter, defaultdict
import fcntl
import gzip
import os
from pathlib import Path
import tempfile
from urllib.parse import unquote
from heldout_inputs import R, H, O, REF, FAI, GFF, j, put, sha, stat
from census_refine import Genome, rc

GP=R/'results/dna-syng-v1/public-gencode37/comp.gz'
D=R/'indexes/fusion-census-v1/annotated-rna-competitors-v1'

def spelling(ref,c,st,exons):
    if st not in ('+','-'):return None,'unoriented'
    if c not in ref.ix:return None,'contig_not_in_reference'
    if not exons or any(not 0<=a<b<=ref.ix[c][0] for a,b in exons):return None,'coordinate_out_of_range'
    if any(y[0]<x[1] for x,y in zip(exons,exons[1:])):return None,'overlap_or_wrong_order'
    s=''.join(ref.get(c,a,b) for a,b in exons);assert len(s)==sum(b-a for a,b in exons)
    return s if st=='+' else rc(s),'emitted'

def build(ref,gff,gp,out):
    states=defaultdict(Counter);bases=Counter();seen=defaultdict(set);tx=defaultdict(set);coords=defaultdict(set);bad=Counter()
    with gzip.open(gff,'rt') as f:
        for line in f:
            if line.startswith('#') or '\texon\t' not in line:continue
            c,_,typ,a,b,_,st,_,attr=line.rstrip('\n').split('\t');assert typ=='exon';c=unquote(c);pa=next((v[7:] for v in attr.split(';') if v.startswith('Parent=')),None)
            if not pa:bad['no_parent_exon_rows']+=1;continue
            for p in pa.split(','):
                t=unquote(p);assert t;tx[c,st,t].add((int(a)-1,int(b)));coords[t].add((c,st))
    with (out/'competitors.fa').open('w') as f,(out/'paths.tsv').open('w') as idx:
        print('path\treference_path\tstrand\tsource_transcript\texons\tbases',file=idx)
        def emit(axis,c,st,name,exons,unbound=False):
            if unbound:s,flag=None,'parent_on_more_than_one_path_or_strand'
            else:s,flag=spelling(ref,c,st,exons)
            states[axis][flag]+=1
            if s is None:return
            path=f'{axis}#0#{states[axis][flag]}';print('>'+path,s,sep='\n',file=f);print(path,c,st,name,len(exons),len(s),sep='\t',file=idx);bases[axis]+=len(s);seen[axis].add(c)
        for (c,st,p),ex in sorted(tx.items()):emit('RefSeqCHM13',c,st,p,sorted(ex),len(coords[p])!=1)
        with gzip.open(gp,'rt') as g:
            for line in g:
                x=line.rstrip('\n').split('\t');assert len(x)==16;ex=lambda v:[int(i) for i in v.rstrip(',').split(',')];a,b=ex(x[9]),ex(x[10]);assert len(a)==len(b)==int(x[8]) and min(a)==int(x[4]) and max(b)==int(x[5]);emit('GENCODE37GRCh38','GRCh38#0#'+x[2],x[3],x[1],list(zip(a,b)))
    assert min(a['emitted'] for a in states.values())>0;return {'transcript_entries_by_disposition':dict(states),'reconstructed_bases':dict(bases),'native_reference_contigs_with_emitted_transcripts':{k:len(v) for k,v in seen.items()},'unassignable_exon_rows':dict(bad)}

def main():
    assert __debug__ and os.environ['TMPDIR']==str(H);os.umask(0o022);D.parent.mkdir(exist_ok=True);lock=(D.parent/'.annotated-competitors.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    inp=j(O/'heldout-inputs.json')['input_sha256'];paths=[REF,FAI,GFF,GP];before=[stat(p) for p in paths];hh={p.name:sha(p) for p in paths};assert all(hh[p.name]==inp[str(p.relative_to(R))] for p in paths[:3]) and hh[GP.name]=='ad58c411b78a113aba68509cf4cba569815d17617dc902d768c0f3283be2e9ad'
    cfg={'public_inputs':hh,'code_sha256':sha(__file__),'extractor_sha256':sha(Path(__file__).resolve().parents[1]/'census_refine.py')}
    if not D.exists():
        d=Path(tempfile.mkdtemp(dir=D.parent,prefix='.annotated-exons-'));ref=Genome(REF,FAI);result=build(ref,GFF,GP,d);ref.close();assert [stat(p) for p in paths]==before
        put(d/'complete.json',{'configuration':cfg,'file_sha256':{n:sha(d/n) for n in ('competitors.fa','paths.tsv')},**result,'scope':'Reference sequence reconstructed from each linear colinear non-overlapping annotated exon chain; not expression evidence, not all healthy RNAs. Unrepresented contigs separately reported.'},0o644);d.chmod(0o755);d.rename(D)
    v=j(D/'complete.json');assert v['configuration']==cfg and all(sha(D/n)==h for n,h in v['file_sha256'].items());put(O/'annotated-rna-competitors.json',{'complete_sha256':sha(D/'complete.json'),**v},0o644);print('ADDITIONAL REFERENCE TRANSCRIPT PATHS VERIFIED',sum(d['emitted'] for d in v['transcript_entries_by_disposition'].values()),flush=True)

if __name__=='__main__':main()
