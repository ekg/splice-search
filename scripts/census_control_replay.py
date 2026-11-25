#!/usr/bin/env python3
"""Unblind only AFTER freezing pilot nominations/models. Fresh graph PAF, original bases and denominators."""
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from audit_whole_syng import reference_hits
from census_refine import canonical
from isoseq_junction_probes import RC


def rows(f):return csv.DictReader(f,delimiter='\t')
def digest(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

def zname(name):return '/'.join(name.split('#')[-1].split('/')[:2])

def transcripts(path,needles,out):
    name=None;s=[];seen=0;hit=Counter()
    with gzip.open(path,'rb') as f,out.open('w') as w:
        w.write('transcript\tprobe\tstrand\n')
        def flush():
            if name is None:return
            seq=b''.join(s).upper()
            for k,v in needles.items():
                for strand,word in [('+',v),('-',RC(v))]:
                    if word in seq:w.write(f'{name}\t{k}\t{strand}\n');hit[k]+=1
        for l in f:
            if l.startswith(b'>'):flush();s=[];name=l[1:].split()[0].decode();seen+=1
            else:s.append(l.strip())
        flush()
    return seen,dict(hit)


def run(root):
    os.umask(0o022);assert subprocess.check_output(['findmnt','-n','-o','TARGET','-T',str(root)],text=True).strip()=='/moosefs';tmp=root/'scratch/fusion-census-v1';os.environ.update(TMPDIR=str(tmp),RAYON_NUM_THREADS='8',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
    d=root/'results/fusion-census-v1';pilot=d/'pilot-01';local=d/'pilot-01-local/local';dest=d/'pilot-01-unblind';assert not dest.exists()
    frozen={str(p.relative_to(d)):digest(p) for p in [pilot/'nominations/nominations.tsv',local/'local-models.tsv',local/'local-model-evidence.tsv.gz']};stage=Path(tempfile.mkdtemp(prefix='replay.',dir=tmp));stage.chmod(0o755);shutil.copyfile(__file__,stage/'census_control_replay.py');(stage/'blind-output-sha256.json').write_text(json.dumps(frozen,indent=2)+'\n')
    prev=root/'results/syng-flnc-v1';ann=prev/'annotation';orig=prev/'whole-graph-audit';work=root/'indexes/syng/chm13-grch38-flnc-v1';inp=work/'inputs';idx=work/'graph/pan'
    j=json.loads((prev/'junction/junction.json').read_text());modal=j['modal_nt'].encode();part,=j['modal_partitions'];ins=part['between_parents_nt'];assert len(modal)==112
    with (orig/'tiles.tsv').open() as f:offsets=sorted(int(r['probe_start0']) for r in rows(f))
    assert offsets==[6,17,42];words={p:modal[p:p+63] for p in offsets};(stage/'tiles.fa').write_bytes(b''.join(f'>tile{p}\n'.encode()+w+b'\n' for p,w in words.items()))
    impg=root/'tools/impg-7ba9a30b9a388f5a54bbbff830bd79b5a524abd4/bin/impg';cmd=[str(impg),'map','-a',str(idx),'-q',str(stage/'tiles.fa'),'-o','paf','-O',str(stage/'tiles.paf'),'--min-anchors','1','--max-hits','0','-t','8','-v','0'];(stage/'command.json').write_text(json.dumps(cmd,indent=2)+'\n');subprocess.run(cmd,cwd=stage,check=True)
    hits=defaultdict(list);graph_ref=[]
    with (stage/'tiles.paf').open() as f:
        for x in csv.reader(f,delimiter='\t'):
            p=int(x[0].removeprefix('tile'));assert p in words and x[1:4]==['63','0','63'] and x[4] in '+-' and int(x[8])-int(x[7])==63
            if x[5].startswith('CDC001_AprFemur_FLNC#0#'):hits[x[5]].append((p,x[4],int(x[7])))
            else:graph_ref.append(x[5])
    with (orig/'read-checks.tsv').open() as f:previous={r['graph_path']:{int(a) for a in r['tile_starts0'].split(',')} for r in rows(f)}
    assert {n:{p for p,_,_ in v} for n,v in hits.items()}==previous,'graph tile membership changed'
    exact=set();literal_any=set();checked=set();coherent=set();all3=set();num=dups=0;movies={};match3=Counter();need=[v for w in words.values() for v in (w,RC(w))];full_rc=RC(modal)
    hitnames={n.encode():n for n in hits};print('REPLAY checking original read bases and counting distinct movie/hole IDs',flush=True)
    with (inp/'flnc.fa').open('rb') as f:
        for head in f:
            assert head.startswith(b'>CDC001_AprFemur_FLNC#0#');name=head[1:].rstrip();seq=next(f).rstrip().upper();assert seq and seq[0]!=62;num+=1
            movie,hole,_=name.split(b'#0#',1)[1].split(b'/',2);h=int(hole);assert 0<=h<2**30;ix=h>>3;bit=1<<(h&7)
            if movie not in movies:movies[movie]=bytearray()
            arr=movies[movie];
            if ix>=len(arr):arr.extend(b'\0'*(ix+1-len(arr)))
            dups+=int(bool(arr[ix]&bit));arr[ix]|=bit
            if modal in seq or full_rc in seq:exact.add(name.decode())
            if any(w in seq for w in need):literal_any.add(name.decode())
            if name not in hitnames:continue
            n=hitnames[name];checked.add(n);sites=defaultdict(set)
            for p,st,s in hits[n]:
                assert seq[s:s+63]==(words[p] if st=='+' else RC(words[p]));sites[(st,s-(p if st=='+' else len(modal)-p-63))].add(p)
            mask=set.union(*sites.values());match3.update(mask)
            if len(mask)==3:all3.add(n)
            if any(v==set(offsets) for v in sites.values()):coherent.add(n)
    assert checked==set(hits) and checked<=literal_any and num==j['flnc_scanned'];denom=num-dups
    assert denom==sum(int.from_bytes(bits,'little').bit_count() for bits in movies.values())
    needles={'modal112':modal,**{'tile'+str(p):w for p,w in words.items()}};ref_counts=Counter()
    with (ann/'references.fa.fai').open() as f:ix={a[0]:list(map(int,a[1:5])) for a in csv.reader(f,delimiter='\t')}
    with (inp/'references.fa').open('rb') as f,(stage/'literal-reference-hits.tsv').open('w') as o:
        w=csv.writer(o,delimiter='\t',lineterminator='\n');w.writerow(['probe','path','start0','end0','strand'])
        for row in reference_hits(f,ix,needles):w.writerow(row);ref_counts[row[0]]+=1
    ntx,tx=transcripts(ann/'gencode.v37.pc_transcripts.fa.gz',needles,stage/'literal-pc-transcript-hits.tsv')
    with gzip.open(pilot/'nominations/sample-flow.tsv.gz','rt') as f:cohort={r['path'] for r in rows(f)}
    with (prev/'junction/rna-implied-parent-coordinates.tsv').open() as f:coords={r['gene']:r for r in rows(f) if r['reference_path'].startswith('CHM13#')}
    l,r=coords['FGFR3'],coords['TACC3'];expected=canonical(l['reference_path'],'+',int(l['reference_pos1']),r['reference_path'],'+',int(r['reference_pos1'])-1,ins)
    with (local/'local-models.tsv').open() as f:ids={r['local_model_id'] for r in rows(f) if list(expected) in json.loads(r['equivalent_models_CHM13_interbase0_JSON'])}
    named=set();recovered=set()
    with gzip.open(local/'local-model-evidence.tsv.gz','rt') as f:
        for r in rows(f):
            if r['class']=='cis_backtrack' and any(a in r['left_genes'].split(',') and b in r['right_genes'].split(',') for a,b in [('FGFR3','TACC3'),('TACC3','FGFR3')]):named.add(r['path'])
            if r['local_model_id'] in ids:recovered.add(r['path'])
    assert (named|recovered)<=cohort
    def count(s):return len({zname(n) for n in s})
    with gzip.open(stage/'positive-control-pilot-ledger.tsv.gz','wt') as f:
        print('path\tany_graph_tile\tcoherent_all_three\traw_exact\tnominated_pair\tresolved_expected_CHM13_model',file=f)
        for n in sorted(cohort&(set(hits)|exact|named|recovered)):print(n,int(n in hits),int(n in coherent),int(n in exact),int(n in named),int(n in recovered),sep='\t',file=f)
    result=dict(all_primary_FLNC_paths=num,all_distinct_movie_hole=denom,duplicate_movie_hole_paths=dups,any_graph_tile_ZMW=count(hits),per_tile_paths=dict(match3),base_checked_PAF_rows=sum(map(len,hits.values())),all_three_graph_ZMW=count(all3),coherent_orientation_and_spacing_three_ZMW=count(coherent),raw_any_literal_tile_ZMW=count(literal_any),raw_exact_112_ZMW=count(exact),raw_exact_without_graph_tile_ZMW=count(exact-set(hits)),reference_paths=len(ix),reference_bases=sum(v[0] for v in ix.values()),graph_reference_hits=len(graph_ref),literal_reference_hits=dict(ref_counts),GENCODE_v37_pc_transcripts=ntx,pc_transcript_literal_hits=tx,ctrl_RPM_per_all_primary_ZMW_any_tile=round(1e6*count(hits)/denom,4),pilot=dict(paths=len(cohort),sampled_graph_positive_ZMW=count(cohort&set(hits)),sampled_exact_ZMW=count(cohort&exact),named_cis_nominated_ZMW=count(named),expected_base_model_ZMW=count(recovered),graph_positive_with_expected_model=count(recovered&set(hits)),graph_positive_missed=count((cohort&set(hits))-recovered),model_without_graph_tile=count(recovered-set(hits))))
    result['gate_passed']=((count(hits),count(all3),count(exact))==(464,444,434) and not graph_ref and not ref_counts and bool(named&recovered&exact));(stage/'control.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2),flush=True)
    if not result['gate_passed']:raise ValueError(f'Known-control gate failed: {stage}')
    stage.rename(dest);print('FROZEN CONTROL REPLAY PUBLISHED',dest)

if __name__=='__main__':run(Path(sys.argv[1]).resolve())
