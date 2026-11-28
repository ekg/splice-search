#!/usr/bin/env python3
"""Freeze RNA-derived local models, exclusions and observed diagnostic signatures before any abundance/DNA lookup.
A qualified single molecule remains a singleton. Colinear read-through contexts never enter the physical-split tier.
Each genomic, spliced-reference and other-model competition is a literal sequence test (not a gene-pair filter).
"""
import argparse
from collections import Counter, defaultdict
import csv
import fcntl
import gzip
import hashlib
import math
import os
from pathlib import Path
import subprocess
from heldout_inputs import A,FAI,H,O,R,REF,S,fasta,j,put,sha,unit,verify
from annotated_competitors import D
from collect_rna import GOK,COL,OK,AXES,canon,jsonl,modelid,write_line
from qualify_heldout import BINARY
from qualify_signatures import T
from rescue import literal
from census_refine import compact,rc

# Full observed evidence plus 31/31 from the chosen representation. Do not manufacture a consensus from two reads.
SCORABLE={GOK,OK,COL};ROUTE={GOK:'graph',OK:'alignment',COL:'colinear'}

def word_label(s):return 'W'+hashlib.sha256(s.encode()).hexdigest()[:24]
def locs(seq,w):
    for v in {w,rc(w)}:
        i=seq.find(v)
        while i>=0:
            yield i;i=seq.find(v,i+1)

def extend(seq,w):
    it=locs(seq,w);p=next(it,None);assert p is not None,'missing source crossing window'
    if next(it,None) is not None or p<19 or p+len(w)+19>len(seq):return None
    s=seq[p-19:p+len(w)+19];return canon(s) if set(s)<=set('ACGT') else None

def balanced(s,ins):
    assert len(s)==100+ins
    # All literal 63-mers that contain the full unassigned segment and at least 15 bases on *each* parent.
    return {canon(s[i:i+63]) for i in range(max(0,50+ins+15-63),min(50-15,len(s)-63)+1)}

def simple(w):
    # Only a flag; cannot by itself determine template switching or distinguish PCR duplicates.
    for s in (w[:31],w[-31:]):
        if any(b*12 in s for b in 'ACGT') or -sum(n/len(s)*math.log2(n/len(s)) for n in Counter(s).values())<1.2:return True
    return False

def combined(tag):
    t=H/(tag+'-combined-observations-v1');r=H/(tag+'-combined-rescue-v1');q=j(O/(tag+'-collected.json'));assert sha(t/'seal.json')==q['compact_source_seal'] and sha(r/'seal.json')==q['rescue_seal'] and q['all_heldout_rescue_rows_reproduced'];verify(t,q['configuration']);verify(r,q['compact_source_seal']);return t,r

def lengths_transcripts(fa):
    return {n:len(seq) for n,seq in fasta(fa)}

def btable(p):
    with p.open() as f:return {r['path']:int(r['bases']) for r in csv.DictReader(f,delimiter='\t')}

def freeze(tag,d):
    t,r=combined(tag);sequences=dict(fasta(t/'mapper-physical.fa'));assert len(sequences)==j(t/'seal.json')['checks']['counts']['mapper_physical_paths'];stats=defaultdict(Counter);models={};contexts=defaultdict(set);pool=set();wanted={};alls=defaultdict(set);classes=defaultdict(set);overlaps=defaultdict(set);codes=Counter()
    def observations():
        for x in jsonl(t/'graph.jsonl.gz'):
            yield x['path'],x['zmw'],x['model'],x.get('equivalent_cuts'),x.get('word'),x.get('extended'),x['status'],x['graph_class'],'graph'
        for x in jsonl(r/'review/private-pair-evidence.jsonl.gz'):
            s=x.get('word');ext=extend(sequences[x['path']],s) if s else None
            yield x['path'],x['zmw'],x.get('model','.'),x.get('equivalent_cuts'),s,ext,x['status'],x['class'],'alignment'
    with gzip.open(d/'provisional.jsonl.gz','wt',compresslevel=1) as f:
        for path,z,mid,alts,w,longw,st,cl,route in observations():
            stats[route][st]+=1
            if mid=='.':continue
            allele=compact(alts);assert mid==modelid(alts) and models.setdefault(mid,allele)==allele;alls[mid].add(z);classes[mid].add(cl);ins=len(alts[0][-1]);assert all(len(a[-1])==ins for a in alts)
            if w:
                assert w==canon(w) and len(w)==62+ins
                # Competition uses all available local windows, *not* just strong/recurrent candidates.
                if longw:assert len(longw)==100+ins and canon(longw[19:-19])==w
                contexts[mid].add(longw or w)
            if st not in SCORABLE:continue
            assert w and 0<=ins<=30 and ROUTE[st] in (route,'colinear');pool.add(w)
            if longw:pool.add(longw)
            if longw and longw not in wanted:wanted[longw]=balanced(longw,ins)
            write_line(f,[mid,z,w,longw,ROUTE[st],cl]);codes[st]+=1
    del sequences
    tilelist=sorted(set().union(*wanted.values()) if wanted else set());tilep=d/'possible-balanced-k63.txt';tilep.write_text(''.join(s+'\n' for s in tilelist));atlas=H/'full-k63-literal-positions';a=j(atlas/'seal.json');assert sha(atlas/'seal.json')==j(O/'full-graph-parity.json')['atlas_sha256'] and sha(atlas/'forward.bin')==a['files']['forward.bin'];nodefile=d/'signed-nodes.tsv';subprocess.run([T/'scan','tiles',tilep,atlas/'forward.bin',nodefile],check=True);nodes={}
    for line in nodefile.read_text().splitlines():
        i,k=map(int,line.split('\t'));assert i>0 and k!=0 and tilelist[i-1] not in nodes;nodes[tilelist[i-1]]=k
    pool.update(nodes);words=sorted(pool);assert words;labels={word_label(s):s for s in words};assert len(labels)==len(words);key={s:k for k,s in labels.items()};screen=d/'candidate-words.tsv';screen.write_text('label\tword\n'+''.join(f'{key[s]}\t{s}\n' for s in words))
    # An exact hit in any observed context of *another* resolved local model makes it non-diagnostic there.
    # Distinct representations of one locus may therefore be deliberately unscoreable, not independent joins.
    owner=defaultdict(set);ctxpath=d/'local-contexts.fa'
    with ctxpath.open('w') as f:
        for mid in sorted(contexts):
            for i,s in enumerate(sorted(contexts[mid])):print(f'>{mid}:{i}',s,sep='\n',file=f)
    subprocess.run([T/'scan','fa',screen,ctxpath,d/'competition'],check=True)
    with (d/'competition/hits.tsv').open() as f:
        for line in f:
            _,n,ls=line.rstrip().split('\t');mid=n.split(':')[0];assert mid in models
            for k in ls.split(','):
                v=owner[labels[k]]
                if len(v)<2:v.add(mid) # one owner or >=2; no need to retain all owners
    assert set(owner)==pool
    genomic_lengths={line.split('\t')[0]:int(line.split('\t')[1]) for line in FAI.read_text().splitlines()};merged=D/'competitors.fa';comp=j(D/'complete.json');assert comp['file_sha256']=={k:sha(D/k) for k in ('competitors.fa','paths.tsv')} and sha(D/'complete.json')==j(O/'annotated-rna-competitors.json')['complete_sha256']
    gen=literal(BINARY,words,REF,d/'genomic',genomic_lengths);pct=r/'review/transcripts.fa';plen=lengths_transcripts(pct);assert len(plen)==104760;pc=literal(BINARY,words,pct,d/'pc',plen);extended_lengths=btable(D/'paths.tsv');assert len(extended_lengths)==sum(v['emitted'] for v in comp['transcript_entries_by_disposition'].values());aug=literal(BINARY,words,merged,d/'annotated',extended_lengths)
    bad={};flags=Counter()
    for w in words:
        f=tuple(name for name,yes in [('genomic_literal',bool(sum(gen[w].values()))),('PC_transcript_literal',bool(sum(pc[w].values()))),('annotated_transcript_literal',bool(sum(aug[w].values()))),('shared_local_context',len(owner[w])>1)] if yes);bad[w]=f;flags.update(f)
    with (d/'reference-classification.tsv').open('w') as f:
        print('word_id\tCHM13\tGRCh38\tPC\tannotated_RefSeq\tannotated_GENCODE\tmultiple_model_contexts\tlow_complexity',file=f)
        for w in words:print(key[w],gen[w]['CHM13#0'],gen[w]['GRCh38#0'],sum(pc[w].values()),aug[w]['RefSeqCHM13#0'],aug[w]['GENCODE37GRCh38#0'],int(len(owner[w])>1),int(simple(w)),sep='\t',file=f)
    # Only observed signatures whose short bridge is itself diagnostic qualify. One molecule can vote in both methods.
    qualified=defaultdict(lambda:defaultdict(set));qu=defaultdict(set);byword=defaultdict(set);roles=defaultdict(lambda:defaultdict(set));fail=defaultdict(Counter);wf=defaultdict(set);provisional=defaultdict(set);vote=Counter();passrows=0
    with gzip.open(d/'screened-observations.jsonl.gz','wt',compresslevel=1) as out:
        for mid,z,w,ext,route,cl in jsonl(d/'provisional.jsonl.gz'):
            provisional[mid].add(z);reasons=bad[w];fail[mid].update(reasons);wf[mid].update(reasons)
            if not reasons:
                assert owner[w]=={mid};qu[mid].add(z);qualified[mid][route].add(z);byword[mid,w].add(z);role=roles[mid];role['bridge'].add(w)
                if ext and not bad[ext]:assert owner[ext]=={mid};role['extended'].add(ext)
                if ext:
                    for tile in wanted[ext]:
                        if tile in nodes and not bad[tile]:assert owner[tile]=={mid};role['stored_tile'].add(tile)
                passrows+=1
            write_line(out,[mid,z,key[w],route,list(reasons)])
    maxword=Counter()
    for (mid,w),z in byword.items():maxword[mid]=max(maxword[mid],len(z))
    disposition=Counter();qmodel=0;queries={};nrec=0;clcounts=defaultdict(Counter)
    with gzip.open(d/'models.jsonl.gz','wt',compresslevel=1) as f:
        for mid,al in sorted(models.items()):
            q=qualified[mid];qs=qu[mid];phys=q['graph']|q['alignment'];co=q['colinear'];rr=roles[mid];fl=[];prior=provisional[mid]
            if phys:st='recurrent_physical_split' if len(phys)>=2 else 'one_physical_split'
            elif co:st='recurrent_colinear_chain' if len(co)>=2 else 'one_colinear_chain'
            elif prior:st='ordinary_or_competing_signature'
            else:st='no_qualified_bridge'
            if rr['bridge'] and all(simple(w) for w in rr['bridge']):fl.append('all_short_bridges_low_complexity')
            if len(qs)>=2 and maxword[mid]<2:fl.append('no_identical_diagnostic_bridge_on_two_discovery_ZMWs')
            if len(classes[mid])!=1:fl.append('multiple_nomination_classes')
            if not rr['stored_tile']:fl.append('no_assessable_diagnostic_stored_63mer')
            if qs:
                qmodel+=1;assert qs==phys|co and bool(rr['bridge']) and qs<=prior<=alls[mid];nrec+=len(qs)>=2
                for role,ss in rr.items():
                    for w in ss:
                        entry=queries.setdefault(w,{'model':mid,'roles':set()});assert entry['model']==mid;entry['roles'].add(role)
            disposition[st]+=1
            for c in classes[mid]:clcounts[st][c]+=1
            rec={'id':mid,'class':sorted(classes[mid]),'equivalent_cuts':json_load(al),'disposition':st,'flags':fl,'N_any_local_model':len(alls[mid]),'N_provisional':len(prior),'N_screened_union':len(qs),'N_physical_split':len(phys),'N_graph':len(q['graph']),'N_rescue':len(q['alignment']),'N_both_physical_routes':len(q['graph']&q['alignment']),'N_colinear':len(co),'N_max_same_bridge':maxword[mid],'diagnostic_signatures':{k:sorted(key[w] for w in v) for k,v in rr.items()},'veto_flags_on_provisional_words':sorted(wf[mid])};write_line(f,rec)
    with (d/'diagnostic.tsv').open('w') as f:
        print('word_id\tmodel\troles\tsigned_node_canonical\tword',file=f)
        for w,e in sorted(queries.items()):print(key[w],e['model'],','.join(sorted(e['roles'])),nodes[w] if 'stored_tile' in e['roles'] else '.',w,sep='\t',file=f)
    summary={'raw_classes_and_status':{k:dict(v) for k,v in stats.items()},'all_local_models':len(models),'provisional_rows_before_expanded_screen':dict(codes),'both_strand_screen':{'genome_paths':len(genomic_lengths),'published_PC_entries':len(plen),'additional_native_transcript_entries':len(extended_lengths),'screened_distinct_patterns_all_roles':len(pool),'nonexclusive_word_flags':dict(flags)},'diagnostic_models':qmodel,'models_with_two_distinct_screened_ZMWs_any_class':nrec,'rows_after_signature_screen':passrows,'diagnostic_patterns':len(queries),'model_disposition':dict(disposition),'nonexclusive_classes_by_disposition':{k:dict(v) for k,v in clcounts.items()},'scope':'full observed bridges with 31 RNA bases on each side, genomic/annotated transcript and observed competing models screened. Not a complete normal transcriptome. Transcriptional direction, RT/PCR artefacts and protein not resolved. Distinct cut sets are not necessarily independent biological events.'};assert sum(disposition.values())==len(models);return summary

def json_load(s):
    import json
    return json.loads(s)

def main(tag):
    assert __debug__ and os.environ['TMPDIR']==str(H);os.umask(0o077);lock=(H/(tag+'-freeze.lock')).open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB);sc=j(O/'signature-scan-fixture.json');assert sc['binary_sha256']==sha(T/'scan') and sha(BINARY)==j(O/'rescue-method.json')['exact_counter_sha256'];ups=[tag+'-collected','annotated-rna-competitors','full-graph-parity','signature-scan-fixture'];
    if tag=='full':ups.append('b01-RNA-freeze')
    cfg={'sources':{n:sha(O/(n+'.json')) for n in ups},'code_sha256':sha(__file__),'collector_sha256':sha(Path(__file__).with_name('collect_rna.py')),'protocol':'physical and colinear groups separate; no DNA/caller/gene seeds; retain all local models, test all qualified 31+insert+31 observed bridges including singletons; diagnostic crossing nodes use >=15 bases per arm','stage':tag};put(O/(tag+'-RNA-freeze-configuration.json'),cfg,0o644);name=tag+'-RNA-catalogue-v1';b=sha(O/(tag+'-RNA-freeze-configuration.json'));u=unit(name,b,lambda d:freeze(tag,d));put(O/(tag+'-RNA-freeze.json'),{'binding':b,'result_seal':sha(H/name/'seal.json'),'private_model_ledger_sha256':u['files']['models.jsonl.gz'],'private_diagnostic_dictionary_sha256':u['files']['diagnostic.tsv'],**u['checks']},0o644);print('BLIND RNA MODELS AND SIGNATURES FROZEN',tag,u['checks']['diagnostic_models'],flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('mode',choices=['b01','full']);main(p.parse_args().mode)
