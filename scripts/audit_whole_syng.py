#!/usr/bin/env python3
"""Base-check the full syng's modal-junction tile placements and its two reference controls."""
import csv
import json
import os
import re
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

from isoseq_junction_probes import L0, RC, parents
from project_isoseq_fusions import getseq, rows_in

KEY = 'FLNC_modal_local_join'


def caller_rule(seq, c5, c3):
    """Local decomposition rule from build_fusion_constructs.py, not its input read selection."""
    for oriented in (seq, RC(seq)):
        i = oriented.find(c5[2280:2304])
        if i < 0:
            continue
        a, b = 2304, i + 24
        while b < len(oriented) and a < len(c5) and oriented[b] == c5[a]:
            a += 1
            b += 1
        for d in range(60):
            seed = oriented[b+d:b+d+24]
            m = c3.find(seed)
            if len(seed) == 24 and m >= 0:
                return 'decomposed', (a, oriented[b:b+d].decode(), m+1)
        return 'upstream_anchor_only', None
    return 'no_upstream_anchor', None


def reference_hits(ref, ix, probes, chunk=2**21):
    """Literal scan, both orientations; count each start once and never bridge contig boundaries."""
    strands = [(name, st, needle) for name, q in probes.items() for st, needle in (('+', q), ('-', RC(q)))]
    margin = max(map(len, probes.values())) - 1
    for path, (size, *_) in ix.items():
        for start in range(0, size, chunk):
            limit = min(start+chunk, size)
            seq = getseq(ref, ix, path, start, min(limit+margin, size)).encode()
            for name, st, needle in strands:
                i = seq.find(needle)
                while 0 <= i < limit-start:
                    yield name, path, start+i, start+i+len(needle), st
                    i = seq.find(needle, i+1)


def audit(root):
    os.umask(0o022)
    out = root/'results/syng-flnc-v1'
    work = root/'indexes/syng/chm13-grch38-flnc-v1'
    inp = work/'inputs'
    assert (work/'graph/validation.json').is_file()
    dest = out/'whole-graph-audit'
    if dest.exists():
        raise FileExistsError(dest)
    stage = Path(tempfile.mkdtemp(prefix='.whole-graph-audit-', dir=out))
    stage.chmod(0o755)
    projection = out/'projection'
    summary = json.loads((projection/'projection.json').read_text())
    assert summary['scope'] == 'all FLNC paths'
    j = json.loads((out/'junction/junction.json').read_text())
    part, = j['modal_partitions']
    modal = j['modal_nt'].encode()
    ins = part['between_parents_nt']
    cut = part['fgfr3_CDS_kept_nt'] - L0
    modal_decomp = (part['fgfr3_CDS_kept_nt'], ins, part['tacc3_CDS_start1'])
    offsets = {}
    for r in rows_in(projection/'features-and-junctions.gaf'):
        k, _, shift = r[0].partition('@')
        if k != KEY:
            continue
        positions = next(t[7:] for t in r[12:] if t.startswith('qp:B:I,')).split(',')
        nodes = re.findall(r'[<>](\d+)', r[5])
        assert len(positions) == len(nodes) and 'sk:i:63' in r[12:]
        for pos, node in zip(positions, nodes):
            x = int(shift or 0) + int(pos)
            assert x not in offsets or offsets[x] == node
            offsets[x] = node
    by_read = defaultdict(list)
    for r in rows_in(projection/'junction.paf'):
        k, _, shift = r[0].partition('@')
        if k == KEY and shift:
            assert r[1:4] == ['63', '0', '63'] and int(shift) in offsets
            by_read[r[5]].append((int(shift), int(r[7]), int(r[8]), r[4]))
    assert len(by_read) == summary['probes'][KEY]['syncmer_paths']
    need = {n.encode() for n in by_read}
    ix = {}
    with (inp/'paths.fa.fai').open('rb') as f:
        for line in f:
            n, _, rest = line.partition(b'\t')
            if n in need:
                ix[n.decode()] = list(map(int, rest.split()))
                if len(ix) == len(need):
                    break
    assert ix.keys() == by_read.keys()
    (c5, _, _), (c3, _, _) = parents(out/'annotation/gencode.v37.pc_transcripts.fa.gz')
    per_node = defaultdict(set)
    patterns, anchor, exact = Counter(), Counter(), 0
    with (inp/'paths.fa').open('rb') as f, (stage/'read-checks.tsv').open('w') as results:
        w = csv.writer(results, delimiter='\t', lineterminator='\n')
        w.writerow(['graph_path','tile_starts0','exact_112nt','upstream_rule_on_graph_hits'])
        for n, hits in by_read.items():
            seq = getseq(f, ix, n, 0, ix[n][0]).encode()
            starts = set()
            for x, a, b, st in hits:
                nt = modal[x:x+63]
                assert b-a == 63 and st in ('+', '-')
                assert seq[a:b] == (nt if st=='+' else RC(nt)), (n,x,a,b,st)
                per_node[x].add(n)
                starts.add(x)
            pat = ','.join(map(str,sorted(starts)))
            patterns[pat] += 1
            matched = modal in seq or RC(modal) in seq
            exact += matched
            status, called = caller_rule(seq, c5, c3)
            if called is not None:
                status = 'modal_partition' if called == modal_decomp else 'different_partition'
            anchor[status] += 1
            w.writerow([n,pat,int(matched),status])
    assert exact == j['modal_reads']
    probes = {'whole_modal_probe':modal}
    with (stage/'tiles.tsv').open('w') as f:
        print('probe_start0\tnode\tFGFR3_bases\tinsert_bases\tTACC3_bases\tbase_checked_FLNC_paths',file=f)
        for x,node in sorted(offsets.items()):
            left, right = cut-x, x+63-cut-len(ins)
            assert left>0 and right>0 and left+len(ins)+right==63
            print(x,node,left,len(ins),right,len(per_node[x]),sep='\t',file=f)
            probes['tile_'+str(x)] = modal[x:x+63]
    print('All FLNC tile offsets checked. Scanning both full AGC reference sets.',flush=True)
    rix = {r[0]:list(map(int,r[1:5])) for r in rows_in(out/'annotation/references.fa.fai')}
    counts = json.loads((inp/'path-counts.json').read_text())
    assert len(rix) == counts['ref_contigs'] and sum(v[0] for v in rix.values()) == counts['ref_bases']
    ref_counts = {k:0 for k in probes}
    with (inp/'references.fa').open('rb') as f, (stage/'literal-reference-hits.tsv').open('w') as hits:
        w = csv.writer(hits,delimiter='\t',lineterminator='\n')
        w.writerow(['probe','reference_path','start0','end0','strand'])
        for r in reference_hits(f, rix, probes):
            ref_counts[r[0]] += 1
            w.writerow(r)
    report = dict(graph_selected_FLNC=len(by_read), unique_ZMW=len({tuple(n.split('#')[-1].split('/')[:2]) for n in by_read}),
                  exact_modal_FLNC=exact, base_checked_tile_placements=sum(map(len, by_read.values())),
                  tile_combinations=dict(patterns), upstream_rule_on_graph_hits=dict(anchor), caller_ID_list_compared=False,
                  reference_contigs=len(rix), reference_bases=counts['ref_bases'], literal_reference_hits=ref_counts)
    (stage/'audit.json').write_text(json.dumps(report,indent=2)+'\n')
    stage.rename(dest)
    print(json.dumps(report,indent=2), flush=True)


if __name__=='__main__':
    audit(Path(sys.argv[1]).resolve())
