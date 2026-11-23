#!/usr/bin/env python3
"""Offline self-match check for the *reconstructed*, not specimen-verified, CDC_001 join.

Usage: python3 scripts/check_junction_reference.py gencode.v37.pc_translations.fa.gz > audit.tsv
The input is GENCODE human v37, matching the transcript versions in the collaborator's
construct builder. No patient file, HLA type, online sequence query or prediction is used.
"""
import argparse
import csv
import gzip
import hashlib
import re
import sys
from pathlib import Path

# Pinned public reference: see notes/fusion-targeting-decision.md for the download URL.
SHA256 = '876737650ebc439bc725419eaed7b77f509918bca66a445ee8e6c1e2d5ad6272'
TX5, TX3 = 'ENST00000440486.8', 'ENST00000313288.9'


def load_reference(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != SHA256:
        raise SystemExit('Unexpected input digest; this analysis is pinned to GENCODE v37.')
    genes = []
    parents = {}
    for record in gzip.decompress(path.read_bytes()).decode('ascii').split('>')[1:]:
        header, *lines = record.splitlines()
        fields = header.split('|')
        seq = ''.join(lines)
        genes.append((fields[2], fields[6], seq))  # ENSG, HGNC symbol (display only), translation
        if fields[1] in (TX5, TX3):
            parents[fields[1]] = seq
    return genes, (parents[TX5], parents[TX3])


def queries(fusion, start, stop):
    # All intervals internally are zero-based, end-exclusive. start:stop is the junction segment.
    yield 'junction_motif', start, stop
    yield 'long_reagent', start - 11, stop + 10
    for length in (8, 9, 10, 11):
        for i in range(max(0, start - length + 1), min(stop, len(fusion) - length + 1)):
            yield 'class_I_length_window', i, i + length
    # Idealised zero missed cleavages, trypsin K/R except before P. NOT an HLA digest.
    cuts = sorted({0, len(fusion), *(m.end() for m in re.finditer('[KR](?!P)', fusion))})
    for i, j in zip(cuts, cuts[1:]):
        if i < stop and start < j:
            yield 'predicted_tryptic', i, j


def closest_parent(peptide, parents):
    """Minimum substitutions vs a same-length contiguous window of either WT parent (no gaps)."""
    return min((sum(a != b for a, b in zip(peptide, seq[i:i+len(peptide)])), name, i + 1)
               for name, seq in zip(('FGFR3', 'TACC3'), parents)
               for i in range(len(seq) - len(peptide) + 1))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('gencode_fasta_gz', type=Path)
    args = parser.parse_args()
    reference, parents = load_reference(args.gencode_fasta_gz)
    fgfr3, tacc3 = parents
    assert (len(fgfr3), len(tacc3)) == (806, 838)
    # Apply the reported AA boundaries. A 9-nt insertion alone does not specify this translation.
    join = 'RGMG'
    start = 798
    fusion = fgfr3[:start] + join + tacc3[582:]
    out = csv.writer(sys.stdout, delimiter='\t', lineterminator='\n')
    out.writerow(('query_kind', 'fusion_start_1based', 'fusion_end_inclusive', 'peptide',
                  'n_exact_translation_records', 'n_exact_gene_ids', 'example_exact_gene_symbols',
                  'min_parent_substitutions', 'closest_parent', 'parent_start_1based'))
    for kind, i, j in queries(fusion, start, start + len(join)):
        p = fusion[i:j]
        hits = [(gid, symbol) for gid, symbol, seq in reference if p in seq]
        d, name, pos = closest_parent(p, parents)
        out.writerow((kind, i + 1, j, p, len(hits), len({gid for gid, _ in hits}),
                      ','.join(sorted({sym for _, sym in hits})[:3]), d, name, pos))
    print(f'{len(reference)} translation records; {len({r[0] for r in reference})} gene IDs. '
          'Exact matches only across reference; substitution counts only against two WT parents. '
          'No inference of presentation or safety.', file=sys.stderr)


if __name__ == '__main__':
    main()
