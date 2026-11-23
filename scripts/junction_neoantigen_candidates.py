#!/usr/bin/env python3
"""Enumerate junction-spanning peptides (potential neoepitopes) for an FGFR3-TACC3 fusion.

For a variant with a nonempty junction segment, enumerate windows overlapping that segment.
This does not establish that the peptide is foreign, binds an HLA allele, or is displayed.
This tool does not handle a direct join without junctional residues.

The output is an enumeration plus weak physicochemical annotation. It is NOT a binding
prediction: real work needs NetMHCpan/MixMHCpred/BigMHC, then an experimental binding assay.
Anchor-motif matches printed here are heuristics for triage only.

Usage:
  # from an authoritative ORF (preferred -- e.g. the case repo's constructs_aa.fa)
  python3 junction_neoantigen_candidates.py --fasta constructs_aa.fa --record observed \
      --insertion RGMG --lengths 9,10,11 --out candidates

  # or reconstruct from reference sequences (needs both UniProt FASTAs)
  python3 junction_neoantigen_candidates.py --reconstruct fgfr3.fa:1-798 tacc3.fa:583-838 \
      --insertion RGMG --out candidates

  # triage against HLA anchor heuristics
  python3 junction_neoantigen_candidates.py ... --alleles A*02:01,A*01:01,B*07:02

Outputs: <out>.tsv and <out>.fasta (for submission to NetMHCpan).
"""
import argparse
import sys

KD = dict(A=1.8, R=-4.5, N=-3.5, D=-3.5, C=2.5, Q=-3.5, E=-3.5, G=-0.4, H=-3.2, I=4.5,
          L=3.8, K=-3.9, M=1.9, F=2.8, P=-1.6, S=-0.8, T=-0.7, W=-0.9, Y=-1.3, V=4.2)

# Coarse anchor preferences: (allowed P2, allowed C-terminal residue). Deliberately permissive;
# triage only. A miss here does not prove non-binding, and a hit does not prove binding.
ANCHORS = {
    "A*02:01": (set("LMIVQAT"), set("VLIM")),
    "A*01:01": (set("TS"), set("Y")),
    "A*03:01": (set("LMVIATSR"), set("KYFR")),
    "A*24:02": (set("YF"), set("FLIMW")),
    "B*07:02": (set("P"), set("LF")),
    "B*08:01": (set("KR"), set("LFK")),
}


def read_fasta(path):
    recs, name, buf = {}, None, []
    for line in open(path):
        line = line.rstrip()
        if line.startswith(">"):
            if name:
                recs[name] = "".join(buf)
            name = line[1:].split()[0]
            buf = []
        elif name:
            buf.append(line.strip())
    if name:
        recs[name] = "".join(buf)
    return {k: v.upper() for k, v in recs.items()}


def spec_to_seq(spec):
    """'file.fa:1-798' or 'file.fa:583-838' -> subsequence."""
    path, _, rng = spec.partition(":")
    seqs = read_fasta(path)
    if len(seqs) != 1:
        raise SystemExit(f"Expected one parent sequence in {path}")
    seq = next(iter(seqs.values()))
    if not rng:
        return seq
    a, _, b = rng.partition("-")
    if not (a.isdigit() and b.isdigit() and 1 <= int(a) <= int(b) <= len(seq)):
        raise SystemExit(f"Invalid 1-based inclusive interval: {spec}")
    return seq[int(a) - 1:int(b)]


def gravy(p):
    return sum(KD.get(c, 0.0) for c in p) / len(p)


def charge(p):
    return sum(1 for c in p if c in "KR") - sum(1 for c in p if c in "DE")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fasta", help="ORF/AA FASTA (preferred)")
    ap.add_argument("--record", help="record name within --fasta")
    ap.add_argument("--reconstruct", nargs=2, metavar=("FIVE", "THREE"),
                    help="e.g. fgfr3.fa:1-798 tacc3.fa:583-838")
    ap.add_argument("--insertion", required=True, help="junction insertion residues, e.g. RGMG")
    ap.add_argument("--lengths", default="8,9,10,11")
    ap.add_argument("--alleles", default="")
    ap.add_argument("--out", default="candidates")
    a = ap.parse_args()

    a.insertion = a.insertion.strip().upper()
    if not a.insertion or not set(a.insertion) <= KD.keys():
        ap.error("need a nonempty junction amino-acid sequence")
    if bool(a.fasta) == bool(a.reconstruct):
        ap.error("choose exactly one of --fasta or --reconstruct")
    try:
        lengths = sorted(set(map(int, a.lengths.split(","))))
    except ValueError:
        ap.error("--lengths must be comma-separated integers")
    if min(lengths) < 2:
        ap.error("lengths must be at least 2 for the P2 annotation")
    if a.fasta:
        recs = read_fasta(a.fasta)
        if (not a.record and len(recs) != 1) or (a.record and a.record not in recs):
            ap.error("supply a unique --record present in the ORF FASTA")
        seq = recs[a.record] if a.record else next(iter(recs.values()))
        prov = f"{a.fasta}:{a.record or '(first record)'}"
    elif a.reconstruct:
        seq = spec_to_seq(a.reconstruct[0]) + a.insertion + spec_to_seq(a.reconstruct[1])
        prov = f"reconstructed: {a.reconstruct[0]} + {a.insertion} + {a.reconstruct[1]}"
    else:
        ap.error("need --fasta or --reconstruct")

    ins = a.insertion.upper()
    hits = [i for i in range(len(seq)) if seq.startswith(ins, i)]
    if not hits:
        sys.exit(f"insertion '{ins}' not found in sequence")
    if len(hits) > 1:
        sys.exit(f"insertion '{ins}' occurs {len(hits)} times; cannot disambiguate")
    start0 = hits[0]
    ins_pos = set(range(start0 + 1, start0 + 1 + len(ins)))   # 1-based

    alleles = [x.strip() for x in a.alleles.split(",") if x.strip()]
    for k in alleles:
        if k not in ANCHORS:
            print(f"warning: no anchor heuristic for {k}; skipping its triage", file=sys.stderr)

    alleles = list(dict.fromkeys(k for k in alleles if k in ANCHORS))
    rows = []
    for L in lengths:
        for s in range(max(1, start0 + 1 - L + 1), start0 + len(ins) + 1):
            e = s + L - 1
            if e > len(seq):
                continue
            pos = set(range(s, e + 1))
            if not (pos & ins_pos):
                continue
            p = seq[s - 1:e]
            if "*" in p or len(p) != L:
                continue
            rows.append(dict(length=L, n_insertion=len(pos & ins_pos), start=s, end=e,
                             peptide=p, p2=p[1], p_last=p[-1],
                             gravy=round(gravy(p), 2), net_charge=charge(p)))

    rows.sort(key=lambda r: (-r["n_insertion"], r["length"], r["start"]))
    if not rows:
        sys.exit("no junction-spanning peptides found; check the insertion and length range")

    with open(f"{a.out}.tsv", "w") as fh:
        cols = ["length", "n_insertion", "start", "end", "peptide", "p2", "p_last",
                "gravy", "net_charge"] + [f"anchor_{k}" for k in alleles]
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            vals = [str(r[c]) for c in cols[:9]]
            for k in alleles:
                p2ok, pok = ANCHORS[k]
                vals.append("weak" if (r["p2"] in p2ok and r["p_last"] in pok)
                            else ("partial" if (r["p2"] in p2ok or r["p_last"] in pok) else ""))
            fh.write("\t".join(vals) + "\n")

    with open(f"{a.out}.fasta", "w") as fh:
        for r in rows:
            fh.write(f">{r['peptide']}|L{r['length']}|{r['start']}-{r['end']}"
                     f"|ins{r['n_insertion']}\n{r['peptide']}\n")

    print(f"# {prov}")
    print(f"# insertion {ins} at fusion positions {min(ins_pos)}-{max(ins_pos)}")
    print(f"# {len(rows)} junction-spanning peptides of length {a.lengths}\n")
    hdr = f"{'len':>3} {'ins':>3} {'span':>9}  {'peptide':<13} {'P2':>2} {'PΩ':>2} {'GRAVY':>6} {'net':>3}"
    print(hdr)
    for r in rows:
        print(f"{r['length']:>3} {r['n_insertion']:>3} {r['start']:>4}-{r['end']:<4} "
              f"{r['peptide']:<13} {r['p2']:>2} {r['p_last']:>2} {r['gravy']:>6} {r['net_charge']:>3}")

    for k in alleles:
        p2ok, pok = ANCHORS[k]
        n_weak = sum(1 for r in rows if r["p2"] in p2ok and r["p_last"] in pok)
        n_part = sum(1 for r in rows if (r["p2"] in p2ok) ^ (r["p_last"] in pok))
        print(f"\n{k}: two-anchor matches {n_weak}/{len(rows)}, one-anchor matches {n_part}/{len(rows)}."
              " Descriptive only: neither a match nor a miss decides binding or modality.")

    print("\nAfter sequence verification: check self matches; test all actual retained alleles, not just A2.")
    print("Binding or peptide-pulsed responses do not establish natural presentation.")
    print("Test unpulsed fusion-positive targets, junction loss, HLA restriction and normal-cell sparing.")
    print(f"\nwrote {a.out}.tsv and {a.out}.fasta")


if __name__ == "__main__":
    main()
