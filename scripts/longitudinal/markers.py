#!/usr/bin/env python3
"""
markers.py

Research identity QC helper. This is a consistency screen, not clinical
genotyping and not a certified sample match. Presence-only k-mers are not
guaranteed unique genome-wide.

Subcommands:
    markers.py build candidates.tsv references.fa references.fai outdir
    markers.py bam loci.tsv input.bam output.json
    markers.py --self-test

Only the Python standard library is used. The bam subcommand shells out to
samtools as described in the contract.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict, namedtuple


# ---------------------------------------------------------------------------
# Contract constants
# ---------------------------------------------------------------------------

WINDOW_FLANK = 15
WINDOW_LEN = 2 * WINDOW_FLANK + 1          # 31
KMER_LEN = 25
KMER_OFFSET = WINDOW_FLANK - KMER_LEN // 2  # 3
KMER_CENTER = KMER_LEN // 2                 # 12

AF_MIN = 0.15
AF_MAX = 0.80
DP_MIN = 20
DP_MAX = 250
HOMALT_MIN = 0.97
HET_MIN = 0.35
HET_MAX = 0.65

MIN_SPACING_BP = 1000
MAX_PER_STATE = 400

MIN_CALLABLE_BASES = 8
MIN_BASE_QUALITY = 20
VIEW_MIN_MAPQ = 20

GATE_MIN_CALLABLE_HOMALT = 15
GATE_HOMALT_ALT_FRAC = 0.90
GATE_CONCORDANCE = 0.90
HET_BALANCE_MIN = 0.20
HET_BALANCE_MAX = 0.80

AUTOSOMES = {str(i) for i in range(1, 23)}

FASTA_ALIAS_PREFIXES = ("chr", "GRCh38#0#", "GRCh38#0#chr")

FaiEntry = namedtuple(
    "FaiEntry", "name length offset line_bases line_width"
)

_COMPLEMENT = str.maketrans("ACGT", "TGCA")


class MarkerError(Exception):
    """Base class for handled marker errors."""


class InputError(MarkerError):
    """Malformed command input."""


class FetchError(MarkerError):
    """Reference fetch problem."""


class PipelineError(MarkerError):
    """samtools pipeline problem with a sanitized reason."""

    def __init__(self, reason: str):
        self.reason = reason
        super().__init__(reason)


# ---------------------------------------------------------------------------
# Small sequence helpers
# ---------------------------------------------------------------------------

def bare_chrom(name: str) -> str:
    """Return a chromosome name without GRCh38 assembly tags or 'chr'."""
    s = (name or "").strip()
    if not s:
        return ""
    if "#" in s:
        s = s.rsplit("#", 1)[-1].strip()
    if s.lower().startswith("chr"):
        s = s[3:]
    return s


def revcomp(seq: str) -> str:
    return seq.translate(_COMPLEMENT)[::-1]


def canonical_kmer(seq: str) -> str:
    rc = revcomp(seq)
    return seq if seq <= rc else rc


def is_low_complexity(seq: str) -> bool:
    """Conservative low-complexity test suitable for short k-mers."""
    if not seq:
        return True
    n = len(seq)
    counts = Counter(seq)
    if max(counts.values()) / n > 0.60:
        return True

    run = 1
    max_run = 1
    for i in range(1, n):
        if seq[i] == seq[i - 1]:
            run += 1
            if run > max_run:
                max_run = run
        else:
            run = 1
    if max_run >= 8:
        return True

    # Maximum possible entropy for a DNA k-mer is log2(4) == 2 bits.
    entropy = 0.0
    for count in counts.values():
        p = count / n
        entropy -= p * math.log2(p)
    if entropy < 1.5:
        return True

    if n >= 2:
        dinuc = Counter(seq[i:i + 2] for i in range(n - 1))
        if dinuc and max(dinuc.values()) >= 0.45 * n:
            return True

    return False


def _ratio(numerator: int, denominator: int):
    if denominator <= 0:
        return None
    return numerator / denominator


# ---------------------------------------------------------------------------
# FAI-backed reference access
# ---------------------------------------------------------------------------

def read_fai(path: str):
    entries = {}
    with open(path, "r", encoding="utf-8") as fh:
        for line_no, line in enumerate(fh, 1):
            line = line.rstrip("\n\r")
            if not line:
                continue
            fields = line.split("\t")
            if len(fields) < 5:
                raise InputError("malformed_fai_line")
            name = fields[0]
            try:
                length = int(fields[1])
                offset = int(fields[2])
                line_bases = int(fields[3])
                line_width = int(fields[4])
            except ValueError:
                raise InputError("malformed_fai_numbers")
            if (
                not name
                or length < 0
                or offset < 0
                or line_bases <= 0
                or line_width < line_bases
            ):
                raise InputError("malformed_fai_values")
            entries[name] = FaiEntry(
                name=name,
                length=length,
                offset=offset,
                line_bases=line_bases,
                line_width=line_width,
            )
    if not entries:
        raise InputError("empty_fai")
    return entries


def fai_by_bare(entries):
    buckets = defaultdict(list)
    for name in entries:
        buckets[bare_chrom(name)].append(name)
    for names in buckets.values():
        names.sort()
    return dict(buckets)


def resolve_fasta_contig(raw: str, entries, by_bare):
    """Resolve a candidate chromosome alias to a FASTA/FAI sequence name."""
    raw = (raw or "").strip()
    bare = bare_chrom(raw)
    if raw in entries:
        return raw
    for prefix in FASTA_ALIAS_PREFIXES:
        candidate = prefix + bare
        if candidate in entries:
            return candidate
    names = by_bare.get(bare, [])
    return names[0] if names else None


def fetch_interval(fh, entry: FaiEntry, start1: int, end1: int) -> str:
    """Fetch 1-based inclusive interval from a line-wrapped FASTA."""
    if start1 < 1 or end1 < start1 or end1 > entry.length:
        raise FetchError("interval_out_of_range")

    pieces = []
    pos = start1
    while pos <= end1:
        zero = pos - 1
        line_no = zero // entry.line_bases
        col = zero % entry.line_bases
        take = min(end1 - pos + 1, entry.line_bases - col)
        file_offset = entry.offset + line_no * entry.line_width + col
        fh.seek(file_offset)
        chunk = fh.read(take)
        if len(chunk) != take:
            raise FetchError("short_fasta_read")
        pieces.append(chunk)
        pos += take

    try:
        return b"".join(pieces).decode("ascii").upper()
    except UnicodeDecodeError:
        raise FetchError("non_ascii_fasta")


# ---------------------------------------------------------------------------
# Candidate loading and build selection
# ---------------------------------------------------------------------------

CANDIDATE_COLUMNS = [
    "chrom", "pos1", "ref", "alt", "af", "dp",
    "ref_dp", "alt_dp", "gene",
]


def load_candidates(path: str):
    total = 0
    drops = Counter()
    records = []

    with open(path, "r", encoding="utf-8", newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        try:
            header = next(reader)
        except StopIteration:
            raise InputError("empty_candidates_file")

        header = [h.strip().lstrip("\ufeff") for h in header]
        index = {name: i for i, name in enumerate(header)}
        missing = [name for name in CANDIDATE_COLUMNS if name not in index]
        if missing:
            raise InputError("missing_candidates_columns")
        max_index = max(index.values())

        for row in reader:
            if not row or all(not cell.strip() for cell in row):
                continue
            total += 1
            if len(row) <= max_index:
                drops["malformed_row"] += 1
                continue

            try:
                chrom_raw = row[index["chrom"]].strip()
                pos1 = int(row[index["pos1"]].strip())
                ref = row[index["ref"]].strip().upper()
                alt = row[index["alt"]].strip().upper()
                af = float(row[index["af"]].strip())
                dp = int(row[index["dp"]].strip())
                ref_dp = int(row[index["ref_dp"]].strip())
                alt_dp = int(row[index["alt_dp"]].strip())
                gene = row[index["gene"]].strip()
            except (ValueError, IndexError):
                drops["malformed_row"] += 1
                continue

            if (
                not chrom_raw
                or pos1 <= 0
                or dp <= 0
                or ref_dp < 0
                or alt_dp < 0
                or ref_dp > dp
                or alt_dp > dp
                or ref_dp + alt_dp > dp
            ):
                drops["malformed_row"] += 1
                continue

            if (
                len(ref) != 1
                or len(alt) != 1
                or ref not in "ACGT"
                or alt not in "ACGT"
                or ref == alt
            ):
                drops["non_acgt_allele"] += 1
                continue

            chrom = bare_chrom(chrom_raw)
            if chrom not in AUTOSOMES:
                drops["not_autosomal"] += 1
                continue

            if not (AF_MIN <= af <= AF_MAX):
                drops["af_out_of_range"] += 1
                continue

            if dp < DP_MIN or dp > DP_MAX:
                drops["dp_out_of_range"] += 1
                continue

            alt_fraction = alt_dp / dp
            if alt_fraction >= HOMALT_MIN:
                state = "HOMALT"
            elif HET_MIN <= alt_fraction <= HET_MAX:
                state = "HET"
            else:
                drops["genotype_not_informative"] += 1
                continue

            if not gene:
                drops["missing_gene"] += 1
                continue

            records.append(
                {
                    "chrom": chrom,
                    "pos1": pos1,
                    "ref": ref,
                    "alt": alt,
                    "gene": gene,
                    "gene_key": gene.casefold(),
                    "state": state,
                }
            )

    return total, records, drops


def select_markers(records, entries, by_bare, fasta_handle):
    buckets = defaultdict(list)
    for record in records:
        buckets[record["chrom"]].append(record)

    for chrom in buckets:
        buckets[chrom].sort(
            key=lambda r: (r["pos1"], r["ref"], r["alt"], r["gene"])
        )

    contig_for_chrom = {}
    for chrom in buckets:
        contig_for_chrom[chrom] = resolve_fasta_contig(
            chrom, entries, by_bare
        )

    used_genes = set()
    used_kmers = set()
    last_pos = {}
    caps = {"HOMALT": 0, "HET": 0}
    selected = []
    drops = Counter()
    examined = 0

    def evaluate(record, chrom):
        gene_key = record["gene_key"]
        if gene_key in used_genes:
            return None, "duplicate_gene"

        last = last_pos.get(chrom)
        if last is not None and record["pos1"] - last < MIN_SPACING_BP:
            return None, "spacing_too_close"

        contig_name = contig_for_chrom.get(chrom)
        if contig_name is None:
            return None, "contig_not_in_fasta"
        entry = entries[contig_name]

        start1 = record["pos1"] - WINDOW_FLANK
        end1 = record["pos1"] + WINDOW_FLANK
        if start1 < 1 or end1 > entry.length:
            return None, "window_out_of_range"

        try:
            window = fetch_interval(fasta_handle, entry, start1, end1)
        except (OSError, FetchError):
            return None, "fasta_read_error"

        if len(window) != WINDOW_LEN:
            return None, "fasta_read_error"
        if window[WINDOW_FLANK] != record["ref"]:
            return None, "ref_mismatch"
        if any(ch not in "ACGT" for ch in window):
            return None, "n_in_window"

        kmer = window[KMER_OFFSET:KMER_OFFSET + KMER_LEN]
        if len(kmer) != KMER_LEN:
            return None, "window_out_of_range"
        if kmer[KMER_CENTER] != record["ref"]:
            return None, "ref_mismatch"

        alt_kmer = (
            kmer[:KMER_CENTER] + record["alt"] + kmer[KMER_CENTER + 1:]
        )

        if is_low_complexity(kmer) or is_low_complexity(alt_kmer):
            return None, "low_complexity"

        ref_canonical = canonical_kmer(kmer)
        alt_canonical = canonical_kmer(alt_kmer)
        if ref_canonical == alt_canonical:
            return None, "revcomp_collision"
        if ref_canonical in used_kmers or alt_canonical in used_kmers:
            return None, "duplicate_kmer"

        return (kmer, alt_kmer), None

    chrom_order = sorted(buckets.keys(), key=lambda c: int(c))
    indices = {chrom: 0 for chrom in chrom_order}
    active = list(chrom_order)

    while active and (
        caps["HOMALT"] < MAX_PER_STATE or caps["HET"] < MAX_PER_STATE
    ):
        next_active = []

        for chrom in active:
            if (
                caps["HOMALT"] >= MAX_PER_STATE
                and caps["HET"] >= MAX_PER_STATE
            ):
                break

            bucket = buckets[chrom]
            i = indices[chrom]
            n = len(bucket)

            while i < n:
                record = bucket[i]
                i += 1
                examined += 1

                kmers, reason = evaluate(record, chrom)
                if reason is not None:
                    drops[reason] += 1
                    continue

                state = record["state"]
                if caps[state] >= MAX_PER_STATE:
                    drops["state_cap_full"] += 1
                    continue

                selected.append(
                    {
                        "chrom": chrom,
                        "pos1": record["pos1"],
                        "ref": record["ref"],
                        "alt": record["alt"],
                        "state": state,
                        "gene": record["gene"],
                        "gene_key": record["gene_key"],
                        "kmer": kmers[0],
                        "alt_kmer": kmers[1],
                    }
                )
                used_genes.add(record["gene_key"])
                used_kmers.add(canonical_kmer(kmers[0]))
                used_kmers.add(canonical_kmer(kmers[1]))
                last_pos[chrom] = record["pos1"]
                caps[state] += 1
                break

            indices[chrom] = i
            if i < n:
                next_active.append(chrom)

        active = next_active

    return selected, examined, drops


# ---------------------------------------------------------------------------
# Output helpers
# ---------------------------------------------------------------------------

def _ensure_parent(path: str):
    parent = os.path.dirname(os.path.abspath(path))
    if parent:
        os.makedirs(parent, exist_ok=True)


def write_text(path: str, text: str):
    _ensure_parent(path)
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)
    os.replace(tmp, path)


def write_json(path: str, obj):
    _ensure_parent(path)
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(obj, fh, indent=2, sort_keys=True)
        fh.write("\n")
    os.replace(tmp, path)


# ---------------------------------------------------------------------------
# build command
# ---------------------------------------------------------------------------

def cmd_build(candidates_path: str, fasta_path: str,
              fai_path: str, outdir: str) -> int:
    total_candidates, records, drops = load_candidates(candidates_path)
    entries = read_fai(fai_path)
    by_bare = fai_by_bare(entries)

    os.makedirs(outdir, exist_ok=True)

    with open(fasta_path, "rb") as fasta_handle:
        selected, examined, selection_drops = select_markers(
            records, entries, by_bare, fasta_handle
        )

    drops.update(selection_drops)

    selected.sort(
        key=lambda r: (int(r["chrom"]), r["pos1"], r["ref"], r["alt"])
    )

    for number, locus in enumerate(selected, 1):
        locus["id"] = "fp_%04d" % number

    loci_lines = ["id\tchrom\tpos1\tref\talt\tstate\n"]
    words_lines = ["label\tword\n"]

    for locus in selected:
        loci_lines.append(
            "%s\t%s\t%d\t%s\t%s\t%s\n"
            % (
                locus["id"],
                locus["chrom"],
                locus["pos1"],
                locus["ref"],
                locus["alt"],
                locus["state"],
            )
        )
        words_lines.append(
            "%s_R\t%s\n" % (locus["id"], locus["kmer"])
        )
        words_lines.append(
            "%s_A\t%s\n" % (locus["id"], locus["alt_kmer"])
        )

    drop_counts = {
        key: int(value) for key, value in sorted(drops.items())
    }

    counts = {
        "candidates_total": total_candidates,
        "candidates_examined": examined,
        "unexamined_due_to_cap": max(0, len(records) - examined),
        "selected_loci": len(selected),
        "selected_homalt": sum(
            1 for r in selected if r["state"] == "HOMALT"
        ),
        "selected_het": sum(
            1 for r in selected if r["state"] == "HET"
        ),
        "selected_genes": len({r["gene_key"] for r in selected}),
        "selected_chromosomes": len({r["chrom"] for r in selected}),
    }

    summary = {
        "schema_version": 1,
        "status": "ok",
        "counts": counts,
        "drop_reasons": drop_counts,
        "parameters": {
            "window_flank": WINDOW_FLANK,
            "kmer_length": KMER_LEN,
            "min_spacing_bp": MIN_SPACING_BP,
            "max_per_state": MAX_PER_STATE,
            "af_min": AF_MIN,
            "af_max": AF_MAX,
            "dp_min": DP_MIN,
            "dp_max": DP_MAX,
            "homalt_min": HOMALT_MIN,
            "het_min": HET_MIN,
            "het_max": HET_MAX,
        },
        "notes": [
            "Research identity QC consistency screen; not a certified sample match.",
            "Presence-only k-mers are not guaranteed unique genome-wide.",
        ],
    }

    write_text(os.path.join(outdir, "loci.tsv"), "".join(loci_lines))
    write_text(os.path.join(outdir, "words.tsv"), "".join(words_lines))
    write_json(os.path.join(outdir, "summary.json"), summary)

    print(
        "build_summary candidates=%d selected=%d homalt=%d het=%d drops=%d"
        % (
            total_candidates,
            counts["selected_loci"],
            counts["selected_homalt"],
            counts["selected_het"],
            sum(drop_counts.values()),
        )
    )
    return 0


# ---------------------------------------------------------------------------
# bam command
# ---------------------------------------------------------------------------

LOCI_COLUMNS = ["id", "chrom", "pos1", "ref", "alt", "state"]


def load_loci(path: str):
    loci = []
    stats = {"invalid_loci_rows": 0, "duplicate_loci_rows": 0}
    seen = set()

    with open(path, "r", encoding="utf-8", newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        try:
            header = next(reader)
        except StopIteration:
            raise InputError("empty_loci_file")

        header = [h.strip().lstrip("\ufeff") for h in header]
        index = {name: i for i, name in enumerate(header)}
        missing = [name for name in LOCI_COLUMNS if name not in index]
        if missing:
            raise InputError("missing_loci_columns")
        max_index = max(index.values())

        for row in reader:
            if not row or all(not cell.strip() for cell in row):
                continue
            if len(row) <= max_index:
                stats["invalid_loci_rows"] += 1
                continue

            try:
                chrom = bare_chrom(row[index["chrom"]].strip())
                pos1 = int(row[index["pos1"]].strip())
                ref = row[index["ref"]].strip().upper()
                alt = row[index["alt"]].strip().upper()
                state = row[index["state"]].strip().upper()
            except (ValueError, IndexError):
                stats["invalid_loci_rows"] += 1
                continue

            if (
                not chrom
                or pos1 <= 0
                or state not in ("HOMALT", "HET")
                or len(ref) != 1
                or len(alt) != 1
                or ref not in "ACGT"
                or alt not in "ACGT"
                or ref == alt
            ):
                stats["invalid_loci_rows"] += 1
                continue

            key = (chrom, pos1)
            if key in seen:
                stats["duplicate_loci_rows"] += 1
                continue
            seen.add(key)

            loci.append(
                {
                    "chrom": chrom,
                    "pos1": pos1,
                    "ref": ref,
                    "alt": alt,
                    "state": state,
                }
            )

    return loci, stats


def get_bam_contigs(bam_path: str):
    try:
        proc = subprocess.run(
            ["samtools", "view", "-H", bam_path],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            timeout=120,
            check=False,
        )
    except FileNotFoundError:
        raise PipelineError("samtools_not_found")
    except subprocess.TimeoutExpired:
        raise PipelineError("samtools_header_timeout")
    except OSError:
        raise PipelineError("samtools_start_failed")

    if proc.returncode != 0:
        raise PipelineError("samtools_header_failed")

    text = proc.stdout.decode("utf-8", "replace")
    contigs = []
    for line in text.splitlines():
        if not line.startswith("@SQ"):
            continue
        fields = line.split("\t")
        for field in fields[1:]:
            if field.startswith("SN:"):
                name = field[3:]
                if name:
                    contigs.append(name)
                break

    if not contigs:
        raise PipelineError("bam_header_has_no_contigs")
    return contigs


def resolve_bam_contig(raw: str, contig_set) -> str:
    raw = (raw or "").strip()
    bare = bare_chrom(raw)
    if raw in contig_set:
        return raw
    for prefix in FASTA_ALIAS_PREFIXES:
        candidate = prefix + bare
        if candidate in contig_set:
            return candidate
    matches = sorted(c for c in contig_set if bare_chrom(c) == bare)
    return matches[0] if matches else None


def run_samtools_pipeline(bam_path: str, bed_path: str) -> str:
    view_cmd = [
        "samtools", "view",
        "-M",
        "-L", bed_path,
        "-u",
        "-F", "0xF04",       # unmapped, secondary, QC-fail, duplicate, supplementary
        "-q", str(VIEW_MIN_MAPQ),
        bam_path,
    ]
    mpileup_cmd = [
        "samtools", "mpileup",
        "-B",
        "-Q", str(MIN_BASE_QUALITY),
        "-l", bed_path,
        "-",
    ]

    view_stderr = tempfile.TemporaryFile()
    try:
        try:
            view_proc = subprocess.Popen(
                view_cmd,
                stdout=subprocess.PIPE,
                stderr=view_stderr,
            )
        except FileNotFoundError:
            raise PipelineError("samtools_not_found")
        except OSError:
            raise PipelineError("samtools_start_failed")

        try:
            mpileup_proc = subprocess.Popen(
                mpileup_cmd,
                stdin=view_proc.stdout,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )
        except FileNotFoundError:
            view_proc.kill()
            view_proc.wait()
            raise PipelineError("samtools_not_found")
        except OSError:
            view_proc.kill()
            view_proc.wait()
            raise PipelineError("samtools_start_failed")

        if view_proc.stdout is not None:
            view_proc.stdout.close()

        try:
            output, _mpileup_stderr = mpileup_proc.communicate(timeout=600)
        except subprocess.TimeoutExpired:
            mpileup_proc.kill()
            view_proc.kill()
            try:
                mpileup_proc.communicate(timeout=5)
            except Exception:
                pass
            try:
                view_proc.wait(timeout=5)
            except Exception:
                pass
            raise PipelineError("samtools_timeout")
        except Exception:
            try:
                mpileup_proc.kill()
            except Exception:
                pass
            try:
                view_proc.kill()
            except Exception:
                pass
            raise PipelineError("samtools_pipeline_failed")

        view_rc = view_proc.wait()

        if mpileup_proc.returncode != 0:
            raise PipelineError("mpileup_failed")
        if view_rc != 0:
            raise PipelineError("view_failed")

        return output.decode("utf-8", "replace")
    finally:
        view_stderr.close()


def parse_pileup_bases(bases: str, qualities: str,
                       ref: str, alt: str,
                       min_q: int = MIN_BASE_QUALITY):
    ref = ref.upper()
    alt = alt.upper()

    ref_count = 0
    alt_count = 0
    other_count = 0
    low_quality = 0
    malformed = False

    i = 0
    qi = 0
    n = len(bases)

    while i < n:
        ch = bases[i]

        if ch == "^":
            if i + 1 >= n:
                malformed = True
                break
            i += 2
            continue

        if ch == "$":
            i += 1
            continue

        if ch in "+-":
            i += 1
            start = i
            while i < n and bases[i].isdigit():
                i += 1
            if i == start:
                malformed = True
                break
            try:
                indel_len = int(bases[start:i])
            except ValueError:
                malformed = True
                break
            if indel_len < 0 or i + indel_len > n:
                malformed = True
                break
            i += indel_len
            continue

        if qi >= len(qualities):
            malformed = True
            break

        quality_char = qualities[qi]
        qi += 1
        i += 1

        if ch in "*<>#":
            continue
        if ch in "Nn":
            continue

        if ch in ".,":
            base = ref
        else:
            base = ch.upper()

        if base not in "ACGT":
            other_count += 1
            continue

        qv = ord(quality_char) - 33
        if qv < min_q:
            low_quality += 1
            continue

        if base == alt:
            alt_count += 1
        elif base == ref:
            ref_count += 1
        else:
            other_count += 1

    if qi != len(qualities):
        malformed = True

    return {
        "ref": ref_count,
        "alt": alt_count,
        "other": other_count,
        "lowq": low_quality,
        "malformed": malformed,
    }


def parse_pileup_output(text: str, site_by_key):
    observations = {}
    malformed_lines = 0

    for line in text.splitlines():
        if not line.strip():
            continue

        fields = line.split("\t")
        if len(fields) < 6:
            malformed_lines += 1
            continue

        try:
            pos1 = int(fields[1])
        except ValueError:
            malformed_lines += 1
            continue

        key = (fields[0], pos1)
        locus = site_by_key.get(key)
        if locus is None:
            continue

        counts = parse_pileup_bases(
            fields[4], fields[5], locus["ref"], locus["alt"]
        )
        if counts.pop("malformed"):
            malformed_lines += 1
            continue

        if key in observations:
            existing = observations[key]
            for field in ("ref", "alt", "other", "lowq"):
                existing[field] += counts[field]
        else:
            observations[key] = counts

    return observations, malformed_lines


def summarize_observations(loci, site_by_key, observations,
                           contig_missing: int, malformed_lines: int,
                           load_stats=None):
    if load_stats is None:
        load_stats = {}

    counts = {
        "loci_total": 0,
        "loci_homalt": 0,
        "loci_het": 0,
        "sites_submitted": 0,
        "contig_missing_sites": 0,
        "sites_with_pileup": 0,
        "callable_sites": 0,
        "low_coverage_sites": 0,
        "missing_pileup_sites": 0,
        "malformed_pileup_lines": 0,
        "callable_homalt": 0,
        "homalt_concordant": 0,
        "homalt_unexpected_ref": 0,
        "callable_het": 0,
        "het_balanced": 0,
        "informative_bases": 0,
        "low_quality_bases": 0,
        "other_bases": 0,
        "invalid_loci_rows": int(load_stats.get("invalid_loci_rows", 0)),
        "duplicate_loci_rows": int(load_stats.get("duplicate_loci_rows", 0)),
    }

    for locus in loci:
        counts["loci_total"] += 1
        if locus["state"] == "HOMALT":
            counts["loci_homalt"] += 1
        else:
            counts["loci_het"] += 1

    counts["sites_submitted"] = len(site_by_key)
    counts["contig_missing_sites"] = contig_missing
    counts["malformed_pileup_lines"] = malformed_lines

    homalt_alt_fraction_sum = 0.0
    het_alt_fraction_sum = 0.0

    for key, locus in site_by_key.items():
        observation = observations.get(key)
        if observation is None:
            counts["missing_pileup_sites"] += 1
            continue

        counts["sites_with_pileup"] += 1

        ref_count = int(observation.get("ref", 0))
        alt_count = int(observation.get("alt", 0))
        informative = ref_count + alt_count

        counts["informative_bases"] += informative
        counts["low_quality_bases"] += int(observation.get("lowq", 0))
        counts["other_bases"] += int(observation.get("other", 0))

        if informative < MIN_CALLABLE_BASES:
            counts["low_coverage_sites"] += 1
            continue

        counts["callable_sites"] += 1
        alt_fraction = alt_count / informative

        if locus["state"] == "HOMALT":
            counts["callable_homalt"] += 1
            homalt_alt_fraction_sum += alt_fraction
            if alt_fraction >= GATE_HOMALT_ALT_FRAC:
                counts["homalt_concordant"] += 1
            else:
                counts["homalt_unexpected_ref"] += 1
        else:
            counts["callable_het"] += 1
            het_alt_fraction_sum += alt_fraction
            if HET_BALANCE_MIN <= alt_fraction <= HET_BALANCE_MAX:
                counts["het_balanced"] += 1

    homalt_concordance = _ratio(
        counts["homalt_concordant"], counts["callable_homalt"]
    )
    het_balance = _ratio(counts["het_balanced"], counts["callable_het"])
    unexpected_ref_fraction = _ratio(
        counts["homalt_unexpected_ref"], counts["callable_homalt"]
    )
    homalt_mean_alt_fraction = _ratio(
        homalt_alt_fraction_sum, counts["callable_homalt"]
    )
    het_mean_alt_fraction = _ratio(
        het_alt_fraction_sum, counts["callable_het"]
    )

    if counts["callable_homalt"] < GATE_MIN_CALLABLE_HOMALT:
        gate = "not_evaluable"
    elif homalt_concordance is not None and homalt_concordance >= GATE_CONCORDANCE:
        gate = "consistent_at_tested_sites"
    else:
        gate = "hold_for_review"

    return {
        "schema_version": 1,
        "status": "ok",
        "mode": "identity_consistency_screen",
        "gate": gate,
        "counts": counts,
        "fractions": {
            "homalt_concordance": homalt_concordance,
            "het_balance": het_balance,
            "homalt_unexpected_ref_fraction": unexpected_ref_fraction,
            "homalt_mean_alt_fraction": homalt_mean_alt_fraction,
            "het_mean_alt_fraction": het_mean_alt_fraction,
        },
        "thresholds": {
            "min_callable_informative_bases": MIN_CALLABLE_BASES,
            "min_base_quality": MIN_BASE_QUALITY,
            "min_callable_homalt": GATE_MIN_CALLABLE_HOMALT,
            "homalt_alt_fraction_cutoff": GATE_HOMALT_ALT_FRAC,
            "concordance_cutoff": GATE_CONCORDANCE,
            "het_balance_min": HET_BALANCE_MIN,
            "het_balance_max": HET_BALANCE_MAX,
        },
        "notes": [
            "Research identity QC consistency screen; not a certified sample match.",
            "HOMALT loci are decisive; HET balance is reported but is not gated under LOH.",
            "Presence-only k-mers are not guaranteed unique genome-wide.",
        ],
    }


def pipeline_error_report(reason: str, loci, load_stats,
                          sites_submitted: int = 0,
                          contig_missing: int = 0):
    counts = {
        "loci_total": len(loci),
        "loci_homalt": sum(1 for r in loci if r["state"] == "HOMALT"),
        "loci_het": sum(1 for r in loci if r["state"] == "HET"),
        "sites_submitted": sites_submitted,
        "contig_missing_sites": contig_missing,
        "invalid_loci_rows": int(load_stats.get("invalid_loci_rows", 0)),
        "duplicate_loci_rows": int(load_stats.get("duplicate_loci_rows", 0)),
    }
    return {
        "schema_version": 1,
        "status": "error",
        "gate": "not_evaluable",
        "reason": reason,
        "counts": counts,
        "notes": [
            "Research identity QC consistency screen; not a certified sample match.",
            "No sites or identifiers are included in this aggregate report.",
        ],
    }


def cmd_bam(loci_path: str, bam_path: str, out_path: str) -> int:
    loci, load_stats = load_loci(loci_path)

    if not loci:
        report = summarize_observations(
            [], {}, {}, 0, 0, load_stats
        )
        write_json(out_path, report)
        print("bam_summary gate=not_evaluable callable_homalt=0")
        return 0

    try:
        contigs = get_bam_contigs(bam_path)
    except PipelineError as exc:
        report = pipeline_error_report(exc.reason, loci, load_stats)
        write_json(out_path, report)
        print("bam_error reason=%s" % exc.reason, file=sys.stderr)
        return 2

    contig_set = set(contigs)
    site_by_key = {}
    contig_missing = 0

    for locus in loci:
        alias = resolve_bam_contig(locus["chrom"], contig_set)
        if alias is None:
            contig_missing += 1
            continue
        key = (alias, locus["pos1"])
        if key in site_by_key:
            continue
        site_by_key[key] = locus

    if not site_by_key:
        report = summarize_observations(
            loci, {}, {}, contig_missing, 0, load_stats
        )
        write_json(out_path, report)
        print(
            "bam_summary gate=%s callable_homalt=0"
            % report["gate"]
        )
        return 0

    bed_path = None
    try:
        fd, bed_path = tempfile.mkstemp(
            prefix="markers_", suffix=".bed"
        )
        with os.fdopen(fd, "w", encoding="utf-8", newline="\n") as bed:
            for alias, pos1 in sorted(
                site_by_key.keys(), key=lambda item: (item[0], item[1])
            ):
                bed.write("%s\t%d\t%d\n" % (alias, pos1 - 1, pos1))

        pileup_text = run_samtools_pipeline(bam_path, bed_path)
        observations, malformed_lines = parse_pileup_output(
            pileup_text, site_by_key
        )
        report = summarize_observations(
            loci,
            site_by_key,
            observations,
            contig_missing,
            malformed_lines,
            load_stats,
        )
        write_json(out_path, report)
        print(
            "bam_summary gate=%s callable_homalt=%d concordant=%d"
            % (
                report["gate"],
                report["counts"]["callable_homalt"],
                report["counts"]["homalt_concordant"],
            )
        )
        return 0

    except PipelineError as exc:
        report = pipeline_error_report(
            exc.reason,
            loci,
            load_stats,
            sites_submitted=len(site_by_key),
            contig_missing=contig_missing,
        )
        write_json(out_path, report)
        print("bam_error reason=%s" % exc.reason, file=sys.stderr)
        return 2

    finally:
        if bed_path:
            try:
                os.unlink(bed_path)
            except OSError:
                pass


# ---------------------------------------------------------------------------
# Self-tests
# ---------------------------------------------------------------------------

def _pseudo_seq(length: int, seed: int) -> str:
    bases = "ACGT"
    value = seed & 0xFFFFFFFF
    out = []
    for _ in range(length):
        value = (1664525 * value + 1013904223) & 0xFFFFFFFF
        out.append(bases[(value >> 16) & 3])
    return "".join(out)


def _write_fasta_and_fai(path: str, sequences, width: int = 60):
    fai_lines = []
    with open(path, "w", encoding="ascii", newline="\n") as fh:
        offset = 0
        for name, sequence in sequences:
            header = ">" + name + "\n"
            fh.write(header)
            data_offset = offset + len(header)
            for i in range(0, len(sequence), width):
                fh.write(sequence[i:i + width] + "\n")
            line_count = (len(sequence) + width - 1) // width
            offset = data_offset + len(sequence) + line_count
            fai_lines.append(
                "%s\t%d\t%d\t%d\t%d\n"
                % (name, len(sequence), data_offset, width, width + 1)
            )
    with open(path + ".fai", "w", encoding="ascii", newline="\n") as fh:
        fh.writelines(fai_lines)


def _alleles(sequence: str, pos1: int):
    ref = sequence[pos1 - 1]
    alt = "ACGT"[("ACGT".index(ref) + 1) % 4]
    return ref, alt


def _choose_sites(sequence: str, count: int, used_kmers,
                  min_gap: int = 1100, start: int = 200):
    chosen = []
    last = None
    upper = len(sequence) - WINDOW_FLANK - 2
    for pos1 in range(start, upper):
        if last is not None and pos1 - last < min_gap:
            continue
        window = sequence[pos1 - 1 - WINDOW_FLANK:pos1 + WINDOW_FLANK]
        if len(window) != WINDOW_LEN:
            continue
        ref = window[WINDOW_FLANK]
        if ref not in "ACGT":
            continue
        alt = "ACGT"[("ACGT".index(ref) + 1) % 4]
        kmer = window[KMER_OFFSET:KMER_OFFSET + KMER_LEN]
        alt_kmer = kmer[:KMER_CENTER] + alt + kmer[KMER_CENTER + 1:]
        if is_low_complexity(kmer) or is_low_complexity(alt_kmer):
            continue
        c1 = canonical_kmer(kmer)
        c2 = canonical_kmer(alt_kmer)
        if c1 == c2 or c1 in used_kmers or c2 in used_kmers:
            continue
        used_kmers.add(c1)
        used_kmers.add(c2)
        chosen.append(pos1)
        last = pos1
        if len(chosen) >= count:
            break
    return chosen


def _test_kmers_and_orientation():
    assert bare_chrom("chr1") == "1"
    assert bare_chrom("1") == "1"
    assert bare_chrom("GRCh38#0#chr1") == "1"
    assert revcomp("ACGT") == "ACGT"
    assert revcomp("AACC") == "GGTT"
    assert canonical_kmer("AACC") == "AACC"
    assert is_low_complexity("AAAAAAAAAAAAAAAAAAAAAAAAA")
    assert is_low_complexity("ACACACACACACACACACACACACA")
    assert not is_low_complexity("ACGTTGCAAGTCCTAGGATCCGTAC")


def _test_pileup_parser():
    counts = parse_pileup_bases(
        "^].$.,G+2ttT*", "IIIIII", "A", "G"
    )
    assert not counts["malformed"]
    assert counts["ref"] == 3
    assert counts["alt"] == 1
    assert counts["other"] == 1
    assert counts["lowq"] == 0

    low = parse_pileup_bases(".", "!", "A", "G")
    assert low["ref"] == 0
    assert low["lowq"] == 1
    assert not low["malformed"]

    ambiguous = parse_pileup_bases("Nn.,", "IIII", "A", "G")
    assert ambiguous["ref"] == 2
    assert ambiguous["alt"] == 0
    assert not ambiguous["malformed"]

    indel = parse_pileup_bases(
        ".+10ACGTACGTAC.", "II", "A", "G"
    )
    assert indel["ref"] == 2
    assert not indel["malformed"]

    malformed = parse_pileup_bases(".,", "I", "A", "G")
    assert malformed["malformed"]


def _test_fai_fetch():
    with tempfile.TemporaryDirectory() as tmp:
        fasta = os.path.join(tmp, "ref.fa")
        sequence = "ACGT" * 40
        _write_fasta_and_fai(
            fasta, [("GRCh38#0#chr1", sequence)], width=10
        )
        entries = read_fai(fasta + ".fai")
        by_bare = fai_by_bare(entries)

        name = resolve_fasta_contig("1", entries, by_bare)
        assert name == "GRCh38#0#chr1"
        assert resolve_fasta_contig("chr1", entries, by_bare) == name

        entry = entries[name]
        with open(fasta, "rb") as fh:
            assert fetch_interval(fh, entry, 1, 31) == sequence[0:31]
            assert fetch_interval(fh, entry, 8, 22) == sequence[7:22]
            assert fetch_interval(fh, entry, 160, 160) == sequence[159]

        with open(fasta, "rb") as fh:
            try:
                fetch_interval(fh, entry, 0, 10)
            except FetchError:
                pass
            else:
                raise AssertionError("expected out-of-range fetch failure")


def _test_selection_and_build():
    with tempfile.TemporaryDirectory() as tmp:
        seq1 = _pseudo_seq(6000, 7)
        seq2 = _pseudo_seq(6000, 11)
        fasta = os.path.join(tmp, "ref.fa")
        _write_fasta_and_fai(
            fasta,
            [
                ("GRCh38#0#chr1", seq1),
                ("GRCh38#0#chr2", seq2),
            ],
            width=60,
        )

        used = set()
        sites1 = _choose_sites(seq1, 2, used)
        sites2 = _choose_sites(seq2, 2, used)
        assert len(sites1) == 2
        assert len(sites2) == 2

        p1, p2 = sites1
        p3, p4 = sites2
        p5 = p4 + 1100
        if p5 > len(seq2) - WINDOW_FLANK - 2:
            p5 = p4 + 50
        p6 = min(
            len(seq2) - WINDOW_FLANK - 2,
            p5 + 50,
        )

        header = [
            "chrom", "pos1", "ref", "alt", "af", "dp",
            "ref_dp", "alt_dp", "gene",
        ]

        def row(chrom, pos1, gene, state, ref_override=None):
            ref, alt = _alleles(
                seq1 if chrom in ("1", "chr1") else seq2, pos1
            )
            if ref_override is not None:
                ref = ref_override
            if state == "HOMALT":
                ref_dp, alt_dp = 2, 98
            else:
                ref_dp, alt_dp = 50, 50
            return [
                chrom, str(pos1), ref, alt, "0.5", "100",
                str(ref_dp), str(alt_dp), gene,
            ]

        rows = [header]
        rows.append(row("1", p1, "geneA", "HOMALT"))
        rows.append(row("chr1", p1 + 300, "geneB", "HET"))
        rows.append(row("chr1", p2, "geneC", "HET"))
        rows.append(row("chr2", p3, "geneD", "HET"))
        rows.append(row("2", p4, "geneE", "HOMALT"))

        wrong_ref = "ACGT"[
            ("ACGT".index(seq2[p5 - 1]) + 2) % 4
        ]
        rows.append(row("2", p5, "geneF", "HOMALT", wrong_ref))
        rows.append(row("2", p6, "geneA", "HET"))

        candidates = os.path.join(tmp, "candidates.tsv")
        with open(candidates, "w", encoding="utf-8", newline="\n") as fh:
            writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
            writer.writerows(rows)

        outdir = os.path.join(tmp, "out")
        assert cmd_build(
            candidates, fasta, fasta + ".fai", outdir
        ) == 0

        with open(
            os.path.join(outdir, "loci.tsv"),
            "r", encoding="utf-8", newline="",
        ) as fh:
            loci_reader = csv.DictReader(fh, delimiter="\t")
            loci = list(loci_reader)
            assert loci_reader.fieldnames == [
                "id", "chrom", "pos1", "ref", "alt", "state"
            ]

        assert len(loci) == 4
        assert [r["id"] for r in loci] == [
            "fp_0001", "fp_0002", "fp_0003", "fp_0004"
        ]
        assert {r["chrom"] for r in loci} == {"1", "2"}
        assert sum(1 for r in loci if r["state"] == "HOMALT") == 2
        assert sum(1 for r in loci if r["state"] == "HET") == 2

        with open(
            os.path.join(outdir, "words.tsv"),
            "r", encoding="utf-8", newline="",
        ) as fh:
            words_reader = csv.DictReader(fh, delimiter="\t")
            words = list(words_reader)
            assert words_reader.fieldnames == ["label", "word"]

        assert len(words) == 8
        by_locus = {}
        for entry in words:
            label = entry["label"]
            assert label.endswith("_R") or label.endswith("_A")
            locus_id = label[:-2]
            by_locus.setdefault(locus_id, {})[label[-1]] = entry["word"]

        for locus in loci:
            pair = by_locus[locus["id"]]
            ref_word = pair["R"]
            alt_word = pair["A"]
            assert len(ref_word) == KMER_LEN
            assert len(alt_word) == KMER_LEN
            differences = [
                i for i in range(KMER_LEN)
                if ref_word[i] != alt_word[i]
            ]
            assert differences == [KMER_CENTER]

        with open(
            os.path.join(outdir, "summary.json"),
            "r", encoding="utf-8",
        ) as fh:
            summary = json.load(fh)

        assert summary["counts"]["selected_loci"] == 4
        assert summary["counts"]["selected_homalt"] == 2
        assert summary["counts"]["selected_het"] == 2
        assert summary["counts"]["selected_chromosomes"] == 2
        assert summary["drop_reasons"]["spacing_too_close"] >= 1
        assert summary["drop_reasons"]["ref_mismatch"] >= 1
        assert summary["drop_reasons"]["duplicate_gene"] >= 1


def _test_gate_and_empty_summary():
    assert evaluate_gate_for_test(14, 14) == "not_evaluable"
    assert evaluate_gate_for_test(15, 14) == "consistent_at_tested_sites"
    assert evaluate_gate_for_test(15, 13) == "hold_for_review"
    assert evaluate_gate_for_test(0, 0) == "not_evaluable"

    report = summarize_observations([], {}, {}, 0, 0, {})
    assert report["gate"] == "not_evaluable"
    assert report["fractions"]["homalt_concordance"] is None
    assert report["fractions"]["het_balance"] is None


def evaluate_gate_for_test(callable_homalt: int,
                           homalt_concordant: int) -> str:
    if callable_homalt < GATE_MIN_CALLABLE_HOMALT:
        return "not_evaluable"
    concordance = _ratio(homalt_concordant, callable_homalt)
    if concordance is not None and concordance >= GATE_CONCORDANCE:
        return "consistent_at_tested_sites"
    return "hold_for_review"


def run_self_tests() -> int:
    _test_kmers_and_orientation()
    _test_pileup_parser()
    _test_fai_fetch()
    _test_selection_and_build()
    _test_gate_and_empty_summary()
    print("self-test: ok")
    return 0


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def main(argv=None) -> int:
    os.umask(0o077)  # individual marker panel is private, even for public input data
    argv = list(sys.argv[1:] if argv is None else argv)

    if "--self-test" in argv:
        return run_self_tests()

    parser = argparse.ArgumentParser(
        prog="markers.py",
        description=(
            "Research identity QC marker builder and bounded pileup screen. "
            "Not clinical genotyping."
        ),
    )
    subparsers = parser.add_subparsers(dest="command", required=True)

    build_parser = subparsers.add_parser(
        "build", help="select private identity-QC loci and k-mer words"
    )
    build_parser.add_argument("candidates")
    build_parser.add_argument("fasta")
    build_parser.add_argument("fai")
    build_parser.add_argument("outdir")

    bam_parser = subparsers.add_parser(
        "bam", help="aggregate consistency screen over selected sites"
    )
    bam_parser.add_argument("loci")
    bam_parser.add_argument("bam")
    bam_parser.add_argument("output")

    args = parser.parse_args(argv)

    try:
        if args.command == "build":
            return cmd_build(
                args.candidates, args.fasta, args.fai, args.outdir
            )
        if args.command == "bam":
            return cmd_bam(args.loci, args.bam, args.output)
    except (InputError, FetchError, OSError) as exc:
        print("error: %s" % exc, file=sys.stderr)
        return 2

    return 1


if __name__ == "__main__":
    sys.exit(main())
