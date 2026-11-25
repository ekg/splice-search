#!/usr/bin/env python3
"""paired_sv.py -- local research scout for split-read junctions and
pair-level library discordance inside one GRCh38 target interval.

    paired_sv.py tumour.bam normal.bam regions.json outdir
    paired_sv.py --self-test

What it does
------------
1. Streams `samtools view -F 3844 -q 20` over ONE target interval
   (`contig:start0+1-end0`) from each indexed BAM. Exactly one pass per
   BAM, indexed region query only.
2. For every primary record carrying an SA tag, pairs the primary arm with
   each SA partner arm (partner may be near, distal, or off-contig, and may
   be on either strand). Arm length is the sum of M/=/X only; I/D/N/S/H are
   handled explicitly for query/reference arithmetic. Query order is
   computed in ORIGINAL-read coordinates (reverse records are flipped), so
   H- and S-clipped partners and reverse-strand arms order correctly.
3. Keeps a pair only if: both arms >= 30 aligned bp, both MAPQ >= 20, the
   gap OR overlap between arms in original-read coordinates is <= 35 bp, and
   the two arms are not an ordinary contiguous single-locus alignment.
4. Canonicalises each junction to an oriented interbase pair: at each end it
   records which reference side ("lower" / "higher") the read retains. Ends
   are ordered deterministically (region contig first, then contig name, then
   interbase position, then retained side). This makes reverse reads and
   swapped arm order land on the same key.
5. Clusters equivalent oriented junctions within 15 bp of the cluster
   representative on BOTH ends. Comparison is only ever against the
   representative, so clusters are bounded and NOT transitive. Tumour and
   normal junctions are clustered together so singleton-only and
   normal-only evidence survives.
6. Counts one independent template name per cluster per sample (QNAME,
   not SAM lines) plus a unique-start proxy count, so duplicate/optical
   voting cannot inflate support.
7. Tallies pair-level discordance per sample (mate unmapped, mate off-contig,
   same-contig abnormal orientation, coarse insert-size histogram) from the
   per-record mate fields -- linear in reads, no all-vs-all pair search.
8. Runs `samtools depth -a -Q 20 -q 20` at a capped number of cut sites for
   tumour-supporting clusters whose cut site sits on the region contig, and
   distinguishes "not assayed" from "depth 0".
9. Writes aggregate `clusters.tsv` + `qc.json`. No read names, no sequences,
   no per-read rows, no individual variant/genotype calls anywhere in the
   logs or tables. Optional supporting sequences are written ONLY in the
   explicit private mode, with 0600 files under a 0700 directory.

Coordinate conventions
----------------------
* Input region: GRCh38, 0-based half-open (`start0`, `end0`, `arm1`, `arm2`).
* Reported junction coordinates `pos1` / `pos2` are 0-based INTERBASE cut
  coordinates. 1-based base to the right of the cut = pos + 1.
* `side1` / `side2` = "lower" means reference bases BELOW the cut are
  retained by the read at that end; "higher" means bases at/above the cut
  are retained.
* `orient` = retained-side initials at (end1, end2), e.g. "LH" = lower
  retained at the left end and higher retained at the right end.

Explicit non-claims
-------------------
This program does not confirm a breakpoint, does not call a variant, does
not establish absence of an event, and reports nothing about purity, allele
fraction, ploidy, WGD, LOH, or clinical significance. Pair-only discordance
is never treated as a breakpoint. All numbers are candidate evidence that
requires orthogonal work on the host side.
"""

import argparse
import subprocess
import json
import os
import re
import sys
import threading
import time

from collections import Counter
from typing import Dict, List, NamedTuple, Optional, Sequence, Tuple

PROG = "paired_sv.py"
VERSION = "0.1.1-host-reviewed"

TUMOUR = "tumour"
NORMAL = "normal"
SAMPLES = (TUMOUR, NORMAL)

# 0x4 unmapped | 0x100 secondary | 0x200 qc-fail | 0x400 duplicate | 0x800 supplementary
EXCLUDE_FLAGS = 3844

MIN_ARM_BP = 30
MIN_MAPQ = 20
MAX_QUERY_GAP = 35
ORDINARY_REF_SLACK = 35
CLUSTER_RADIUS = 15
ONE_LOCUS_BP = 1000
DEFAULT_MAX_DEPTH_SITES = 24
DEPTH_WINDOW_BP = 5
DEPTH_MIN_MQ = 20
DEPTH_MIN_BQ = 20

MAX_JUNCTIONS = 2000000
MAX_CLUSTER_MEMBERS = 5000
MAX_SUPPORT_SEQS = 2000

PRIVATE_DIR_MODE = 0o700
PRIVATE_FILE_MODE = 0o600
AGGREGATE_FILE_MODE = 0o644

NETWORK_PREFIXES = (
    "/net/", "/nfs", "/gpfs", "/beegfs", "/lustre", "/cifs", "/smb",
    "/afs", "/panfs", "/lustrefs", "/scratch1/",
)

SIDE_RANK = {"lower": 0, "higher": 1}

TLEN_BUCKETS = [
    (0, 0), (1, 50), (51, 100), (101, 150), (151, 200), (201, 250),
    (251, 300), (301, 400), (401, 500), (501, 750), (751, 1000),
    (1001, 1500), (1501, 2000), (2001, 5000), (5001, 10000),
    (10001, 50000), (50001, 100000),
]
TLEN_BUCKET_LABELS = ["%d-%d" % (lo, hi) for lo, hi in TLEN_BUCKETS]
TLEN_OVERFLOW_LABEL = ">=%d" % (TLEN_BUCKETS[-1][1] + 1,)


# --------------------------------------------------------------------------
# parameters
# --------------------------------------------------------------------------

class Params(NamedTuple):
    min_arm_bp: int = MIN_ARM_BP
    min_mapq: int = MIN_MAPQ
    max_query_gap: int = MAX_QUERY_GAP
    cluster_bp: int = CLUSTER_RADIUS
    max_depth_sites: int = DEFAULT_MAX_DEPTH_SITES
    depth_window: int = DEPTH_WINDOW_BP


# --------------------------------------------------------------------------
# errors / small helpers
# --------------------------------------------------------------------------

class CigarError(ValueError):
    pass


class SamtoolsError(RuntimeError):
    pass


def short_text(text, limit=160):
    if not text:
        return ""
    text = " ".join(str(text).split())
    return text[:limit]


def fmt_float(value, ndigits=2):
    if value is None:
        return "NA"
    return ("%." + str(int(ndigits)) + "f") % (float(value),)


def fmt_int(value):
    if value is None:
        return "NA"
    return str(int(value))


# --------------------------------------------------------------------------
# CIGAR arithmetic
# --------------------------------------------------------------------------

_CIGAR_RE = re.compile(r"\A(?:\d+[MIDNSHP=X])+\Z")
_CIGAR_OP_RE = re.compile(r"(\d+)([MIDNSHP=X])")

ALIGNED_OPS = frozenset("M=XDN")   # consume the reference
ARM_OPS = frozenset("M=X")         # count towards arm length
QUERY_OPS = frozenset("MIS=X")     # consume the query


def parse_cigar(cigar):
    if not cigar or cigar == "*":
        raise CigarError("empty CIGAR")
    if not _CIGAR_RE.match(cigar):
        raise CigarError("malformed CIGAR")
    ops = [(int(n), op) for n, op in _CIGAR_OP_RE.findall(cigar)]
    if any(n<=0 for n,op in ops): raise CigarError('zero-length CIGAR operator')
    return ops


class CigarMetrics(NamedTuple):
    qstart: int
    qend: int
    arm_bp: int
    ref_span: int
    lead_clip: int
    trail_clip: int


def cigar_metrics(cigar):
    """Query span, aligned-arm length (M/=/X only) and reference span.

    Leading/trailing hard AND soft clips are folded into the query offset so
    that SA CIGARs are placed in ORIGINAL-read coordinates even when the
    supplementary record uses hard clipping.
    """
    ops = parse_cigar(cigar)
    idx = 0
    lead = 0
    while idx < len(ops) and ops[idx][1] in ('S','H','I'):
        lead += ops[idx][0]
        idx += 1
    last = None
    for j in range(len(ops) - 1, -1, -1):
        if ops[j][1] in ALIGNED_OPS:
            last = j
            break
    if last is None or last < idx:
        raise CigarError("no aligned block in CIGAR")
    if ops[idx][1] not in ARM_OPS or ops[last][1] not in ARM_OPS or any(op in ('H','S') for n,op in ops[idx:last+1]):
        raise CigarError('unsupported terminal reference gap or internal clip')
    qspan = 0
    arm_bp = 0
    ref_span = 0
    for j in range(idx, last + 1):
        n, op = ops[j]
        if op in QUERY_OPS:
            qspan += n
        if op in ARM_OPS:
            arm_bp += n
        if op in ALIGNED_OPS:
            ref_span += n
    trail = 0
    for j in range(last + 1, len(ops)):
        if ops[j][1] in ('S','H','I'):
            trail += ops[j][0]
    return CigarMetrics(lead, lead + qspan, arm_bp, ref_span, lead, trail)


# --------------------------------------------------------------------------
# arms and junctions
# --------------------------------------------------------------------------

class Arm(NamedTuple):
    contig: str
    start0: int
    end0: int
    strand: str
    mapq: int
    arm_bp: int
    qstart: int
    qend: int
    source: str


def build_arm(contig, start0, cigar, strand, mapq, read_len, source):
    """Build one arm; query coordinates are flipped into original-read order."""
    if strand not in ("+", "-"):
        return None
    if not contig or contig == "*" or start0 < 0:
        return None
    m = cigar_metrics(cigar)
    if m.arm_bp <= 0 or m.ref_span <= 0 or m.qend+m.trail_clip != read_len:
        return None
    if strand == "-":
        qstart = read_len - m.qend
        qend = read_len - m.qstart
        if qstart < 0:
            return None
    else:
        qstart = m.qstart
        qend = m.qend
        if qend > read_len:
            return None
    return Arm(contig, start0, start0 + m.ref_span, strand, mapq,
               m.arm_bp, qstart, qend, source)


class Junction(NamedTuple):
    contig1: str
    pos1: int
    side1: str
    contig2: str
    pos2: int
    side2: str
    strand1: str
    strand2: str
    gap: int
    arm1_bp: int
    arm2_bp: int
    start_proxy: Tuple[str, str, int]
    sample: str
    template: str

    def key(self):
        return (self.contig1, self.pos1, self.side1,
                self.contig2, self.pos2, self.side2)


def end_sort_key(end, ref_rank):
    contig, pos, side = end
    return (ref_rank.get(contig, 1), contig, pos, SIDE_RANK.get(side, 9))


def canonical_ends(first, second, ref_rank):
    """Oriented interbase ends, ordered canonically.

    Retained side at each end:
      query-first arm, strand '+'  -> cut at ref end0,   retains "lower"
      query-first arm, strand '-'  -> cut at ref start0, retains "higher"
      query-second arm, strand '+' -> cut at ref start0, retains "higher"
      query-second arm, strand '-' -> cut at ref end0,   retains "lower"
    """
    if first.strand == "+":
        e1 = (first.contig, first.end0, "lower")
    else:
        e1 = (first.contig, first.start0, "higher")
    if second.strand == "+":
        e2 = (second.contig, second.start0, "higher")
    else:
        e2 = (second.contig, second.end0, "lower")
    if end_sort_key(e1, ref_rank) > end_sort_key(e2, ref_rank):
        return e2, e1, (second.strand, first.strand), (second, first)
    return e1, e2, (first.strand, second.strand), (first, second)


def evaluate_arms(primary, partner, params, ref_rank, sample, template):
    """Return (Junction, None) or (None, reject_reason)."""
    if primary.arm_bp < params.min_arm_bp or partner.arm_bp < params.min_arm_bp:
        return None, "short_arm"
    if primary.mapq < params.min_mapq or partner.mapq < params.min_mapq:
        return None, "low_mapq"

    pkey = (primary.qstart, primary.qend)
    skey = (partner.qstart, partner.qend)
    if pkey <= skey:
        first, second = primary, partner
    else:
        first, second = partner, primary

    gap = second.qstart - first.qend
    if first.qstart==second.qstart or first.qend>=second.qend:
        return None, 'redundant_query_interval'
    if gap > params.max_query_gap:
        return None, "query_gap_gt_%d" % (params.max_query_gap,)
    if gap < -params.max_query_gap:
        return None, "query_overlap_gt_%d" % (params.max_query_gap,)

    if first.contig == second.contig and first.strand == second.strand:
        if first.strand == "+":
            delta = second.start0 - first.end0
        else:
            delta = first.start0 - second.end0
        if abs(delta) <= ORDINARY_REF_SLACK:
            return None, "ordinary_contiguous"

    if (first.contig == second.contig
            and first.start0 < second.end0
            and second.start0 < first.end0):
        return None, "overlapping_arms"

    e1, e2, strands, _ordered = canonical_ends(first, second, ref_rank)
    if e1[0] == e2[0] and e1[1] == e2[1] and e1[2] == e2[2]:
        return None, "degenerate_ends"

    if first.strand == "+":
        proxy_coord = first.start0
    else:
        proxy_coord = first.end0
    proxy = (first.contig, first.strand, proxy_coord)

    junction = Junction(
        e1[0], e1[1], e1[2], e2[0], e2[1], e2[2],
        strands[0], strands[1], gap,
        first.arm_bp, second.arm_bp,
        proxy, sample, template,
    )
    return junction, None


def parse_sa(sa_value):
    """Parse an SA:Z: value into (rname, pos1, strand, cigar, mapq) tuples."""
    out = []
    for chunk in sa_value.strip().split(";"):
        if not chunk:
            continue
        parts = chunk.split(",")
        if len(parts) < 6:
            continue
        rname, pos, strand, cigar, mapq = parts[0], parts[1], parts[2], parts[3], parts[4]
        try:
            pos_i = int(pos)
            mapq_i = int(mapq)
        except ValueError:
            continue
        out.append((rname, pos_i, strand, cigar, mapq_i))
    return out


# --------------------------------------------------------------------------
# clustering
# --------------------------------------------------------------------------

class Cluster:
    __slots__ = ("contig1", "pos1", "side1", "contig2", "pos2", "side2",
                 "members", "capped")

    def __init__(self, junction):
        self.contig1 = junction.contig1
        self.pos1 = junction.pos1
        self.side1 = junction.side1
        self.contig2 = junction.contig2
        self.pos2 = junction.pos2
        self.side2 = junction.side2
        self.members = [junction]
        self.capped = 0

    def accepts(self, junction, radius):
        # Compared ONLY against the representative: bounded, non-transitive.
        return (junction.contig1 == self.contig1
                and junction.contig2 == self.contig2
                and junction.side1 == self.side1
                and junction.side2 == self.side2
                and abs(junction.pos1 - self.pos1) <= radius
                and abs(junction.pos2 - self.pos2) <= radius)

    def add(self, junction, cap):
        if len(self.members) >= cap:
            self.capped += 1
            return False
        self.members.append(junction)
        return True


def sort_key_for_clustering(junction, ref_rank):
    return (ref_rank.get(junction.contig1, 1), junction.contig1, junction.pos1,
            SIDE_RANK.get(junction.side1, 9), junction.contig2, junction.pos2,
            SIDE_RANK.get(junction.side2, 9), junction.sample, junction.template)


def build_clusters(junctions, params, ref_rank):
    ordered = sorted(junctions, key=lambda j: sort_key_for_clustering(j, ref_rank))
    buckets = {}
    clusters = []
    overflow = 0
    for junction in ordered:
        bkey = (junction.contig1, junction.contig2,
                junction.side1, junction.side2)
        bucket = buckets.get(bkey)
        target = None
        if bucket is not None:
            for cand in reversed(bucket):
                if junction.pos1-cand.pos1 > params.cluster_bp: break
                if cand.accepts(junction, params.cluster_bp): target = cand
        if target is None:
            cluster = Cluster(junction)
            clusters.append(cluster)
            buckets.setdefault(bkey, []).append(cluster)
        else:
            if not target.add(junction, MAX_CLUSTER_MEMBERS):
                overflow += 1
    return clusters, overflow


def resolve_cluster(key, clusters, radius):
    c1, p1, s1, c2, p2, s2 = key
    for cluster in clusters:
        if (cluster.contig1, cluster.side1, cluster.contig2, cluster.side2) != (c1, s1, c2, s2):
            continue
        if abs(cluster.pos1 - p1) <= radius and abs(cluster.pos2 - p2) <= radius:
            return cluster
    return None


# --------------------------------------------------------------------------
# locus labels
# --------------------------------------------------------------------------

def arm_membership(contig, pos, region):
    if contig != region["contig"]:
        return "off_contig"
    in1 = region["arm1"][0] <= pos <= region["arm1"][1]
    in2 = region["arm2"][0] <= pos <= region["arm2"][1]
    if in1 and in2:
        return "arm1+arm2"
    if in1:
        return "arm1"
    if in2:
        return "arm2"
    return "outside"


def locus_label(contig1, pos1, contig2, pos2, region):
    m1 = arm_membership(contig1, pos1, region)
    m2 = arm_membership(contig2, pos2, region)
    if {m1,m2} == {'arm1','arm2'}:
        return 'inter_arm', (m1,m2)  # named disjoint loci take precedence over distance
    if contig1 == contig2 and abs(pos2 - pos1) <= ONE_LOCUS_BP:
        return "one_locus", (m1, m2)
    if contig1 != contig2:
        return "inter_contig", (m1, m2)
    if m1 in ("off_contig", "outside") or m2 in ("off_contig", "outside"):
        return "else", (m1, m2)
    if m1 == m2:
        return "intra_arm", (m1, m2)
    return "inter_arm", (m1, m2)


# --------------------------------------------------------------------------
# subprocess plumbing (argv lists only, exit codes always checked, no timeouts)
# --------------------------------------------------------------------------

def _drain(pipe, sink):
    try:
        data = pipe.read()
    except Exception:
        data = ""
    sink.append(data or "")


def samtools_stream(cmd, handler):
    try:
        proc = subprocess.Popen(
            cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
            text=True, encoding="utf-8", errors="replace", bufsize=1 << 16)
    except FileNotFoundError:
        raise SamtoolsError("samtools executable not found on PATH")
    except OSError as exc:
        raise SamtoolsError("cannot start samtools: %s" % (exc,))
    sink = []
    reader = threading.Thread(target=_drain, args=(proc.stderr, sink), daemon=True)
    reader.start()
    try:
        for line in proc.stdout:
            handler(line)
    finally:
        try:
            proc.stdout.close()
        except Exception:
            pass
    rc = proc.wait()
    reader.join()
    return rc, (sink[0] if sink else "")


def samtools_capture(cmd):
    try:
        proc = subprocess.Popen(
            cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
            text=True, encoding="utf-8", errors="replace")
    except FileNotFoundError:
        raise SamtoolsError("samtools executable not found on PATH")
    except OSError as exc:
        raise SamtoolsError("cannot start samtools: %s" % (exc,))
    out, err = proc.communicate()
    return proc.returncode, out, err


# --------------------------------------------------------------------------
# insert-size bucketing
# --------------------------------------------------------------------------

def tlen_bucket_label(tlen):
    value = abs(int(tlen))
    for label, (lo, hi) in zip(TLEN_BUCKET_LABELS, TLEN_BUCKETS):
        if lo <= value <= hi:
            return label
    return TLEN_OVERFLOW_LABEL


def tlen_bucket_order(label):
    if label in TLEN_BUCKET_LABELS:
        return TLEN_BUCKET_LABELS.index(label)
    return len(TLEN_BUCKET_LABELS)


def tlen_summary(buckets):
    total = sum(buckets.values())
    if total <= 0:
        return {"n": 0, "median_bucket": None, "approx_median": None,
                "frac_gt_1000": None, "approx_frac_gt_3x_median": None,
                "note": "no same-contig mapped-mate insert sizes seen"}
    pairs = []
    for label, (lo, hi) in zip(TLEN_BUCKET_LABELS, TLEN_BUCKETS):
        pairs.append((label, lo, hi, buckets.get(label, 0)))
    pairs.append((TLEN_OVERFLOW_LABEL, TLEN_BUCKETS[-1][1] + 1,
                  TLEN_BUCKETS[-1][1] * 2, buckets.get(TLEN_OVERFLOW_LABEL, 0)))
    seen = 0
    median_label = None
    approx_median = None
    half = total / 2.0
    for label, lo, hi, count in pairs:
        seen += count
        if seen >= half:
            median_label = label
            approx_median = (lo + hi) / 2.0
            break
    above_1000 = 0
    above_3x = 0
    threshold = (approx_median or 0) * 3.0
    for _label, lo, _hi, count in pairs:
        if lo > 1000:
            above_1000 += count
        if lo > threshold:
            above_3x += count
    return {
        "n": total,
        "median_bucket": median_label,
        "approx_median": approx_median,
        "frac_gt_1000": above_1000 / float(total),
        "approx_frac_gt_3x_median": above_3x / float(total),
        "note": ("coarse histogram only; no insert-size model is fitted and "
                 "no discordant-pair clustering is performed"),
    }


# --------------------------------------------------------------------------
# per-sample streaming analysis
# --------------------------------------------------------------------------

class SampleRun:
    def __init__(self, label, bam, params, region, ref_rank, collect_seqs=False):
        self.label = label
        self.bam = bam
        self.params = params
        self.region = region
        self.ref_rank = ref_rank
        self.collect_seqs = collect_seqs

        self.junctions = []
        self.seqs = []
        self.rejects = Counter()
        self.truncated = False

        self.records = 0
        self.records_with_sa = 0
        self.sa_entries = 0
        self.pair_attempts = 0

        self.pair_records = 0
        self.mate_unmapped = 0
        self.mate_off_contig = 0
        self.pair_orient_expected = 0
        self.pair_orient_abnormal = 0
        self.tlen_zero_mate_mapped = 0
        self.tlen_buckets = Counter()

        self.status = "not_run"
        self.error = ""

    # -- discordance tallying (linear, per record, no pair search) ----------
    def tally_pair(self, flag, contig, pos1, rnext, pnext, tlen):
        if not (flag & 0x1):
            return
        self.pair_records += 1
        read_rev = bool(flag & 0x10)
        mate_rev = bool(flag & 0x20)
        if flag & 0x8:
            self.mate_unmapped += 1
            return
        same_contig = (rnext == "=" or rnext == contig)
        if not same_contig:
            self.mate_off_contig += 1
            return
        if tlen == 0:
            self.tlen_zero_mate_mapped += 1
        else:
            self.tlen_buckets[tlen_bucket_label(tlen)] += 1
        if pnext <= 0 or read_rev == mate_rev:
            self.pair_orient_abnormal += 1
            return
        inward = (not read_rev and pnext > pos1) or (read_rev and pnext < pos1)
        if inward:
            self.pair_orient_expected += 1
        else:
            self.pair_orient_abnormal += 1

    # -- one SAM line ------------------------------------------------------
    def consume_line(self, line):
        if not line or line[0] == "@":
            return
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 11:
            self.rejects["malformed_sam_line"] += 1
            return
        self.records += 1
        try:
            flag = int(fields[1])
            contig = fields[2]
            pos1 = int(fields[3])
            mapq = int(fields[4])
        except ValueError:
            self.rejects["malformed_sam_line"] += 1
            return
        if contig == "*" or pos1 <= 0:
            self.rejects["unplaced_primary"] += 1
            return
        cigar = fields[5]
        rnext = fields[6]
        try:
            pnext = int(fields[7])
        except ValueError:
            pnext = 0
        try:
            tlen = int(fields[8])
        except ValueError:
            tlen = 0
        seq = fields[9]

        self.tally_pair(flag, contig, pos1, rnext, pnext, tlen)

        sa_value = None
        for tag in fields[11:]:
            if tag.startswith("SA:Z:"):
                sa_value = tag[5:]
                break
        if not sa_value:
            return

        self.records_with_sa += 1
        entries = parse_sa(sa_value)
        self.sa_entries += len(entries)
        if not entries:
            self.rejects["unparsable_sa"] += 1
            return
        if len(self.junctions) >= MAX_JUNCTIONS:
            self.truncated = True
            return

        try:
            pm = cigar_metrics(cigar)
        except CigarError:
            self.rejects["bad_primary_cigar"] += 1
            return
        read_len = len(seq)
        implied = pm.qstart + (pm.qend - pm.qstart) + pm.trail_clip
        if implied > read_len:
            read_len = implied
        strand = "-" if (flag & 0x10) else "+"
        try:
            primary = build_arm(contig, pos1 - 1, cigar, strand, mapq,
                                read_len, "primary")
        except CigarError:
            self.rejects["bad_primary_cigar"] += 1
            return
        if primary is None:
            self.rejects["bad_primary_arm"] += 1
            return

        qname = fields[0]
        for rname, spos, sstrand, scigar, smapq in entries:
            self.pair_attempts += 1
            if sstrand not in ("+", "-"):
                self.rejects["bad_sa_strand"] += 1
                continue
            if spos <= 0:
                self.rejects["bad_sa_pos"] += 1
                continue
            try:
                partner = build_arm(rname, spos - 1, scigar, sstrand, smapq,
                                    read_len, "sa")
            except CigarError:
                self.rejects["bad_sa_cigar"] += 1
                continue
            if partner is None:
                self.rejects["bad_sa_arm"] += 1
                continue
            junction, reason = evaluate_arms(primary, partner, self.params,
                                             self.ref_rank, self.label, qname)
            if junction is None:
                self.rejects[reason] += 1
                continue
            self.junctions.append(junction)
            if (self.collect_seqs and seq and seq != "*"
                    and len(self.seqs) < MAX_SUPPORT_SEQS):
                self.seqs.append((junction.key(), seq))

    # -- driver ------------------------------------------------------------
    def run(self):
        region = self.region
        region_str = "%s:%d-%d" % (region["contig"], region["start0"] + 1,
                                   region["end0"])
        cmd = ["samtools", "view",
               "-F", str(EXCLUDE_FLAGS),
               "-q", str(self.params.min_mapq),
               self.bam, region_str]
        try:
            rc, err = samtools_stream(cmd, self.consume_line)
        except SamtoolsError as exc:
            self.status = "failed"
            self.error = short_text(str(exc))
            return
        if rc != 0:
            self.status = "failed"
            self.error = "samtools view exit=%d" % rc
            return
        self.status = "ok"

    def qc(self):
        return {
            "bam_role": self.label,
            "status": self.status,
            "error": self.error,
            "records_streamed": self.records,
            "records_with_sa_tag": self.records_with_sa,
            "sa_entries_parsed": self.sa_entries,
            "arm_pair_attempts": self.pair_attempts,
            "split_junctions_retained": len(self.junctions),
            "junction_storage_truncated": self.truncated,
            "rejected_pairs": dict(sorted(self.rejects.items())),
            "discordance_read_level": {
                "paired_primary_records": self.pair_records,
                "mate_unmapped": self.mate_unmapped,
                "mate_off_contig_or_unknown": self.mate_off_contig,
                "same_contig_expected_inward": self.pair_orient_expected,
                "same_contig_abnormal_orientation": self.pair_orient_abnormal,
                "tlen_zero_with_mapped_mate": self.tlen_zero_mate_mapped,
                "tlen_histogram": dict(sorted(self.tlen_buckets.items(),
                                              key=lambda kv: tlen_bucket_order(kv[0]))),
                "tlen_summary": tlen_summary(self.tlen_buckets),
                "note": ("read-level counters only; a discordant pair is NOT a "
                         "breakpoint call and no all-vs-all pair clustering was run"),
            },
        }


# --------------------------------------------------------------------------
# cluster summaries
# --------------------------------------------------------------------------

def summarise_cluster(cluster, region):
    per = {}
    for sample in SAMPLES:
        per[sample] = {"templates": set(), "proxies": set(),
                       "alignments": 0, "strands": Counter()}
    pos1 = []
    pos2 = []
    gaps = []
    for member in cluster.members:
        bucket = per[member.sample]
        bucket["templates"].add(member.template)
        bucket["proxies"].add(member.start_proxy)
        bucket["alignments"] += 1
        bucket["strands"][member.strand1 + member.strand2] += 1
        pos1.append(member.pos1)
        pos2.append(member.pos2)
        gaps.append(member.gap)

    tumour_templates = len(per[TUMOUR]["templates"])
    normal_templates = len(per[NORMAL]["templates"])
    if tumour_templates and normal_templates:
        evidence = "tumour_and_normal"
    elif tumour_templates:
        evidence = "tumour_only"
    elif normal_templates:
        evidence = "normal_only"
    else:
        evidence = "none"

    label, membership = locus_label(cluster.contig1, cluster.pos1,
                                    cluster.contig2, cluster.pos2, region)
    strand_counter = Counter()
    for sample in SAMPLES:
        strand_counter.update(per[sample]["strands"])
    strand_pairs = ",".join("%s:%d" % (k, strand_counter[k])
                            for k in sorted(strand_counter))

    return {
        "cluster": cluster,
        "evidence": evidence,
        "locus_label": label,
        "arm_membership": "%s/%s" % membership,
        "orient": "%s%s" % (cluster.side1[0].upper(), cluster.side2[0].upper()),
        "tumour_templates": tumour_templates,
        "normal_templates": normal_templates,
        "tumour_start_proxies": len(per[TUMOUR]["proxies"]),
        "normal_start_proxies": len(per[NORMAL]["proxies"]),
        "tumour_alignments": per[TUMOUR]["alignments"],
        "normal_alignments": per[NORMAL]["alignments"],
        "strand_pairs": strand_pairs,
        "pos1_min": min(pos1),
        "pos1_max": max(pos1),
        "pos2_min": min(pos2),
        "pos2_max": max(pos2),
        "gap_min": min(gaps),
        "gap_max": max(gaps),
        "capped_members": cluster.capped,
    }


# --------------------------------------------------------------------------
# depth at capped near-target cut sites
# --------------------------------------------------------------------------

def assay_depth(bam, contig, interbase, params, cache, stats):
    key = (contig, interbase)
    if key in cache:
        return cache[key]
    window = params.depth_window
    left1 = max(1, interbase - window + 1)
    right1 = interbase + window
    region = "%s:%d-%d" % (contig, left1, right1)
    cmd = ["samtools", "depth",
           "-aa", "-G", "0x800", "-s",
           "-q", str(DEPTH_MIN_BQ),
           "-Q", str(DEPTH_MIN_MQ),
           "-r", region,
           bam]
    try:
        rc, out, err = samtools_capture(cmd)
    except SamtoolsError as exc:
        result = {"status": "not_assayed", "reason": short_text(str(exc)),
                  "n": 0, "mean": None, "min": None, "zero_frac": None}
        cache[key] = result
        stats["sites_not_assayed"] += 1
        return result

    depths = []
    if rc == 0:
        for line in out.splitlines():
            cols = line.split("\t")
            if len(cols) < 3:
                continue
            try:
                depths.append(int(cols[2]))
            except ValueError:
                continue
    if rc != 0 or not depths:
        reason = ""
        if err.strip():
            reason = short_text(err.strip().splitlines()[-1])
        if not reason:
            reason = "samtools depth exit=%d" % (rc,)
        result = {"status": "not_assayed", "reason": reason, "n": 0,
                  "mean": None, "min": None, "zero_frac": None}
        cache[key] = result
        stats["sites_not_assayed"] += 1
        return result

    n = len(depths)
    expected = right1 - left1 + 1
    status = "assayed" if n >= expected else "partial"
    result = {
        "status": status,
        "reason": "" if status == "assayed" else "missing_positions_in_window",
        "n": n,
        "mean": sum(depths) / float(n),
        "min": min(depths),
        "zero_frac": sum(1 for d in depths if d == 0) / float(n),
    }
    cache[key] = result
    stats["sites_assayed" if status == "assayed" else "sites_partial"] += 1
    return result


def cluster_depth(bam, summary, region, params, cache, stats, selected):
    """Aggregate depth across the cut site(s) of one cluster."""
    cluster = summary["cluster"]
    if not selected:
        return {"status": "not_assayed", "reason": "depth_site_cap",
                "n_sites": 0, "mean": None, "min": None, "zero_frac": None}
    ends = []
    for contig, pos in ((cluster.contig1, cluster.pos1),
                        (cluster.contig2, cluster.pos2)):
        if contig == region["contig"]:
            ends.append((contig, pos))
    if not ends:
        return {"status": "not_assayed", "reason": "cut_site_off_region_contig",
                "n_sites": 0, "mean": None, "min": None, "zero_frac": None}
    seen = set()
    results = []
    for contig, pos in ends:
        if (contig, pos) in seen:
            continue
        seen.add((contig, pos))
        results.append(assay_depth(bam, contig, pos, params, cache, stats))
    assayed = [r for r in results if r["status"] != "not_assayed"]
    if not assayed:
        return {"status": "not_assayed",
                "reason": results[0]["reason"] if results else "no_site",
                "n_sites": 0, "mean": None, "min": None, "zero_frac": None}
    means = [r["mean"] for r in assayed]
    mins = [r["min"] for r in assayed]
    zeros = [r["zero_frac"] for r in assayed]
    status = "assayed" if all(r['status']=='assayed' for r in results) else 'partial'
    return {"status": status, "reason": "",
            "n_sites": len(assayed),
            "mean": sum(means) / float(len(means)),
            "min": min(mins),
            "zero_frac": max(zeros)}


# --------------------------------------------------------------------------
# private supporting-sequence mode
# --------------------------------------------------------------------------

def looks_network_path(path):
    resolved = os.path.abspath(path)
    for prefix in NETWORK_PREFIXES:
        if resolved.startswith(prefix):
            return True
    return False


def prepare_private_dir(path, allow_nonlocal):
    if looks_network_path(path) and not allow_nonlocal:
        raise RuntimeError(
            "refusing private sequence output on a path that looks network-mounted "
            "(%s); pass --allow-nonlocal-support-dir to override" % (path,))
    if not os.path.isdir(path):
        os.makedirs(path, mode=PRIVATE_DIR_MODE, exist_ok=True)
    try:
        os.chmod(path, PRIVATE_DIR_MODE)
    except OSError as exc:
        raise RuntimeError("cannot set 0700 on private dir: %s" % (exc,))
    st = os.stat(path)
    if st.st_mode & 0o077:
        raise RuntimeError("private dir is group/other accessible: %s" % (path,))
    return path


def write_private_sequences(directory, records):
    """records: list of (cluster_label, sequence). No read names are written."""
    path = os.path.join(directory, "supporting_seqs.fasta")
    flags = os.O_WRONLY | os.O_CREAT | os.O_TRUNC
    fd = os.open(path, flags, PRIVATE_FILE_MODE)
    written = 0
    try:
        with os.fdopen(fd, "w", encoding="ascii", newline="\n") as handle:
            for label, seq in records:
                handle.write(">%s len=%d\n" % (label, len(seq)))
                for start in range(0, len(seq), 60):
                    handle.write(seq[start:start + 60] + "\n")
                written += 1
    finally:
        try:
            os.chmod(path, PRIVATE_FILE_MODE)
        except OSError:
            pass
    return path, written


# --------------------------------------------------------------------------
# region loading
# --------------------------------------------------------------------------

def load_region(path):
    with open(path, "r", encoding="utf-8") as handle:
        raw = json.load(handle)
    if not isinstance(raw, dict):
        raise ValueError("regions.json must contain an object")
    for key in ("contig", "start0", "end0", "arm1", "arm2"):
        if key not in raw:
            raise ValueError("regions.json is missing %r" % (key,))
    contig = str(raw["contig"])
    start0 = int(raw["start0"])
    end0 = int(raw["end0"])
    if not (0 <= start0 < end0):
        raise ValueError("region requires 0 <= start0 < end0 (0-based half-open)")
    arms = {}
    for key in ("arm1", "arm2"):
        value = raw[key]
        if not isinstance(value, (list, tuple)) or len(value) != 2:
            raise ValueError("%s must be a two-element [lo0, hi0] array" % (key,))
        lo, hi = int(value[0]), int(value[1])
        if lo < 0 or hi <= lo:
            raise ValueError("%s requires 0 <= lo0 < hi0" % (key,))
        arms[key] = (lo, hi)
    return {"contig": contig, "start0": start0, "end0": end0,
            "arm1": arms["arm1"], "arm2": arms["arm2"]}


# --------------------------------------------------------------------------
# self-test
# --------------------------------------------------------------------------

def run_self_tests(out=None):
    out = out or sys.stdout
    params = Params()
    ref_rank = {"4": 0}
    region = {"contig": "4", "start0": 0, "end0": 3000000,
              "arm1": (1000000, 2000000), "arm2": (2000001, 3000000)}
    results = []

    def check(name, condition, detail=""):
        results.append((name, bool(condition), detail))

    # --- CIGAR: clipping, insertions, deletions --------------------------
    m = cigar_metrics("5H20S30M10I20M15S")
    check("cigar: hard+soft leading clip maps to query offset 25",
          m.qstart == 25, "qstart=%r" % (m.qstart,))
    check("cigar: query end includes internal I and trailing S (85)",
          m.qend == 85, "qend=%r" % (m.qend,))
    check("cigar: arm length counts M/=/X only (50)", m.arm_bp == 50,
          "arm_bp=%r" % (m.arm_bp,))
    check("cigar: reference span excludes I/S/H (50)", m.ref_span == 50,
          "ref_span=%r" % (m.ref_span,))
    check("cigar: trailing clip length (15)", m.trail_clip == 15,
          "trail=%r" % (m.trail_clip,))

    m2 = cigar_metrics("40M5D40M")
    check("cigar: deletion excluded from arm length, kept in ref span",
          m2.arm_bp == 80 and m2.ref_span == 85,
          "arm_bp=%r ref_span=%r" % (m2.arm_bp, m2.ref_span))
    check("cigar: 5D does not consume the query",
          (m2.qend - m2.qstart) == 80,
          "qspan=%r" % (m2.qend - m2.qstart,))

    m3 = cigar_metrics("100S30M")
    check("cigar: 30M arm at the boundary equals min_arm_bp",
          m3.arm_bp == 30 and m3.qstart == 100,
          "arm_bp=%r qstart=%r" % (m3.arm_bp, m3.qstart))

    try:
        cigar_metrics("100S")
        check("cigar: clip-only CIGAR is rejected", False, "no exception")
    except CigarError:
        check("cigar: clip-only CIGAR is rejected", True)

    # --- interbase coordinates, forward geometry -------------------------
    a = build_arm("4", 999, "50M50S", "+", 60, 100, "primary")   # ref [999,1049)
    b = build_arm("4", 1499, "50S50M", "+", 60, 100, "sa")       # ref [1499,1549)
    junction, reason = evaluate_arms(a, b, params, ref_rank, TUMOUR, "t1")
    check("junction: forward pair retains lower/higher at 1049/1499",
          junction is not None
          and (junction.pos1, junction.side1) == (1049, "lower")
          and (junction.pos2, junction.side2) == (1499, "higher"),
          "reason=%r" % (reason,))
    check("junction: forward pair query gap is 0",
          junction is not None and junction.gap == 0)
    check("junction: forward pair orientation code LH",
          junction is not None
          and (junction.side1[0].upper() + junction.side2[0].upper()) == "LH")

    # --- reverse reads: query-order flip --------------------------------
    prim = build_arm("4", 1499, "50M50S", "-", 60, 100, "primary")
    part = build_arm("4", 999, "50M50S", "+", 60, 100, "sa")
    check("reverse: '-' arm with 50M50S maps to original-read [50,100)",
          prim is not None and (prim.qstart, prim.qend) == (50, 100),
          "span=%r" % ((prim.qstart, prim.qend) if prim else None,))
    check("reverse: '+' arm with 50M50S maps to original-read [0,50)",
          part is not None and (part.qstart, part.qend) == (0, 50),
          "span=%r" % ((part.qstart, part.qend) if part else None,))
    junction_r, reason_r = evaluate_arms(prim, part, params, ref_rank, TUMOUR, "rev1")
    check("reverse: flipped arm takes query order (strand1 '+' not primary '-')",
          junction_r is not None and junction_r.strand1 == "+"
          and junction_r.strand2 == "-",
          "reason=%r" % (reason_r,))
    check("reverse: '-' second arm retains lower at its ref end0 1549",
          junction_r is not None
          and (junction_r.pos1, junction_r.pos2) == (1049, 1549)
          and junction_r.side1 == "lower" and junction_r.side2 == "lower",
          "pos=%r" % ((junction_r.pos1, junction_r.pos2) if junction_r else None,))

    # --- canonicalisation swap ------------------------------------------
    prim2 = build_arm("4", 1999, "50M50S", "+", 60, 100, "primary")  # ref [1999,2049)
    part2 = build_arm("4", 999, "50M50S", "-", 60, 100, "sa")        # ref [999,1049)
    junction_s, reason_s = evaluate_arms(prim2, part2, params, ref_rank, TUMOUR, "swap1")
    check("canonical: swapped ends put the lower coordinate first (1049 < 2049)",
          junction_s is not None and junction_s.pos1 == 1049
          and junction_s.pos2 == 2049,
          "reason=%r" % (reason_s,))
    check("canonical: strand tuple follows the swap ('-','+')",
          junction_s is not None and junction_s.strand1 == "-"
          and junction_s.strand2 == "+")

    # --- reverse query-first arm retains the higher side ----------------
    prim3 = build_arm("4", 999, "50S50M", "-", 60, 100, "primary")   # orig [0,50)
    part3 = build_arm("4", 1999, "50S50M", "+", 60, 100, "sa")       # orig [50,100)
    junction_h, reason_h = evaluate_arms(prim3, part3, params, ref_rank, TUMOUR, "rev2")
    check("reverse: query-first '-' arm cuts at ref start0 and retains higher",
          junction_h is not None and junction_h.pos1 == 999
          and junction_h.side1 == "higher",
          "reason=%r" % (reason_h,))
    check("reverse: both ends higher gives orientation code HH",
          junction_h is not None
          and (junction_h.side1[0].upper() + junction_h.side2[0].upper()) == "HH")

    # --- ordinary contiguous matches are not junctions ------------------
    oa = build_arm("4", 999, "50M50S", "+", 60, 100, "primary")      # ref [999,1049)
    ob = build_arm("4", 1049, "50S50M", "+", 60, 100, "sa")          # ref [1049,1099)
    junction_o, reason_o = evaluate_arms(oa, ob, params, ref_rank, TUMOUR, "ord")
    check("filter: ordinary contiguous same-strand arms rejected",
          junction_o is None and reason_o == "ordinary_contiguous",
          "reason=%r" % (reason_o,))

    # --- query gap / overlap limits -------------------------------------
    ga = build_arm("4", 999, "30M70S", "+", 60, 100, "primary")      # orig [0,30)
    gb = build_arm("4", 1999, "70S30M", "+", 60, 100, "sa")          # orig [70,100)
    junction_g, reason_g = evaluate_arms(ga, gb, params, ref_rank, TUMOUR, "gap")
    check("filter: 40 bp query gap rejected", junction_g is None
          and reason_g == "query_gap_gt_35", "reason=%r" % (reason_g,))

    ov_a = build_arm("4", 999, "50M50S", "+", 60, 100, "primary")    # orig [0,50)
    ov_b = build_arm("4", 1999, "10S50M40S", "+", 60, 100, "sa")     # orig [10,60)
    junction_ov, reason_ov = evaluate_arms(ov_a, ov_b, params, ref_rank, TUMOUR, "ov")
    check("filter: 40 bp query overlap rejected", junction_ov is None
          and reason_ov == "query_overlap_gt_35", "reason=%r" % (reason_ov,))

    # --- minimum arm length ---------------------------------------------
    sa_short = build_arm("4", 999, "50M50S", "+", 60, 100, "primary")
    sb_short = build_arm("4", 1999, "71S29M", "+", 60, 100, "sa")
    junction_l, reason_l = evaluate_arms(sa_short, sb_short, params, ref_rank,
                                         TUMOUR, "short")
    check("filter: 29 bp arm rejected as short", junction_l is None
          and reason_l == "short_arm", "reason=%r" % (reason_l,))

    # --- SA parsing ------------------------------------------------------
    entries = parse_sa("4,1500,-,50S50M,60,3;7,900000,+,30S70M,25,1;")
    check("sa: two entries parsed with contig/pos/strand/mapq",
          len(entries) == 2 and entries[1][0] == "7"
          and entries[1][1] == 900000 and entries[1][2] == "+"
          and entries[1][4] == 25,
          "entries=%r" % (entries,))

    # --- duplicate voting and T+N clustering ----------------------------
    def fake(sample, template, p1, p2, proxy, side1="lower", side2="higher",
             strands=("+", "+")):
        return Junction("4", p1, side1, "4", p2, side2, strands[0], strands[1],
                        0, 50, 50, proxy, sample, template)

    voters = [
        fake(TUMOUR, "t1", 1000, 5000, ("4", "+", 900)),
        fake(TUMOUR, "t1", 1001, 5002, ("4", "+", 900)),   # same template, same start
        fake(TUMOUR, "t1", 1002, 5003, ("4", "+", 900)),   # third line, same template
        fake(TUMOUR, "t2", 1003, 5004, ("4", "+", 910)),
        fake(NORMAL, "n1", 1005, 4999, ("4", "+", 800)),
    ]
    clusters, overflow = build_clusters(voters, params, ref_rank)
    check("cluster: tumour and normal junctions merge into one cluster",
          len(clusters) == 1 and overflow == 0,
          "n_clusters=%d overflow=%d" % (len(clusters), overflow))
    summary_v = summarise_cluster(clusters[0], region)
    check("votes: three OVERSIZE lines from one template count as one template",
          summary_v["tumour_templates"] == 2,
          "tumour_templates=%r" % (summary_v["tumour_templates"],))
    check("votes: alignment lines still counted for audit (4 tumour lines)",
          summary_v["tumour_alignments"] == 4,
          "tumour_alignments=%r" % (summary_v["tumour_alignments"],))
    check("votes: unique start proxy is lower than alignment lines",
          summary_v["tumour_start_proxies"] == 2,
          "proxies=%r" % (summary_v["tumour_start_proxies"],))
    check("votes: normal-only evidence retained alongside tumour support",
          summary_v["normal_templates"] == 1
          and summary_v["evidence"] == "tumour_and_normal",
          "evidence=%r" % (summary_v["evidence"],))

    chain = [
        fake(TUMOUR, "a", 0, 10000, ("4", "+", 1)),
        fake(TUMOUR, "b", 10, 10005, ("4", "+", 2)),
        fake(TUMOUR, "c", 20, 10010, ("4", "+", 3)),
        fake(TUMOUR, "d", 30, 10015, ("4", "+", 4)),
    ]
    clusters_c, _ = build_clusters(chain, params, ref_rank)
    sizes = sorted(len(c.members) for c in clusters_c)
    check("cluster: bounded and non-transitive (15 bp from representative)",
          len(clusters_c) == 2 and sizes == [2, 2],
          "n_clusters=%d sizes=%r" % (len(clusters_c), sizes))

    # --- locus labels ----------------------------------------------------
    check("label: same arm gives intra_arm",
          locus_label("4", 1200000, "4", 1800000, region)[0] == "intra_arm")
    check("label: different arms give inter_arm",
          locus_label("4", 1200000, "4", 2500000, region)[0] == "inter_arm")
    check("label: different contigs give inter_contig",
          locus_label("4", 1200000, "7", 1300000, region)[0] == "inter_contig")
    check("label: near-identical ends give one_locus",
          locus_label("4", 1200000, "4", 1200500, region)[0] == "one_locus")
    check("label: end outside the supplied arms gives else",
          locus_label("4", 100, "4", 1500000, region)[0] == "else")

    # --- discordance tallies --------------------------------------------
    runner = SampleRun(TUMOUR, "unused.bam", params, region, ref_rank, False)
    runner.tally_pair(0x1 | 0x2 | 0x20, "4", 1000, "=", 1200, 250)
    runner.tally_pair(0x1 | 0x10, "4", 1200, "=", 1000, -250)
    runner.tally_pair(0x1, "4", 1000, "=", 1200, 250)
    runner.tally_pair(0x1, "4", 1000, "7", 5000, 0)
    runner.tally_pair(0x1 | 0x8, "4", 1000, "=", 0, 0)
    check("discordance: both inward FR reads counted as expected",
          runner.pair_orient_expected == 2,
          "expected=%r" % (runner.pair_orient_expected,))
    check("discordance: same-strand pair flagged abnormal",
          runner.pair_orient_abnormal == 1,
          "abnormal=%r" % (runner.pair_orient_abnormal,))
    check("discordance: off-contig mate flagged", runner.mate_off_contig == 1,
          "off_contig=%r" % (runner.mate_off_contig,))
    check("discordance: unmapped mate flagged", runner.mate_unmapped == 1,
          "mate_unmapped=%r" % (runner.mate_unmapped,))

    failures = [item for item in results if not item[1]]
    for name, ok, detail in results:
        if ok:
            out.write("ok    %s\n" % (name,))
        else:
            out.write("FAIL  %s   [%s]\n" % (name, detail))
    out.write("%d/%d checks passed\n" % (len(results) - len(failures), len(results)))
    return 0 if not failures else 1


# --------------------------------------------------------------------------
# output
# --------------------------------------------------------------------------

TSV_HEADER = [
    "cluster_id",
    "contig1", "pos1", "side1",
    "contig2", "pos2", "side2",
    "orient", "locus_label", "arm_membership", "evidence_class",
    "tumour_templates", "normal_templates",
    "tumour_start_proxies", "normal_start_proxies",
    "tumour_alignments", "normal_alignments",
    "strand_pairs",
    "pos1_min", "pos1_max", "pos2_min", "pos2_max",
    "gap_min", "gap_max",
    "depth_status", "depth_sites", "depth_mean", "depth_min", "depth_zero_frac",
]

UNIMPLEMENTED_TIERS = [
    "no de novo local assembly and no assembled-contig validation",
    "no base-level realignment of split reads (CIGAR/SA arithmetic only)",
    "no BND/VCF or any variant emission; clusters.tsv is not a variant file",
    "no insert-size model fitted per sample (coarse TLEN histogram only)",
    "no all-vs-all discordant-pair clustering (linear per-read counters only)",
    "no genotype, purity, ploidy, WGD, LOH, allele-fraction or clonality estimate",
    "no small-variant/indel calling and no soft-clip-only split detection "
    "when the aligner emitted no SA tag",
    "no resolution of 3-or-more-way junctions (SA pairs are taken two at a time)",
    "no UMI/duplex consensus, no duplicate removal beyond template dedupe",
    "no genome-wide or second-interval scan (single interval per run)",
    "no cross-sample identity, contamination or relatedness checks",
    "depth is measured at a capped number of near-target cut sites only, "
    "MAPQ/BQ20, no haplotype-aware or per-allele depth",
]

LIMITATIONS = [
    "reads are filtered by -F 3844 -q 20, so low-MAPQ, secondary, duplicate, "
    "QC-fail, supplementary and unmapped records never reach this analysis",
    "template identity is the QNAME only; the unique-start proxy partially "
    "exposes duplicate voting but optical/PCR duplicates are not removed",
    "clustering compares members only to the representative with a 15 bp "
    "radius, so a smear wider than 15 bp splits into several clusters",
    "a zero tumour count in this interval is NOT evidence of absence: the "
    "interval is single, filtering is aggressive and only SA-tagged split "
    "reads are examined",
    "pair-level discordance (orientation, spacing, off-contig) is reported as "
    "read-level counters only and is never converted into a breakpoint call",
    "samtools depth may apply a default maximum depth, so very high coverage "
    "sites can be under-counted",
    "contig naming is taken verbatim from the BAM/JSON; '4' and 'chr4' are "
    "treated as different contigs",
    "cluster support is aggregate candidate evidence that requires orthogonal "
    "validation before any biological interpretation",
]

CLAIMS_NOT_MADE = [
    "no claim of a confirmed breakpoint or fusion",
    "no claim of absence of any event",
    "no claim about purity, allele fraction, ploidy, WGD or LOH",
    "no claim of clinical significance or pathogenicity",
    "no independent biological confirmation of anything in this output",
]


def write_tsv(path, rows):
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, AGGREGATE_FILE_MODE)
    with os.fdopen(fd, "w", encoding="utf-8", newline="\n") as handle:
        handle.write("\t".join(TSV_HEADER) + "\n")
        for row in rows:
            handle.write("\t".join(str(item) for item in row) + "\n")


def write_json(path, payload):
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, AGGREGATE_FILE_MODE)
    with os.fdopen(fd, "w", encoding="utf-8", newline="\n") as handle:
        json.dump(payload, handle, indent=2, sort_keys=True)
        handle.write("\n")


# --------------------------------------------------------------------------
# main
# --------------------------------------------------------------------------

def main(argv=None):
    parser = argparse.ArgumentParser(
        prog=PROG,
        description=("Aggregate split-read junction and pair-discordance scout "
                     "for one GRCh38 interval across a tumour/normal BAM pair."))
    parser.add_argument("tumour_bam", nargs="?", help="indexed tumour BAM")
    parser.add_argument("normal_bam", nargs="?", help="indexed normal BAM")
    parser.add_argument("regions_json", nargs="?",
                        help='JSON: {"contig","start0","end0","arm1","arm2"} (0-based half-open)')
    parser.add_argument("outdir", nargs="?", help="output directory for clusters.tsv and qc.json")
    parser.add_argument("--self-test", action="store_true",
                        help="run synthetic unit checks and exit")
    parser.add_argument("--min-arm-bp", type=int, default=MIN_ARM_BP,
                        help="minimum aligned M/=/X bases per arm (default %d)" % (MIN_ARM_BP,))
    parser.add_argument("--min-mapq", type=int, default=MIN_MAPQ,
                        help="minimum MAPQ for both arms (default %d)" % (MIN_MAPQ,))
    parser.add_argument("--max-query-gap", type=int, default=MAX_QUERY_GAP,
                        help="max gap OR overlap between arms in original-read "
                             "coordinates (default %d)" % (MAX_QUERY_GAP,))
    parser.add_argument("--cluster-bp", type=int, default=CLUSTER_RADIUS,
                        help="cluster radius from the representative on both ends "
                             "(default %d)" % (CLUSTER_RADIUS,))
    parser.add_argument("--max-depth-sites", type=int, default=DEFAULT_MAX_DEPTH_SITES,
                        help="cap on samtools depth cut sites (default %d)"
                             % (DEFAULT_MAX_DEPTH_SITES,))
    parser.add_argument("--depth-window", type=int, default=DEPTH_WINDOW_BP,
                        help="half-window in bp around each cut site (default %d)"
                             % (DEPTH_WINDOW_BP,))
    parser.add_argument("--support-seqs-dir", default=None,
                        help="PRIVATE MODE: write target-supporting read sequences "
                             "as 0600 FASTA under this 0700 host-local directory")
    parser.add_argument("--allow-nonlocal-support-dir", action="store_true",
                        help="permit a private sequence directory that looks "
                             "network-mounted (not recommended)")
    args = parser.parse_args(argv)

    if args.self_test:
        return run_self_tests()

    missing = [name for name in ("tumour_bam", "normal_bam", "regions_json", "outdir")
               if getattr(args, name) is None]
    if missing:
        parser.error("missing required argument(s): %s (or use --self-test)"
                     % (", ".join(missing),))

    try:
        params = Params(min_arm_bp=max(1, args.min_arm_bp),
                        min_mapq=max(0, args.min_mapq),
                        max_query_gap=max(0, args.max_query_gap),
                        cluster_bp=max(0, args.cluster_bp),
                        max_depth_sites=max(0, args.max_depth_sites),
                        depth_window=max(1, args.depth_window))
    except ValueError as exc:
        sys.stderr.write("%s: bad parameters: %s\n" % (PROG, exc))
        return 2

    try:
        region = load_region(args.regions_json)
    except (OSError, ValueError) as exc:
        sys.stderr.write("%s: cannot use regions.json: %s\n" % (PROG, exc))
        return 2

    outdir = args.outdir
    try:
        os.makedirs(outdir, exist_ok=True)
    except OSError as exc:
        sys.stderr.write("%s: cannot create outdir: %s\n" % (PROG, exc))
        return 2

    bam_problems = []
    for label, bam in ((TUMOUR, args.tumour_bam), (NORMAL, args.normal_bam)):
        if not os.path.isfile(bam):
            bam_problems.append("%s BAM not found: %s" % (label, bam))

    ref_rank = {region["contig"]: 0}
    collect_seqs = args.support_seqs_dir is not None

    private_dir = None
    private_error = ""
    if collect_seqs:
        try:
            private_dir = prepare_private_dir(args.support_seqs_dir,
                                              args.allow_nonlocal_support_dir)
        except (RuntimeError, OSError) as exc:
            private_error = short_text(str(exc))
            collect_seqs = False

    runs = {}
    for label, bam in ((TUMOUR, args.tumour_bam), (NORMAL, args.normal_bam)):
        run = SampleRun(label, bam, params, region, ref_rank,
                        collect_seqs=(collect_seqs and label == TUMOUR))
        if os.path.isfile(bam):
            run.run()
        else:
            run.status = "failed"
            run.error = "BAM file not found"
        runs[label] = run
        if run.status!='ok' or run.records==0 or run.truncated:
            sys.stderr.write(f'{label} BAM stream incomplete or empty; no paired comparison published\n'); return 4

    all_junctions = []
    for label in SAMPLES:
        all_junctions.extend(runs[label].junctions)
    clusters, cluster_overflow = build_clusters(all_junctions, params, ref_rank)
    summaries = [summarise_cluster(cluster, region) for cluster in clusters]

    # --- depth at a capped number of near-target tumour-supporting sites --
    depth_cache = {}
    depth_stats = Counter()
    promising = [s for s in summaries if s["tumour_templates"] >= 1]
    promising.sort(key=lambda s: (s['locus_label']!='inter_arm',-s["tumour_templates"],
                                  -(s["tumour_templates"] + s["normal_templates"]),
                                  s["cluster"].contig1, s["cluster"].pos1,
                                  s["cluster"].contig2, s["cluster"].pos2))
    selected_ids = set(id(s["cluster"]) for s in promising[:params.max_depth_sites])
    depth_capped = len(promising) > len(selected_ids)

    depth_bam = args.tumour_bam if os.path.isfile(args.tumour_bam) else args.normal_bam
    depth_rows = {}
    for summary in summaries:
        selected = id(summary["cluster"]) in selected_ids
        if selected and depth_bam and os.path.isfile(depth_bam):
            depth_rows[id(summary["cluster"])] = cluster_depth(
                depth_bam, summary, region, params, depth_cache, depth_stats, True)
        else:
            depth_rows[id(summary["cluster"])] = {
                "status": "not_assayed",
                "reason": "depth_site_cap" if not selected else "no_bam_available",
                "n_sites": 0, "mean": None, "min": None, "zero_frac": None}

    # Preserve each end and both samples, not just a tumour-only average.
    normal_cache={}
    with open(os.path.join(outdir,'depth-by-end.tsv'),'w') as fh:
        print('cluster_id\tsample\tcontig\tinterbase0\tside\tstatus\tn_positions\tmean\tmin',file=fh)
        for i,s in enumerate(summaries,1):
            c=s['cluster']
            if id(c) not in selected_ids: continue
            for ct,pos,side in [(c.contig1,c.pos1,c.side1),(c.contig2,c.pos2,c.side2)]:
                for sample,bam,cache in [('T',args.tumour_bam,depth_cache),('N',args.normal_bam,normal_cache)]:
                    v=assay_depth(bam,ct,pos,params,cache,depth_stats)
                    print(f'C{i:05d}',sample,ct,pos,side,v['status'],v['n'],fmt_float(v['mean']),fmt_int(v['min']),sep='\t',file=fh)
    # --- aggregate tables -------------------------------------------------
    rows = []
    for index, summary in enumerate(summaries, start=1):
        cluster = summary["cluster"]
        depth = depth_rows.get(id(cluster), {})
        rows.append([
            "C%05d" % (index,),
            cluster.contig1, cluster.pos1, cluster.side1,
            cluster.contig2, cluster.pos2, cluster.side2,
            summary["orient"], summary["locus_label"],
            summary["arm_membership"], summary["evidence"],
            summary["tumour_templates"], summary["normal_templates"],
            summary["tumour_start_proxies"], summary["normal_start_proxies"],
            summary["tumour_alignments"], summary["normal_alignments"],
            summary["strand_pairs"],
            summary["pos1_min"], summary["pos1_max"],
            summary["pos2_min"], summary["pos2_max"],
            summary["gap_min"], summary["gap_max"],
            depth.get("status", "not_assayed"),
            depth.get("n_sites", 0),
            fmt_float(depth.get("mean")),
            fmt_int(depth.get("min")),
            fmt_float(depth.get("zero_frac"), 3),
        ])

    clusters_tsv = os.path.join(outdir, "clusters.tsv")
    qc_json = os.path.join(outdir, "qc.json")
    write_tsv(clusters_tsv, rows)

    # --- private supporting sequences ------------------------------------
    private_info = {
        "enabled": bool(args.support_seqs_dir),
        "directory": private_dir,
        "error": private_error,
        "fasta_path": None,
        "sequences_written": 0,
        "sequences_considered": 0,
        "sequences_skipped": 0,
        "mode": "0700 dir / 0600 file",
        "note": ("sequences are written only in explicit private mode; no read "
                 "names, coordinates or sample identifiers are used as FASTA keys"),
    }
    if collect_seqs and private_dir is not None:
        tumour_run = runs[TUMOUR]
        cluster_labels = {}
        for index, summary in enumerate(summaries, start=1):
            cluster_labels[id(summary["cluster"])] = ("C%05d" % (index,), summary)
        records = []
        for key, seq in tumour_run.seqs:
            private_info["sequences_considered"] += 1
            cluster = resolve_cluster(key, clusters, params.cluster_bp)
            if cluster is None:
                private_info["sequences_skipped"] += 1
                continue
            label, summary = cluster_labels[id(cluster)]
            if summary["tumour_templates"] < 1:
                private_info["sequences_skipped"] += 1
                continue
            records.append((label, seq))
        try:
            fasta_path, written = write_private_sequences(private_dir, records)
            private_info["fasta_path"] = fasta_path
            private_info["sequences_written"] = written
        except OSError as exc:
            private_info["error"] = short_text(str(exc))

    # --- qc ---------------------------------------------------------------
    evidence_counts = Counter(s["evidence"] for s in summaries)
    label_counts = Counter(s["locus_label"] for s in summaries)
    orient_counts = Counter(s["orient"] for s in summaries)

    warnings = []
    for problem in bam_problems:
        warnings.append(problem)
    for label in SAMPLES:
        if runs[label].status != "ok":
            warnings.append("%s sample streaming not ok: %s"
                            % (label, runs[label].error or runs[label].status))
        if runs[label].truncated:
            warnings.append("%s junction storage truncated" % (label,))
        if runs[label].records == 0 and runs[label].status == "ok":
            warnings.append("%s produced no records in the interval" % (label,))
    if cluster_overflow:
        warnings.append("%d junctions dropped by per-cluster member cap" % (cluster_overflow,))
    if depth_capped:
        warnings.append("depth cut sites capped at %d" % (params.max_depth_sites,))
    if private_info["error"]:
        warnings.append("private sequence mode problem: %s" % (private_info["error"],))

    qc = {
        "tool": {
            "name": PROG,
            "version": VERSION,
            "mode": "local_research_aggregate_only",
            "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "python": sys.version.split()[0],
        },
        "inputs": {
            "roles": ["tumour", "normal"], "note": "file binding in private intake manifest",
        },
        "region": {
            "contig": region["contig"],
            "start0": region["start0"],
            "end0": region["end0"],
            "arm1": list(region["arm1"]),
            "arm2": list(region["arm2"]),
            "coordinate_convention": ("GRCh38, 0-based half-open input; reported "
                                      "junction positions are 0-based interbase cuts"),
        },
        "parameters": {
            "exclude_flags": EXCLUDE_FLAGS,
            "min_arm_bp": params.min_arm_bp,
            "min_mapq": params.min_mapq,
            "max_query_gap_or_overlap_bp": params.max_query_gap,
            "ordinary_ref_slack_bp": ORDINARY_REF_SLACK,
            "cluster_radius_bp": params.cluster_bp,
            "cluster_is_transitive": False,
            "cluster_merges_tumour_and_normal": True,
            "one_locus_bp": ONE_LOCUS_BP,
            "depth_min_mapq": DEPTH_MIN_MQ,
            "depth_min_baseq": DEPTH_MIN_BQ,
            "depth_window_bp": params.depth_window,
            "max_depth_sites": params.max_depth_sites,
            "max_junctions": MAX_JUNCTIONS,
            "max_cluster_members": MAX_CLUSTER_MEMBERS,
            "max_support_seqs": MAX_SUPPORT_SEQS,
            "subprocess_rules": ("argv lists only, shell=False, no internal "
                                 "timeouts, exit status always checked"),
        },
        "coordinate_convention": {
            "positions": "0-based interbase cut; 1-based base to the right = pos + 1",
            "side_lower": "reference bases below the cut are retained by the read",
            "side_higher": "reference bases at/above the cut are retained by the read",
            "orient": "retained-side initials at (end1, end2): L=lower, H=higher",
            "clustering": "members compared to the representative only, both ends "
                          "within cluster_radius_bp",
        },
        "samples": {label: runs[label].qc() for label in SAMPLES},
        "clusters": {
            "total": len(summaries),
            "by_evidence_class": dict(sorted(evidence_counts.items())),
            "by_locus_label": dict(sorted(label_counts.items())),
            "by_orientation": dict(sorted(orient_counts.items())),
            "cluster_member_cap_drops": cluster_overflow,
            "support_definition": ("one independent template (QNAME) per cluster "
                                   "per sample, plus a distinct-start proxy count; "
                                   "SAM lines are never counted as votes"),
        },
        "depth": {
            "status": "completed" if depth_stats else "not_run",
            "sites_assayed": depth_stats.get("sites_assayed", 0),
            "sites_partial": depth_stats.get("sites_partial", 0),
            "sites_not_assayed": depth_stats.get("sites_not_assayed", 0),
            "promising_clusters": len(promising),
            "clusters_selected_for_depth": len(selected_ids),
            "site_cap_applied": depth_capped,
            "not_assayed_is_distinct_from_zero": True,
            "note": ("'not_assayed' means samtools depth failed or returned no "
                     "positions; a reported 0 means the position was assayed "
                     "and had no qualifying reads"),
        },
        "private_support_sequences": private_info,
        "unimplemented_tiers": UNIMPLEMENTED_TIERS,
        "limitations": LIMITATIONS,
        "claims_not_made": CLAIMS_NOT_MADE,
        "warnings": warnings,
    }
    write_json(qc_json, qc)

    # --- aggregate stdout summary (no identifiers, no sequences) ----------
    sys.stdout.write("%s %s\n" % (PROG, VERSION))
    sys.stdout.write("region %s:%d-%d (0-based half-open)\n"
                     % (region["contig"], region["start0"], region["end0"]))
    for label in SAMPLES:
        run = runs[label]
        sys.stdout.write(
            "%s: status=%s records=%d sa_records=%d junctions=%d\n"
            % (label, run.status, run.records, run.records_with_sa,
               len(run.junctions)))
    sys.stdout.write("clusters=%d evidence=%s\n"
                     % (len(summaries),
                        ",".join("%s:%d" % (k, evidence_counts[k])
                                 for k in sorted(evidence_counts)) or "none"))
    sys.stdout.write("depth sites assayed=%d not_assayed=%d capped=%s\n"
                     % (depth_stats.get("sites_assayed", 0)
                        + depth_stats.get("sites_partial", 0),
                        depth_stats.get("sites_not_assayed", 0), depth_capped))
    sys.stdout.write("wrote %s and %s\n" % (clusters_tsv, qc_json))
    if private_info["fasta_path"]:
        sys.stdout.write("private supporting sequences written to a 0600 file "
                         "under the requested 0700 directory\n")
    sys.stdout.write("aggregate candidate evidence only; nothing here is a "
                     "confirmed breakpoint, a variant call, or evidence of absence\n")

    ok_runs = sum(1 for label in SAMPLES if runs[label].status == "ok")
    if ok_runs != 2 or cluster_overflow:
        return 4
    return 0


if __name__ == "__main__":
    sys.exit(main())