# A repeat-tolerant junction scan over both WGS libraries

[Report overview](README.md) · [Candidates](candidates.md) · [Genome](genome.md) · [Existing material](existing-material.md)

**What this is.** The frozen DNA census gated on *unique arm placement*: a read whose arms touched a repeated sequence was discarded before any junction was considered, which is why a genuine, blood-negative chr19 junction with 94 supporting templates never entered the 1,423 nominations. This pass removes that gate. A junction is now identified by the **read's own junction sequence**, arms may have up to 32 placements, and repeat classes are excluded by bounded placement count, word complexity, path multiplicity and paralog flanks rather than by discarding every repeated arm.

**What it is not.** A split line is the primitive here, as it is for every junction caller: two anchored arms and the bases between them. This pass does not align reads, does not confirm joins with split alignments or mate-pair geometry, and does not genotype anything. Counts below are counts of split-line junction words, not mutation counts.

## Call set

Both original libraries, streamed once, 250,000-pair chunks, 12 workers each.

| | tumour | blood |
|---|---:|---:|
| intact pairs | **1,025,285,993** | **1,276,345,458** |
| chunks | 4,102 | 5,106 |
| failed chunks | 0 | 0 |
| `single_coordinate_combination` | 1,754,273 | 1,102,477 |
| `repeated_arm_single_combination` | 5,574,871 | 6,202,594 |
| `multiple_coordinate_combinations` (never promoted) | 15,604,950 | 17,440,726 |
| `repeat_class_excluded` | 127,853,723 | 143,541,022 |

Pair counts are identical to the frozen census, so the two passes saw exactly the same molecules.

## From rows to junction words

Rows are per mate and per word. Collapsing to distinct junction sequences and counting **distinct templates per role**:

| | tumour | blood |
|---|---:|---:|
| distinct junction words | 6,034,594 | 6,360,127 |
| shared between the two libraries | 1,537,053 | |

- **1,042,211** words recur on ≥3 tumour templates.
- **46,480** of those have no blood template at all.
- **23,332** of those additionally sit in a promotable tier (the rest are coordinate-ambiguous only and are never promoted).

## Panel tests, and the difference between them

Two different questions, with different epistemics, and they must not be merged:

1. **Exhaustive literal scan of the four indexed haplotypes** (GRCh38#0 195 contigs, CHM13#0 25, HG00097#1 75, HG00097#2 62 — the assemblies the discovery atlas actually indexed). Every base of those paths is searched, both strands, so a negative here is a certified absence *from those four haplotypes*: 4,329 of 22,582 distinct words carry their junction sequence on one of them and are demoted (1 occurrence 387, 2 → 341, 3–10 → 3,233, >10 → 368). An independent literal scan over CHM13+GRCh38 alone found 4,066, in close agreement.
2. **The full HPRC r2 panel** — 466 haplotypes / 38,790 contigs / 1.403 Tb, k63 — cannot be scanned exhaustively at this scale, and its sparse syncmer index can certify *presence* but never *absence*. That test therefore demotes on a verified hit and reports `not_found_by_index` otherwise, with coverage counters. **A word "not found" there is not a word shown absent.**

## Survivors, and what the panel tests removed

| stage | words remaining | note |
|---|---:|---|
| tumour-only + blood-free + recurrent (≥3 templates) | 46,480 | before tier and panel filters |
| promotable tier | 23,332 | the rest are coordinate-ambiguous only |
| after exhaustive absence from the four indexed haplotypes | 18,967 | 4,329 words were present there and demoted |
| after the 466-haplotype word probe | 18,056 | 911 demoted as panel-present |
| after the 466-haplotype **read** probe | 16,187 | a further 2,780 demoted |

The read-level probe was the one that worked: seeding coverage went from 14.5% of words (word probe) to **82.6%** (reads), because a 150-nt read carries ~88 lookup windows where a 62-nt word often carries none.

**What is still unresolved is the placement cap.** 10,639 of the surviving words (56%) had every seed above 64 placements across 1.4 Tb of panel — their junction sits in repetitive sequence, and exact-match presence cannot resolve them. They are reported as `placement_cap`, not as novel. Only 58 surviving words were positively assessed and shown not to be present.

Of the 16,187 survivors, **379 are also present verbatim in the 15.1 M April RNA molecules** — 243 of those are capped, 109 never mapped to a read, 25 had no seed, and 2 were assessed as not present.

## Controls

| control | recovered | tier | absent from the four | seen in April RNA |
|---|---|---|---|---|
| FGFR3–TACC3 (the frozen control) | yes | `single_coordinate_combination` | yes | yes |
| chr19 C19orf47–ZNF227 — missed by the frozen census | yes | `repeated_arm_single_combination` | yes | yes |

The second row is the point of the exercise: the junction the old gate could not see is now recovered genome-wide, and the first row shows the strict tier still behaves as before.

## Reading the numbers

- Recurrence here is **molecules in one library**, not independent material. 4,327 of the 5,274 recurrent April RNA models had only two molecules, and the same caution applies to these counts.
- 19k novel words at 100× WGS is a **candidate generator**, not an estimate of rearrangement burden. Repeat-family sequence that happens to be absent from the four indexed haplotypes will sit in that set.
- `multiple_coordinate_combinations` rows are reported and never promoted; they are words whose junction sequence is resolved but whose coordinates are not.
- Nothing here is a genotype, a phase, a protein, a driver or a clinical statement, and none of it is merged into the frozen 741-model census.
