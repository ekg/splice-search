# Blind Iso-Seq fusion pilot: what passed, and what needs rescue

**2026-11-25 — one public April femur FLNC library, 150,838 distinct sampled movie/ZMWs.** The scanner was given the two reference assemblies and the full native CHM13 annotation, **not** a gene list, breakpoint or probe. It rediscovered the same-chromosome **FGFR3→TACC3** junction on **four** molecules. On all four it independently placed the same CHM13 interbase cuts (`chr4:+:1805715` → `chr4:+:1733664`) and the same nine intervening bases (`GTGGGATGG`). Two high-quality splice-aware placements supported both arms. This is an expressed RNA join, not an inferred genomic rearrangement.

**Decision:** keep the pilot and its molecule-level review table. Do **not** report every split nomination as a fusion or extrapolate this pilot's counts to the unsampled reads. Add short-arm rescue and normal-transcript/signature checks before a full blind scan. The machine-readable [aggregate receipt and file fingerprints](../data/derived/census_pilot_receipt.json) contain no read IDs. See the [analysis plan](genome-wide-fusion-analysis-plan.md) for the longer-term goals.

## What was run

1. **Sample molecules, then inspect their actual graph paths.** Select bucket 0 of 100 by unsigned FNV-1a-64 of the ASCII string `fusion-census-v1:movie/hole`. The same hole in the same movie always lands in the same bucket, including re-deliveries. All selected primary paths enter the denominator, including seed-free ones. Use `SyngIndex::walk_path_range` on the immutable whole index; reconcile step counts and read lengths. Spell each signed 63-nt step from its position in the original FLNC FASTA; repeated IDs must have consistent oriented bases.
2. **Use sparse, assembly-specific placements.** There were **2,449,674** distinct sampled nodes. Search their exact words in *both orientations* across all **220** reference sequences, resetting at contig boundaries and ambiguous bases. For this pilot this replaces walking every reference path to build a universal node table: it counts literal genomic copies even when the reference did not independently select that syncmer. Only singly placed words within one assembly can anchor a strong arm; count repeated and unplaced steps separately. CHM13 is primary. GRCh38 is a separate cross-check, never another partner of a putative fusion.
3. **Nominate in native read order.** A strong arm needs at least two distinct reference starts and ≥80 bp of query span. A greedy same-strand chain tolerates ≤20 bp of backtracking and intron-sized forward gaps (500 kb plus query separation). Drop weak runs from *strong-arm nomination*, reconnect compatible neighbours, and retain the weak-run status and original sparse anchors for review. Label anchor midpoints with all overlapping CHM13 exon genes. Check coherent chains for sustained changes of gene as well as chromosome, strand, long gap or reversed order. Keep same-gene backtracks separate. An intergenic colinear read is not automatically a translocation, and the nearest exon label need not be the true partner.
4. **Resolve local bases before grouping.** From the last left and first right bounding seeds, extend on the genomic sequence and compatible RefSeq exon chains, in native orientation. A short exon between a cut and the next seeded exon is allowed. Compare exact local templates over windows ≤1,024 bp. Retain *all* representations minimizing unassigned query bases, including microhomology; if one parent template covers the complete local window, do not call a split model there. Normalize models across reverse complementation; do not merge different cuts/insertions by gene name. This is an exact-template model, not an error-aware assembly: a neighbouring variant, truncated cDNA or sequencing error can look like inserted bases. Whole-molecule transcript structure is not proved.
5. **Map all sampled reads independently**, including every graph reject. Use separate `mappy 2.31 / splice:hq` indexes of the same complete AGC reference sets (`best_n=5`); retain emitted alignments and CIGARs. A comparator arm needs MAPQ ≥20, ≥100 query bp and `mlen/blen` ≥0.88. Split pairs must be adjacent in native query space, gap ≤500 bp, with limited overlap. For CHM13, walk each alignment's CIGAR and ask whether it places the two bounding seed centres at their claimed coordinates (±8 bp). Distinguish two qualifying split placements, one alignment putting both centres in place, and a competing alignment spanning the query interval. A continuous spliced alignment is an alternative explanation, not proof that an entire read is a normal transcript. Secondary placements below threshold are not discarded from the raw PAFs.

### Independent controls, not tuning on the patient join

- A separate seeded random-sequence graph contained **17 paths / 16 molecule IDs**: clean trans and reversed-order cis, reverse complements, strand change, staggered start and re-delivery, inserted bases, microhomology, three arms, and a colinear intergenic case. Clean transitions were nominated with the expected native strands. Local allele checks reproduced the planted bases or an equivalent microhomology representation. Duplicate deliveries did not create an extra vote, and two distinct joins of the same gene pair remained distinct. Ordinary spliced and separate parental paths did not produce a two-locus nomination. The 31-bp and fully duplicated arms were **not detectable as strong splits**, not counted as successfully recovered fusions. The splice comparator passed its separate physical-split fixture gate. An in-memory control also checks a four-retained-base exon for which no intact 63-mer could fit.
- **Unblind after freezing nominations and base models.** Exactly **4/4** sampled molecules positive for the existing graph signature were recovered with the correct base model; **4/4** also contained the exact 112-nt bridge. A fresh query of the three frozen tiles on the **whole** index reproduced **464** ZMWs with any tile, **444** with all three at coherent orientation and spacing, and **434** exact whole bridges in the original reads. All 1,359 PAF placements checked base-for-base. A separate raw sequence scan also found 464 with any literal tile. None of the tiles or the bridge occurred contiguously on either strand in the two genomes or the **104,760 GENCODE v37 protein-coding transcript entries** checked. This does not exclude every normal human transcript or variation. The full primary FASTA had **15,112,246 distinct movie/hole IDs in 15,112,246 records**; the positive-control any-tile count is 30.70 per million of those molecules, **not** a cell fraction. No collaborator read list was used. See [the earlier targeted analysis](isoseq-syng.md).

## Results of the blind scan — pilot only

| Fate of sampled molecule | ZMWs |
|---|---:|
| One chain, no weak run | 136,505 |
| One chain plus weak run(s) | 7,141 |
| Unique anchor(s), no strong arm | 1,202 |
| Steps but no unique CHM13 anchor | 1,374 |
| No syncmer at all | 3 |
| At least one nomination | 4,613 |
| **All sampled molecules** | **150,838** |

There were **5,944 nominated transitions**, not 5,944 fusions: 3,902 trans, 887 cis backtracks without a shared boundary-gene label, 255 strand switches, 98 long gaps, 218 shared-gene backtracks, and 584 colinear intergenic transitions. A single local parental genomic/spliced template covered **3,307** complete windows; 15 gaps exceeded the modelling limit. The remaining 2,622 observations yielded **2,378 distinct local models**, only **98** with ≥2 nominated ZMWs. Many trans-looking seed chains had a competing spliced alignment: of 3,902 trans transitions, **3,226** were labelled `HQ_query_spanning_competitor` and only **543** had two clean CHM13 split placements. Neither quantity is a biological false-positive rate.

**Molecule ranking:** `pilot-01-review-v2/events.tsv` ranks models **within class** by `N_split` (distinct ZMWs with this exact local model and two clean CHM13 splice placements; no high-quality alignment spanning both query centres). It also gives `N_model`, alternative cuts and labels, competing explanations, counts with a matching GRCh38 split, denominator and RPM. Axes agreeing means matching oriented contig names and nearby **query** transition bounds; it is not a lift of exact cuts, nor independent specimen replication. Multiple observations of one model in one ZMW get **one** vote. `N_model_with_modal_window` is among model-assigned molecules, **not** a library-wide exact search. The observed FASTA windows use 50 read bases on each side plus unassigned bases; these are not yet validated diagnostic probes. `N_walk=NA/not_assayed` for the *de novo ranking*. Do not substitute the loose locus-pair counts for junction frequency.

Of the 2,378 models, 1,110 have no clean CHM13 split, 1,252 have one, and **16** recur with ≥2 clean split ZMWs and a consistent second axis. Four of the 16 have >30 unassigned bases. The **12 compact models for review** comprise three cis backtracks between different gene labels (including FGFR3–TACC3), one long gap, one strand switch, five shared-gene backtracks and two trans. Some arms are unlabelled or overlapping. These are **not twelve established new fusions**. Different ZMWs still come from one cDNA library, which may contain RT or PCR chimeras.

### Why not scale the current thresholds unchanged?

| Physical split (excludes colinear annotation-only nominations) | CHM13 | GRCh38 comparison |
|---|---:|---:|
| Graph CHM13 nomination, ZMWs | 4,123 | 4,123 |
| Mapper physical split, ZMWs | 1,613 | 1,640 |
| Both on same ZMW | 1,297 | 1,316 |
| Compatible oriented contigs and nearby query boundary on that ZMW | 1,283 | 1,287 |
| Mapper only | **316** | **324** |

On CHM13, **221/316** mapper-only molecules had a graph chain plus weak runs. Comparing *pairs*, not molecules, the graph nominated a compatible transition for **87/292 (30%)** eligible mapper pairs with a 100–149-bp shorter arm, **393/486 (81%)** at 150–249 bp, and **828/876 (95%)** at ≥250 bp. This is agreement with a comparator whose *own* minimum is 100 bp, not measured fusion sensitivity. The mapper-only evidence, weak arms, mismatches and singletons are retained. The 1% measurements do not justify simply relaxing thresholds and promoting more false joins.

**Next:** rescue the weak/seed-poor arms using the independent splice placements and test the rule on a *different* fixed ZMW bucket. Screen pilot-derived crossing signatures against both genomes, ordinary spliced transcripts and competing junction models; inspect RT/primer/PCR explanations. Recount eligible signatures on unfiltered stored paths, with same-path orientation/spacing and held-out molecule support. Preserve a separate list for genuine splits with no diagnostic 63-mer. Only then freeze a full-library scan. For scale, reuse placement tables or stream bounded batches: the pilot deliberately caps selected paths at 350,000, and rereading the entire FASTA and reference for each of 100 buckets would waste shared I/O. The short-read filtering benchmark, matched tumour/normal DNA and additional specimens have **not** been analysed here.

## Reproducibility and output map

`R=/moosefs/erikg/fgfr3-tacc3`; outputs under `$R/results/fusion-census-v1/`. The whole syng index was read-only. Scratch stayed under `$R/scratch/fusion-census-v1/`. Stages used at most 12 compute CPUs each, within the shared 32-thread cap. Anchor walking plus literal placement took **3:17**, peak **16.2 GiB RSS**; nomination **35 s**; local modelling **20 s**. Independent mapping took **73 s** (CHM13, peak 17.0 GiB) and **68 s** (GRCh38), excluding the separate index builds. These timings include the fixed pilot overhead and are not a full-run estimate.

| Relative directory | Start here |
|---|---|
| `pilot-01/` | Frozen `methods/`, fixture truth/gate, `walk/walk.json`, `walk/{CHM13,GRCh38}.tsv`, `nominations/{summary.json,sample-flow.tsv.gz,nominations.tsv}` |
| `pilot-01-local/` | `fixture/gate.json`, `local/{local-models.tsv,local-model-evidence.tsv.gz,summary.json}`; includes native equivalent cuts |
| `pilot-01-splice/` | `comparison.json`, `nomination-review.tsv.gz`, per-assembly `hits.paf.gz`, `split-pairs.tsv`, `mapper-only.tsv`, and fixture gate |
| **`pilot-01-review-v2/`** | **`events.tsv`**, `read-evidence.tsv.gz` (one model–ZMW row), `junction-windows.fa`, `unresolved-edges.tsv.gz`, `CHM13-mapper-only-rescue.tsv.gz`, `mapper-opportunity.tsv`, `review.json` |
| `pilot-01-unblind/` | Frozen input hashes, fresh `tiles.paf`, reference/transcript checks, `positive-control-pilot-ledger.tsv.gz`, `control.json` |

The initial `pilot-01-review/` snapshot is preserved. Use **v2**: it fixes TSV serialization of singleton count cells (`True`/`False` → integer `1`/`0`); model membership, numeric votes and tier assignments did not change.

Recipe for fresh outputs against the validated inputs (the runners refuse to replace published directories):

```bash
R=/moosefs/erikg/fgfr3-tacc3; umask 022; export PROJECT_ROOT=$R
export TMPDIR=$R/scratch/fusion-census-v1 PYTHONDONTWRITEBYTECODE=1
bash scripts/build_census_walk.sh          # existing private pinned impg rlib/native build
bash scripts/run_census_pilot.sh           # synthetic graph gate → bucket 0/100
bash scripts/run_census_review.sh local    # synthetic base-equivalence gate → local models
python3 -B scripts/census_splice_index.py "$R"  # once; independent per-assembly .mmi
bash scripts/run_census_review.sh splice   # fixture → all pilot reads on each assembly
python3 -B scripts/census_pilot_review.py "$R"
python3 -B scripts/census_control_replay.py "$R"   # separate post-freeze targeted replay
python3 -B scripts/export_census_receipt.py "$R" data/derived/census_pilot_receipt.json
```

For real-CLI regression tests, export `CENSUS_SMOKE_ROOT` and `SYNG_SMOKE_ROOT` under MooseFS scratch, `CENSUS_WALK=$R/tools/fusion-census-v1/census-walk`, and `IMPG` pointing to the pinned binary (also place it on `PATH`). `make check` passed **14 tests** including graph, exact-cut and independent-splice gates. Read-level ledgers and raw data stay on MooseFS; only aggregate QC and methods are in Git.
