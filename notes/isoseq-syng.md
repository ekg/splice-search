# April femur Iso-Seq: what the reads and the graph say

**2026-11-24.** In the public FLNC cDNA, **434 different PacBio ZMWs contain the same 112-nt FGFR3→TACC3 bridge**. With the two versioned parental CDSs, its unique minimum-insertion partition is **FGFR3 nt 1–2395 | `GTGGGATGG` | TACC3 nt 1745 onward** (CDS coordinates, 1-based). One retained FGFR3 codon base, nine inserted bases, and two TACC3 codon bases encode **RGMG**. The local translation agrees with `VFAHDLLPPAPRGMGSMHGANETPS`; adding reference flanks gives a 1,058-aa ORF plus a terminal stop. The local bridge is read-observed; this is not proof of every base of the full ORF in every read or of a fusion protein.

## What was counted

Scanned **15,112,246 primary FLNC records** (16,625,394,756 bases), preserving the PacBio QNAME. Searched both orientations for an exact 24-nt FGFR3 anchor and an exact 24-nt TACC3 anchor in transcript order in one local window (≤350 nt). **452** read paths had a unique pair, none had multiple pairs. Eight distinct exact bridge sequences had counts **434, 5, 5, 4, 1, 1, 1, 1**. Don't call the seven minor strings new biological isoforms without examining errors and alignments. The 434 modal paths are 434 distinct movie/ZMWs. This targeted screen and the collaborator's **406/464 caller-selected reads** use different inclusion rules; neither denominator measures malignant-cell fraction. We have not reconciled the two read lists.

| Exact local sequence in the entire FLNC file | Read paths |
|---|---:|
| Modal 112-nt join | 434 |
| FGFR3 exon-17 endpoint 758 → TACC3 583 comparator | 0 |
| FGFR3 exon-17 endpoint 758 → TACC3 648 comparator | 0 |
| WT FGFR3 local continuity | 4 |
| WT TACC3 local continuity | 358 |

The 100-nt controls are from GENCODE v37 `ENST00000440486.8` and `ENST00000313288.9`; WT FGFR3 includes sequence after its stop. These are exact local matches, **not** gene-wide expression counts or proof that every alternative isoform is absent. The RNA is from **one** specimen. No DNA, other timepoint, HLA or tumour-cell-fraction inference is made here.

## CHM13 annotation and RNA-implied coordinates

The HPRC release-2 archive `HPRC_r2_assemblies_0.6.1.agc` contains `chm13v2.0_maskedY_rCRS.fa.PanSN` and `GCA_000001405.15_GRCh38_no_alt_analysis_set.PanSN`. The two **whole** extracted sets give 220 contigs / 6,217,214,611 bp. The [RefSeq T2T-CHM13v2.0 GFF3 and assembly report](https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/009/914/755/GCF_009914755.1_T2T-CHM13v2.0/) were checksum-checked. We joined explicit RefSeq↔GenBank assembly-report accessions to AGC accessions and checked contig lengths. **4,788,349 feature rows** were attached to 24 native nuclear paths; no unmatched feature rows in this release. No coordinate equivalence was assumed between CHM13 mitochondrion and rCRS; chrY has masked PARs. The GFF3 escapes path-name `#` as `%23`; BED/GAF/PAF use literal names.

FGFR3 and TACC3 provided 674 transcript-associated exon rows, **61 distinct exon intervals**. Do not confuse renaming a feature on its own CHM13 path with projecting it to a read or GRCh38. The latter uses `impg query` (bounded syncmer chaining and boundary refinement), retains BEDPE evidence and emits `nucleotide_match` features, **not new transcript or CDS annotations**. Whole-exon graph-node walks are also available as GAF.

| Reference | Last retained FGFR3 base (+) | First retained TACC3 base (+) |
|---|---:|---:|
| CHM13 v2.0, chr4 | 1,805,715 C | 1,733,665 G |
| GRCh38, chr4 | 1,807,236 C | 1,735,831 G |

These are **1-based retained RNA-base placements**, not genomic cut coordinates or independent tumour WGS calls. We spliced-aligned each versioned WT CDS to each AGC locus slice (`mappy 2.31`, `splice:hq`), required exactly one full-CDS placement within the slice, walked the CIGAR, and checked 25 spliced reference bases around each retained position. Both positions are inside the relevant CHM13 exons and their syng projections onto GRCh38. The TACC3 base is in a CDS block ending at nt 1748: only four bases remain in this exon before the next splice. Treating the entire TACC3 flank as contiguous genomic DNA would misplace the acceptor. Test these placements against matched WGS before assigning a rearrangement mechanism.

## Whole-graph result

The all-path `impg map` and exon projections **completed**. The modal join has three distinct junction-spanning 63-nt syncmers. They identify **464 distinct FLNC paths / 464 ZMWs**, **434** of which exactly match the whole 112-nt bridge. **30** have junction-spanning syncmer evidence but are not whole-bridge exact matches. Neither HPRC2 reference assembly yielded a junction hit. The exon-17/583 and exon-17/648 comparator probes had zero graph hits; WT FGFR3 had 5 FLNC syncmer hits (4 exact whole probe) and WT TACC3 had 373 (358 exact). A spliced WT cDNA probe need not appear contiguously on a reference chromosome.

| 63-nt tile start in 112-nt probe (0-based) | FGFR3 + insert + TACC3 bases | FLNC paths containing that exact tile |
|---:|---|---:|
| 6 | 45 + 9 + 9 | 449 |
| 17 | 34 + 9 + 20 | 451 |
| 42 | 9 + 9 + 45 | 459 |

All 1,359 reported tile placements checked base-for-base at the reported positions in the FLNC sequences; 444 paths contain all three tiles. The counts in the table overlap. A separate literal scan of all **6,217,214,611** bases across the 220 reference contigs, in both orientations, found **zero** exact occurrences of either the full bridge or any of its three tiles. This is sequence evidence from one RNA specimen, not DNA clonality, antigen presentation, or a claim of specificity in every human genome. The **464** graph-selected molecules need not be the **same 464** in the collaborator's caller-selected BED. Applying their more distant upstream-anchor decomposition rule *to our graph-selected reads* gives 414 modal partitions, 12 different partitions, 28 missing the upstream anchor, and 10 without a qualifying downstream match. That is distinct from both our whole-probe criterion (434) and their reported result (406); the original read-ID list is needed for reconciliation.

The CHM13 GFF3 was attached on its native graph paths. For **homology projection**, 55/61 distinct FGFR3/TACC3 exon intervals reached `GRCh38#0#chr4` (FGFR3 21/22; TACC3 34/39) and **45/61** reached at least one FLNC path (12/22 and 33/39). `projected-exons.gff3.gz` contains 14,337 projected match intervals, not that many distinct exons. Of the 464 junction-hit reads, 333 had non-overlapping FGFR3 then TACC3 exon projections in transcript order, including 312 of the 434 whole-bridge exact reads. Missing an exon projection did not exclude a molecule with direct junction sequence.

## Build and selected-path pilot

**Completed locus pilot:** two AGC chr4 slices plus **814 selected FLNC paths** (the union of all dual-anchor reads and exact control hits). The graph contains **no synthetic fusion path**. Three distinct 63-nt junction-spanning syncmer nodes matched **446** pilot read paths, including **all 434** exact whole-bridge paths, and neither *reference slice*. The other 12 share a junction syncmer without the complete modal sequence. The two comparator probes had no hits. Of 61 CHM13 exon queries, **55** projected onto the GRCh38 slice and **28** onto at least one selected FLNC path. **312/434** exact modal paths also had non-overlapping FGFR3 then TACC3 exon projections in transcriptional order. A missing exon projection is not a contradiction of the read sequence. The pilot was **selected using the same read screens**: it tests mapping/annotation, not independent sensitivity, prevalence or whole-genome uniqueness.

**Whole graph validated (2026-11-24 19:02:43 UTC):** `graph/validation.json` records **15,112,466** input names and lengths reconciled in order against `pan.syng.names`: **220** reference contigs plus **15,112,246** FLNC reads. All references and **15,111,707** reads have at least one syncmer; the remaining **539** reads are retained in the path table and identified in `graph/no-syncmer-paths.tsv` but cannot yield a syncmer hit. No assembly was cut or reads downsampled. `impg syng -t 24` exited 0 in 24 min 6 s, with peak RSS 20.6 GiB. The first installed October binary stopped with signal 11 before saving an index; the successful retry used upstream `impg` `7ba9a30b9a388f5a54bbbff830bd79b5a524abd4` with its pinned `vendor/syng` `099f51b4de4d4482f15e589818ecce0217165e0a`. The updated build includes the upstream long-edge fix but does not establish the cause of the first crash. Graph validation is distinct from completion of the all-path queries (`projection/projection.json`); the pilot numbers above are **not** whole-graph results.

## Files and rerun

Root: `/moosefs/erikg/fgfr3-tacc3/`. Raw reads, read IDs, full references, graphs, results and scratch stay there. Use `umask 022` and `TMPDIR=$R/scratch/isoseq-syng`. Do not stage on SSD. No `xsa` is needed for this analysis.

| Relative path under the root | Contents |
|---|---|
| `indexes/syng/chm13-grch38-flnc-v1/inputs/` | Inputs, hashes, sample/contig names, path counts, and indexed combined FASTA |
| `indexes/syng/chm13-grch38-flnc-v1/graph/pan` | Published and validated whole syng index prefix |
| `results/syng-flnc-v1/annotation/` | Source checksums, accession map, native-path `chm13.graph-path.gff3.gz`, distinct `fusion-exons.bed` and transcript-feature lookup |
| `results/syng-flnc-v1/junction/` | `junction.json`, bridge variants, exact probe/read table, RNA-implied parent coordinates and supporting CIGARs |
| `results/syng-flnc-v1/locus-pilot/` | Selection manifest, two slices with explicit offsets, 816-path syng prefix `graph/pan`, targeted `projection/` |
| `results/syng-flnc-v1/projection/` | **Completed whole graph**: `junction-coverage.tsv`, `read-evidence.tsv`, `exon-coverage.tsv`, `projected-exons.gff3.gz`, BEDPE/PAF/GAF and `projection.json` |
| `results/syng-flnc-v1/whole-graph-audit/` | Literal sequence checks of FLNC tile placements, reference controls and upstream-anchor rule on the graph-selected read set |

Whole run (sequential reproduction; annotation and read screening can start earlier once the corresponding input FASTAs have been published):

```bash
S=$PWD; R=/moosefs/erikg/fgfr3-tacc3
W=$R/indexes/syng/chm13-grch38-flnc-v1; O=$R/results/syng-flnc-v1
umask 022; export TMPDIR=$R/scratch/isoseq-syng
bash "$S/scripts/build_pinned_impg.sh"
export IMPG=$R/tools/impg-7ba9a30b9a388f5a54bbbff830bd79b5a524abd4/bin/impg
bash "$S/scripts/build_isoseq_syng.sh"
python3 -B "$S/scripts/prepare_chm13_annotation.py" "$W/inputs" "$O/annotation"
python3 -B "$S/scripts/isoseq_junction_probes.py" "$W/inputs/flnc.fa" "$O/annotation/gencode.v37.pc_transcripts.fa.gz" "$O/junction"
python3 -B "$S/scripts/project_isoseq_fusions.py" "$R"
python3 -B "$S/scripts/audit_whole_syng.py" "$R"
# Optional selected-path pilot, then RNA-base coordinates (requires mappy):
python3 -B "$S/scripts/isoseq_locus_pilot.py" "$R"
python3 -B "$S/scripts/isoseq_parent_coordinates.py" "$O"
```

Streaming `impg syng`: `-t 24`, length 63, s-mer 8, seed 7, position sample rate 256. Projection: `-t 8`, one stage at a time. `features-and-junctions.gaf` maps exact syncmers; `junction.paf` maps whole probes and overlapping 63-nt tiles to paths. Every candidate fusion tile crosses the proposed join. Counts are **unions of path IDs**, never summed tiles. `exons.bedpe` columns 1–3 are the homolog, 4–6 the input CHM13 interval; its identity tags are not base-identity measurements. GFF3 uses 1-based closed coordinates, BEDPE/PAF/read tables 0-based half-open. Pilot coordinates are local to the explicitly named slices; add their starts for full chr4 coordinates.
