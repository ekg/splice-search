# What the local DNA joins reveal about the tumour genome

[Report overview](README.md) · [Splice candidates](candidates.md) · [Methods](methods.md)

**The April femur DNA contains both widely distributed abnormal joins and tight clusters of related local sequences.** Even after setting aside joins that touch extreme narrow tumour depth peaks, there are **152 between-chromosome models across 59 chromosome pairs**. At the same time, **127** supported models touch a single 499-base stretch of chr18. Both observations would be lost in a list of named gene fusions. Neither yields a karyotype or a count of independent mutations.

## Which joins had DNA support?

Every original pair from tumour WGS and matched blood (PBMC) WGS was searched. Of **1,423** recurrent primary-chromosome nominees, **672** had high-quality split-read evidence and at least two templates with both sequenced mates facing correctly across the join. Another **69** had high-quality splits but their ends were too close for that mate-geometry test. They were not counted as failed or positive pair tests. The remaining 682 had a primary audit outcome of ambiguous/ordinary sequence (539), local PBMC support (32), limited PBMC opportunity (6), or unresolved nomination (105). These are not biological negatives.

| Observed DNA geometry | Split + mate support | Split; mate test not applicable | Total | What a local join can show |
|---|---:|---:|---:|---|
| Different chromosomes | 210 | 0 | **210** | Two sequences assigned to different chromosomes meet. Does not establish a reciprocal translocation. |
| Same chromosome, strand flip | 204 | 65 | **269** | Inversion-like join. The second end of a complete inversion is not established. |
| Same direction, backward jump | 130 | 3 | **133** | Duplication-like order. Not proof of a simple tandem duplication or a copy count. |
| Same direction, forward skip | 128 | 1 | **129** | Deletion-like order. Not proof of net DNA loss. |
| **Total** | **672** | **69** | **741** | Local models from one tumour/blood comparison. |

In the paired tier the medians were nine graph-split templates, 21 high-quality alignment splits and 21 mate-pair templates, but **39 distinct templates** in the split/pair/word union: one fragment can support several tests. PBMC had depth at the cuts and no local supporting reads by the frozen rules. Both samples had ≥20 high-quality aligned bases at 90.68% of primary nuclear positions. That is depth, **not** 90.68% sensitivity to rearrangements. Short arms, repetitive flanks, novel inserts, nonprimary sequence and variants without a spanning read can escape this census.

## Where are the joins?

![Chromosome-pair counts for all 741 supported models and the 521 not touching a flagged tumour depth peak](genome-map.svg)

[All 300 chromosome-pair cells, including zeros (TSV)](chromosome-pairs.tsv). Each local model contributes **once** to each panel it qualifies for. Between-chromosome joins occupy 62 distinct chromosome pairs before the peak exclusion. Within-chromosome models are most numerous on chr12 (136), chr2 (114) and chr18 (85); 78, three and 77 of those, respectively, touch a flagged peak. The most frequent cross-chromosome pair is chr6/chr18: **64** models, **54** touching some flagged peak. **48** specifically link the short chr18 peak to a roughly 2.2-kb span on chr6. In contrast, all **21** chr2/chr6 models are outside the flagged-peak set.

Most supported models would be missed by requiring a candidate gene at **both** ends: 219 have neither retained end inside an annotated transcript span, 294 have one end, 29 touch only the same gene, and 83 have different labels without a compatible orientation. **116** have at least one distinct gene pair compatible with the retained sides. That is a DNA annotation fraction, not an expressed-fusion rate. No exact junction word for any of the 741 was found in the **466** HPRC r2 assembly sets tested. This rules out those exact spellings on the assessed paths, not every constitutional or homologous allele. Thirteen *other* nominees had a verified uniquely anchored join on a public path; none was promoted. [Panel results](../../notes/impg-syng-junction-query-run.md).

## How much of the apparent complexity is focal?

We flagged a narrow tumour peak when median depth in a 20-base core was ≥300× and ≥5 times the local flanks and the retained base sat in a bounded run ≤2 kb at that threshold. **220** models touched such a peak (85 at one end, 135 at both); **zero** had a flagged PBMC end. “Not flagged” includes a few ends with unevaluable flank context; it is not evidence that every remaining end has ordinary copy number. The same chr18 peak accounts for **127 of the 220**, not 127 additional models. Two other, overlapping alignment-gap spellings also occur there. In the separate gap audit, neither alternate's mate reached a tested unique flank outside the peak. Do not add them to 741. [Depth and gap evidence](../../notes/genome-wide-dna-sv-census.md#many-supported-words-cluster-in-very-short-very-deep-regions).

A second view groups nearby ends without pretending they are phased. Put each **retained base** into a GRCh38 window and connect its two windows with one edge per supported DNA model. Keep self-loops and parallel edges; do **not** connect adjacent reference windows just because they are neighbors. A connected group says the models share occupied windows. It says nothing about whether the corresponding sequences were ever on one chromosome or in one cell.

| Window width (origin zero) | Groups, all 741 | Largest group, models | Groups, 521 not peak-flagged | Largest group, models |
|---|---:|---:|---:|---:|
| 1 base, representative cuts | 683 | 9 | 519 | 2 |
| 1 kb | 388 | 151 | 391 | 45 |
| **10 kb** | **324** | **154** | **328** | **46** |
| 100 kb | 236 | 166 | 242 | 51 |

The largest **10-kb** group has 154 models but just **17 window pairs among 15 windows across seven chromosomes**. Of the 154, **139** touch a tumour peak. The next group contains **127** models within chr12; it is *not* the 127-model chr18-peak subset. With the 220 peak-touching models set aside and the same binning rule, the largest remaining group contains **46** chr12 models. Removing edges can *increase* the number of groups by breaking connections.

The result depends on scale: shifting the 10-kb origin by half a window changes the largest all-model group from 154 to **158**. At 100 kb, moving the origin changes it from 166 to **218**. At single-base resolution, **506** of 741 models can move to a different bin pair under an equally valid coupled cut; at 10 kb none can, for either of the two tested origins. Thus there really is coordinate concentration, but the group sizes are not biological event counts. [All widths, offsets and cut sensitivity](window-sensitivity.tsv).

## How does RNA relate to this map?

| Supported DNA subset | DNA models | At least one whole cut pair transferable to CHM13 | DNA models with recurrent compatible RNA | Distinct recurrent RNA models |
|---|---:|---:|---:|---:|
| Touches a flagged narrow peak | 220 | 170 | **0** | **0** |
| Not flagged at either end | 521 | 443 | **26** | **28** |
| **All supported** | **741** | **613** | **26** | **28** |

**Reference transfer and mate geometry are different tests.** The former transfers two *ordinary reference neighborhoods* for an allowed pair of cuts. It succeeded for 562 of 672 paired-supported models and 51 of the 69 models too close for the *physical mate* test. The 69 are therefore correctly included in the denominators above. The result concerns the generic recurrent RNA links, not every possible transcript or the separately reconstructed FGFR3–TACC3 splice. It does not demonstrate that peak-associated DNA is untranscribed, artefactual, or depleted for RNA in other samples. Transfer, annotation, expression, read length and discovery opportunity differ across loci.

**What remains unresolved.** These data support local junction sequences and their directions. They do not phase them through repetitive regions, explain the focal depth peaks, establish absolute or allele-specific copy number, identify whole-genome doubling, distinguish amplification from a library effect at every hotspot, or order the changes in time. For the focal chr18 models, a long DNA molecule from independent material connecting the alternate sequence to **unique DNA beyond the peak** would distinguish explanations that thousands of additional reads confined to the same short interval cannot.
