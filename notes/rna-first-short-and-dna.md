# April RNA junctions in eight short-read libraries and the frozen DNA census

**28 recurrent April RNA models were compatible with 26 previously supported April DNA models.** For 21 RNA models, the coupled genomic cuts, intervening sequence and observed crossing sequence agreed. Seven were compatible with a splice across the DNA rearrangement, but did not directly match the genomic junction. **Eleven** of the 28 also had at least two distinct paired-read sequences in each of at least two RNA libraries. These are computational associations between local models, not 28 proven rearrangements or 11 confirmed fusion proteins.

The [blind discovery and long-read recount](rna-first-full.md) came first. Neither DNA nominees, known gene pairs nor deposited calls were used to find RNA junctions. We froze the RNA models, screened their diagnostic sequences against ordinary and competing contexts, tested these sequences on unfiltered short reads, and **only then** looked up the 1,423 frozen DNA nominees. We did not rescan WGS, retier any DNA model or infer a genotype for another lesion.

## Where the short-read evidence was found

The survey covered **809,746,951 original pairs** (803,509,590 usable) in **21 lanes from eight libraries**. A hit required an exact junction sequence wholly within one Q20 mate; multiple words, orientations or mates supporting a model counted once per fragment. Distinct paired sequences are a duplication check, not UMIs, cells or independently prepared libraries. The matched April library passed its prespecified calibration before the other seven were tested. All compressed inputs were hashed. All 20 available publisher MD5s were verified; the other 22 inputs had local hashes and size/metadata checks, not publisher checksums. The original strict-control fragment IDs and paired-sequence spellings were recovered in each library.

Each row below tests the **same 5,274** model-specific recurrent physical-split candidates discovered in April long RNA. Rows overlap and must not be summed to count models. “Diverse” requires ≥2 distinct paired sequences for that model **in the indicated library**.

| Short RNA library | Original pairs | Recurrent models with exact hit | Of these, diverse | Historical strict FGFR3–TACC3 control fragments |
|---|---:|---:|---:|---:|
| BG_F4 (matched April) | 88,912,995 | 192 | 124 | 20 |
| BG_F1 | 86,590,312 | 46 | 32 | 3 (indeterminate) |
| BG_F2 | 100,402,694 | 97 | 40 | 39 |
| BG_F3 | 95,691,759 | 242 | 161 | 135 |
| BG_L1 | 121,845,369 | 276 | 187 | 22 |
| BG_L2 | 68,651,113 | 253 | 164 | 90 |
| PER_S10 | 110,561,834 | 262 | 188 | 765 |
| PER_S11 | 137,090,875 | 272 | 205 | 5,156 |

**Across libraries, 440 distinct recurrent models had any hit; 330 had hits in multiple libraries.** Of the 440, seven were found only in the matched April short reads, 185 in April and elsewhere, and 248 only in other short-read libraries. All 440 were originally observed in April long RNA. For 316 models, at least one short library met the diversity criterion; **227** met it in each of at least two libraries. Absence of a short hit in April does not negate a long-read observation. S10 and S11 are from distinct nodules, not technical replicates. This is a search for April-derived sequences, not de novo discovery in the other libraries.

Across *all* evidence classes, the survey found 3,379 of 109,791 assayed sequence families, 700 of them shared across local model contexts. It found a model-specific bridge for 2,679 of the 102,753 models with a specific assay; 1,678 of these were detected in multiple libraries. **117,151 other models had no model-specific short-read assay (`NA`, not zero).** A zero for a testable model is further distinguished by whether both flanks were sampled, flank opportunity was low, or the word could not fit in a read. No zero is evidence of absence from an unassayed tissue.

[Per-library counts, opportunity and controls (TSV)](../data/derived/rna_syng_final_short_library_summary.tsv) · [Cross-library intersections and histograms](../data/derived/rna_syng_final_full_short_RNA_series.json).

## Matching RNA and DNA without equating their breakpoints

The DNA and RNA coordinate systems differ. We located each original GRCh38 DNA cut on CHM13 using an intact **ordinary reference neighborhood** whose two flanks were individually unique in both assemblies. Of 15,270 distinct source positions, 7,395 transferred uniquely, 4,479 were nonunique, and 3,396 had no intact exact neighborhood. To test an adjacency required **both** ends from a single coupled cut pair, with their retained sides and actual insert. At least one whole pair transferred for 562/672 paired-supported and 51/69 split-supported DNA models (613/741 supported total), and for 228/682 other nominees. Unplaced pairs are unassessable. Placement of an ordinary neighborhood does not mean the tumour junction was found in a public assembly.

For a **direct** link, both interbase cuts, retained sides and actual intervening sequence agree; we separately tested for a literal observed RNA/genomic crossing word. For a **splice-compatible** link, an oriented annotated transcript on each arm must span the DNA and RNA positions, the retained RNA base must be exonic, and it must be on the retained side of that same coupled DNA pair. Gene labels alone do not count. We re-extracted all 7,395 uniquely placed reference neighborhoods on both named assemblies and checked every reported positive or insert-discordant link against its witnesses.

| Recurrent RNA models linked to previously supported DNA | Distinct RNA models | Distinct DNA models | Direct, identical crossing word (RNA) | Splice-compatible only (RNA) |
|---|---:|---:|---:|---:|
| All such links | 28 | 26 | 21 | 7 |
| Also a specific short hit in ≥1 library | 17 | 16 | 11 | 6 |
| Also a specific short hit in ≥2 libraries | 14 | 13 | 8 | 6 |
| Also ≥2 distinct paired sequences in each of ≥2 libraries | 11 | 10 | 5 | 6 |

All 26 DNA models were in the pre-existing paired-supported tier. Six of the seven splice-only RNAs had **both** RNA boundaries on annotated exon edges. A DNA model can be compatible with more than one RNA model. The direct matches show the genomic junction sequence in a cDNA library; by themselves they do not establish a mature, processed fusion transcript. Nor does the geometry of a possible splice prove it occurred on a specific derivative DNA molecule.

For contrast, including **all** local RNA models, even those without a qualifying bridge, gives 125 RNA models compatible with 61 supported DNA models. This is not a stronger or an additional set of findings. Four recurrent RNAs were compatible with four *other* DNA nominees; those nominees are **not** promoted. Neither set is added to the [earlier, DNA-first deposited-caller study](genome-wide-dna-sv-census.md). Failure to link a frozen RNA model to this finite DNA shortlist is not evidence of RNA artefact or DNA absence.

[Link counts by rule and evidence stratum (TSV)](../data/derived/rna_syng_final_recurrent_RNA_DNA_summary.tsv) · [Transfer opportunity and original DNA strata](../data/derived/rna_syng_final_post_RNA_DNA_context.json) · [Independent computational witness checks](../data/derived/rna_syng_final_RNA_DNA_joint_witness_audit.json).

## Why the general rule missed the known FGFR3–TACC3 model

All five equivalent DNA cut pairs transferred. Nevertheless, **the expected blind RNA model did not pass either generic link rule**. In its two-parent coding-transcript representation the retained TACC3 base was on the discarded side of the DNA cut in every tested same-side configuration. An exact sequence match to that RNA is not the same as assigning the correct genomic source for every base.

We separately re-spelled the [previously reconstructed derivative model](april-paired-DNA.md) from GRCh38: **51 FGFR3 bases + 13 intronic TACC3 bases + 48 downstream exonic TACC3 bases** reproduce all 112 observed bases after excision of 194 bases. This is a check of an already identified sequence-consistent explanation, not an independent experiment or physical phasing. It is **not added** to the 28 RNA/26 DNA result. The miss precludes treating the generic rule as a sensitivity benchmark.

The blind RNA cut model was proposed on 293 long-read molecules. The exact 112-base window was found on 434 molecules; **one** shorter 71-base sequence family was found on 450, including all 434. The 71-base sequence fits 27 local contexts, so its count cannot be credited to each of them. In matched April short RNA, the 71-base and historical strict assays hit the same 20 fragments (10 distinct paired sequences). They need not select identical fragments in other libraries. BG_F1 remains **indeterminate**, with three strict fragments but one paired sequence; the other seven libraries retain their historical *detected* status for the strict control. See the [targeted timeline](longitudinal-targeted-timeline.md) for its separate interpretation.

## Files and scope

- [Final aggregate release receipt](../data/derived/rna_syng_final_RNA_short_and_DNA_release.json). A fresh reviewer saw aggregate counts only. The host checked the read-level unions, historical control identities, stored-node opportunity, reference transfers and positive-link witnesses. Neither the reviewer nor the computation supplies independent biological validation.
- The host-private `rna-discovery-v2/full-short-RNA-series-v1/` contains the **219,904-row model-by-library** and **109,791-row family-by-library** matrices, preserving zeros, missing assays, long-read rankings, counts and paired-sequence diversity. `RNA-short-and-DNA-release-v1/private-linked-recurrent.tsv` joins the recurrent link rows to their support and original DNA stratum. `RNA-DNA-joint-witness-audit-v1/` retains the broader links; the underlying model and reference-path evidence is **not** exported to Git.
- This completes the April blind long-read discovery, eight-library unfiltered RNA baseline and post-freeze comparison to existing DNA evidence. A short-read *filter benchmark*, a new short-read graph and patient-wide projection were not run. No claim is made about independent event count, allelic phase, protein production, mechanism or treatment.
