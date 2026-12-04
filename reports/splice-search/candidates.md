# What the splice candidates mean

[Report overview](README.md) · [Methods](methods.md) · [Genome map](genome.md) · [How to look up any candidate](../../scripts/splice_atlas/GUIDE.md)

A candidate here is a **local model of two sequence segments meeting in cDNA**. A bridge is the observed sequence crossing that meeting point. A family is one such sequence, counted even when several models could explain it. These are not interchangeable: a molecule can contain several junctions, and an RNA sequence can be reproducible without a resolved genomic source.

## The whole catalogue, not just the named hits

| Frozen RNA class | All models | Specific bridge assay | Hit in ≥1 short library | Hit in ≥2 | Diverse in each of ≥2 | Compatible with supported DNA¹ |
|---|---:|---:|---:|---:|---:|---:|
| Recurrent physical split | 5,274 | 5,274 | 440 | 330 | 227 | 28 |
| One physical split molecule | 92,274 | 92,274 | 816 | 473 | 245 | 22 |
| Recurrent colinear chain | 929 | 929 | 573 | 419 | 240 | 0 |
| One colinear chain molecule | 4,276 | 4,276 | 850 | 456 | 200 | 0 |
| Ordinary or competing signature | 9,141 | 0 | — | — | — | 28 |
| No qualifying crossing sequence | 108,010 | 0 | — | — | — | 47 |
| **Total** | **219,904** | **102,753** | **2,679** | **1,678** | **912** | **125** |

¹ Number of **RNA models**, not DNA joins or confirmed splices. These 125 link to 61 supported DNA models and **include** the recurrent subset. Weak RNA is not upgraded on the strength of a DNA match. “Diverse” means ≥2 distinct paired sequences *within* a library. Dashes mean no specific assay, not zero expression. [Underlying counts](candidate-counts.tsv).

A **physical split** has evidence placing the two arms on one molecule; for recurrence, at least two distinct PacBio molecules had to pass the bridge screen. A singleton is weaker even if its bridge is found again in short reads: 245 singleton models do have diverse short support in multiple libraries. **Colinear chains** follow compatible reference order/chain geometry in the discovery test. Their abundant short support (573/929 recurrent) can be evidence of real transcription or read-through without a genome rearrangement. Neither a frequent colinear junction nor a backtrack alone establishes a fusion protein or circular RNA.

The 9,141 competing/ordinary models had a provisional sequence but no model-specific bridge surviving the screen. The 108,010 without a qualifying bridge had no adequate assay from the frozen procedure. They are retained with their reasons. Across all rows, there are **109,791 countable families**, of which **7,038** occur in more than one local context. Of 3,379 families seen in short reads, 700 were shared. Counting those 700 for every possible source would invent model-specific abundance.

## Seven plausible splices across a supported DNA rearrangement

These **seven recurrent RNA models** satisfy a retained-side, transcript-by-transcript compatibility test *without* directly reproducing the genomic junction. All seven linked DNA models had both split and actual mate-pair support. Six have **both** RNA boundaries at annotated exon edges and diverse short sequence support in multiple libraries. Only two of the seven yield one unambiguous oriented pair of RNA exon labels across all allowed cuts.

| RNA interpretation, or **DNA locus context** where RNA labels are ambiguous | April split molecules / distinct full-length spellings | Exact long molecules | Short libraries: exact / diverse | Both RNA exon edges? |
|---|---:|---:|---:|---|
| **PHF8 → EXOC4** (unique RNA pair) | 3 / 3 | 4 | 3 / 3 | Yes |
| **TENM3 → LINC01505** (unique RNA pair) | 2 / 2 | 2 | 0 / 0 | Not both |
| ZNF569/ZNF570 and AC010616.1/ATP1A3 spans; no unique RNA pair | 20 / 19 | 21 | 7 / 7 | Yes |
| AKNAD1 and overlapping AKNAD1/GPSM2 spans; no unique RNA pair | 3 / 3 | 32 | 6 / 5 | Yes |
| FBXL13 and GPM6B spans; no unique RNA pair | 2 / 2 | 2 | 5 / 4 | Yes |
| PHF3 and LINC01789 spans; no unique RNA pair | 3 / 3 | 3 | 5 / 3 | Yes |
| ACTN4 and DPY19L3 spans; no unique RNA pair | 2 / 2 | 2 | 2 / 2 | Yes |

The ZNF-region model illustrates the distinction: **19 different long cDNA spellings and seven diverse short libraries** are substantial evidence for the *sequence*. They do not resolve which of the overlapping genes supplied each arm. Conversely, TENM3 → LINC01505 has a consistent label and a compatible DNA geometry, but just two long molecules and **no specific short-library hit**. Neither belongs in a list of validated, expressed fusion proteins.

**PHF8 → EXOC4** combines evidence the other candidates often lack: a reproducible long sequence, a consistent gene assignment, two annotated exon edges, compatible April DNA, and short hits in relapse femur BG_F3 (13 fragments / 10 paired spellings), right-lung BG_L1 (15 / 8) and lung nodule PER_S10 (35 / 24). The *matched April* short library gave zero with both flanks sampled. That does not erase the three April long splits or genotype the other lesions. It is a good independent-material RNA validation candidate — and, after the strand correction, it is also the one candidate with a supported in-frame product: PHF8(1–123)::EXOC4(587–end), 396 codons open past the junction. See the [peptide analysis](junction-peptides.md). That is a predicted translation, not a detected protein.

## Direct genomic matches answer a different question

For **21** recurrent RNAs, the RNA cuts, retained sides, intervening bases and actual crossing sequence matched the genomic join. Eleven of these 21 had any model-specific short hit, eight in multiple libraries, and five were diverse in each of multiple libraries. **None of the 21 had a unique oriented pair of exon labels across all equivalent cuts.** Their strongest interpretation is that rearrangement sequence was present in the cDNA library. An unprocessed RNA, DNA carryover or a library artefact cannot be ruled out by that match. A direct match is not intrinsically better evidence of *splicing* than the seven processed candidates.

The 21 direct and seven splice-compatible RNAs map to **26**, not 28, distinct supported DNA models. Among the 28, **17** have any specific short hit and **11** are diverse in multiple libraries. Four further recurrent RNAs match **other** DNA nominees and do not promote them. For example, an RNA compatible with the STK25/THAP4 DNA-locus context has diverse hits in all eight libraries, but the DNA nominee failed the specificity audit; the RNA pair itself has no unique exon label. LOC124906123 → FRMPD2 has a consistent RNA label but no short hit and only an unresolved DNA nominee. A same-cuts/different-insert witness is not a matching genomic allele.

## Which other named RNA joins recur across libraries?

Of 5,274 recurrent splits, 618 gave one consistent exon label pair across all cuts; only **212** joined *different* labels, and **86** also had at least two distinct complete screened cDNAs. Of those 86, **five** also had a specific bridge in ≥2 short libraries. All five are shown below. This is a named, duplication-checked subset, **not** a ranking of all candidates or a filter used for discovery.

| Oriented exon labels | April split molecules / distinct full-length spellings | Exact long molecules | Short libraries: exact / diverse | Generic compatible DNA nominee? |
|---|---:|---:|---:|---|
| **C19orf47 → ZNF227** | 3 / 3 | 4 | 7 / 6 | None in the blind census; a later [targeted test](existing-material.md) found a tumour-specific chr19 join at base resolution |
| **PHF8 → EXOC4** | 3 / 3 | 4 | 3 / 3 | Supported; same splice candidate as above |
| **PSPC1 → ZMYM5** | 3 / 3 | 3 | 2 / 1 | None |
| **PLCXD1 → ZBTB7C** | 2 / 2 | 2 | 2 / 1 | None; no scoreable stored 63-mer, but exact bridge is assayable |
| **ZNF570 → PSG5** | 3 / 2 | 3 | 2 / 0 | None; one paired spelling per positive library |

C19orf47 → ZNF227 had six fragments with three paired spellings in the matched April short library alone. It is a candidate for a reproducible RNA junction even without a compatible DNA model. A failed link could reflect RNA processing, reference/transfer limits, a genomic lesion the DNA method missed, or a technical source. For ZNF570 → PSG5, two positive libraries each having only one paired spelling is weaker; it is **not** the ZNF-region model in the splice-compatible table.

## Specimens, overlap and the known control

The catalogue was discovered **only in April femur long RNA**. The eight short-read libraries then asked where those exact sequences could also be found. Of the 316 recurrent models with diverse short support somewhere, **182** met that criterion in both femur and lung short libraries, **11** in femur short libraries only, and **123** in lung short libraries only. “Lung short only” describes the *short-read survey*, not biological origin or exclusive expression in lung. 192 models had any specific hit in matched April short RNA; 185 of these also had a hit elsewhere. S10 and S11 are different lung nodules, not technical replicates. See [library sizes, hits and control counts](../../data/derived/rna_syng_final_short_library_summary.tsv) and [pairwise intersections](library-overlap.tsv); the same model can occur in many rows.

| Short library (collection) | Material | Usable paired fragments | Recurrent models with exact hit / diverse support |
|---|---|---:|---:|
| BG_F1 (Sep 2024) | Diagnostic femur, FFPE | 85,977,439 | 46 / 32 |
| BG_F2 (Dec 2024) | Resection femur, FFPE | 98,472,122 | 97 / 40 |
| BG_F3 (Mar 2026) | Relapse femur, FFPE | 95,056,519 | 242 / 161 |
| BG_F4 (Apr 2026) | Matched amputation femur, FFPE | 88,464,853 | 192 / 124 |
| BG_L1 (Apr 2026) | Right lung, FFPE | 120,933,468 | 276 / 187 |
| PER_S10 (Apr 2026) | Right lung nodule S10, frozen | 109,902,518 | 262 / 188 |
| PER_S11 (Apr 2026) | Right lung nodule S11, frozen | 136,388,199 | 272 / 205 |
| BG_L2 (Sep 2026) | Left lung, FFPE | 68,314,472 | 253 / 164 |

Each row tests the **same** 5,274 candidates from the long-read search. Library depth, preservation and sequence opportunity vary. Differences between rows are not evidence of clonal growth or an expression trajectory. Sample bindings were checked at [intake](../../notes/longitudinal-first-checkpoint.md); this does not rule out contamination or reverse-transcription artefacts for individual junctions.

The atlas first groups the 32 recurrent RNAs with a compatible DNA nominee (7 splice / 21 direct / 4 other DNA). Of these, 20 also had a specific short hit: **17** linked to supported DNA and **3** to other nominees. The remaining **5,242** recurrent models have no generic compatible DNA nominee: 215 have diverse short support in multiple libraries, 205 are other short positives, and 4,822 have no short hit. These three groups are disjoint. A negative comparison is conditional on coverage, the models actually nominated, and transfer of a complete cut pair.

**FGFR3–TACC3 demonstrates why a shared word and a failed generic link must both be kept.** The blind graph recovered the expected two-parent cut on **293** April molecules. Its 71-base bridge was present on **450**, but is compatible with **27** observed local contexts. The longer, more discriminating 112-base window was present on **434**, all within those 450. These are nested counts from the same library, not 1,177 observations to add. The expected model remained in the competing-signature class. The [three-piece derivative explanation](../../notes/april-paired-DNA.md) accounts for the full RNA sequence but does not override the general two-arm rule. It is separate from both tables above and from the deposited FGFR3 exon-17 → TACC3 exon-9 splice.

**What the deposited callers add.** A separate, earlier DNA-first comparison found compatible rows for 19 DNA models in seven retained caller tables (none available for BG_L2); 18 had a screened consensus word and reported split support. Those rows supply context for PHF3/LINC01789, ACTN4/DPY19L3 and PPP1R12C/VRK3, among others. Their gene assignments, breakpoints and denominators are caller-specific. Do not add 18 to the 26 here, or assign a caller's gene labels to an ambiguous blind RNA model. [DNA-first results and limitations](../../notes/genome-wide-dna-sv-census.md#after-the-dna-freeze-what-do-the-existing-rna-tables-add).
