# HLA typing and presentation competence

**Opened 2026-11-15; revised 2026-11-23.** For the [junction antigen hypothesis](vaccine-target-junction.md), first distinguish which peptide a person *could* present from what the malignant cells *do* present. No HLA type or presentation measurement is available here. HLA is not a prerequisite for testing junction RNAi or protein degradation.

## What to obtain, and how to interpret it

| Input | Useful analysis | Limit / decision |
|---|---|---|
| Existing clinical HLA report, or authorised normal/germline WGS/WES | Request two-field HLA-A/B/C; class II if pursuing CD4 recognition. For a research call use [OptiType](https://pubmed.ncbi.nlm.nih.gov/25143287/) and/or [HLA*LA](https://pubmed.ncbi.nlm.nih.gov/30942877/) with appropriate references and inputs. | Check HLA-locus coverage, ambiguity and concordance, not just total reads. Discrepancies require resolution, ideally accredited typing if the question becomes clinical. Do not assume clinical typing was already performed. |
| RNA-seq if no normal DNA is available | An RNA caller such as arcasHLA can nominate expressed alleles and provides an expression cross-check. | Tumour purity, allele-specific expression, mapping bias, coverage and HLA loss can hide an allele. Tumour RNA alone is not definitive germline typing. |
| Paired tumour and normal sequencing, HLA type, local copy number, purity and ploidy | Assess allele-specific loss (e.g. [LOHHLA](https://pubmed.ncbi.nlm.nih.gov/29107330/)), separately by timepoint/region if possible. Inspect B2M variants, second hit/copy number and tumour protein. | Loss of the **restricting** allele weakens that **allele–peptide pair in the affected cells**; it does not remove every HLA allele. A single B2M variant or monoallelic loss is not equivalent to complete functional loss. Confirmed biallelic functional loss strongly challenges direct classical class-I targeting in that population. |
| Tumour pathology and expression data | Malignant-cell HLA-ABC and B2M protein with internal positive controls; HLA-A/B/C, TAP1/2, NLRC5 and PSMB8/9 in bulk RNA as context. | Infiltrating cells can supply a strong RNA/protein signal. Bulk signatures and positive HLA IHC cannot identify a particular peptide–HLA complex. A poor-quality negative stain is not a biological conclusion. |
| Verified fusion-positive tissue/model, junction assay and eligible immune material | Evaluate where malignant cells express the junction and which retained alleles could present it. If feasible test HLA eluates and T-cell recognition on unpulsed targets. | Prediction, purified HLA binding, peptide-pulsed responses, and recognition of an endogenous tumour antigen answer different questions. |

## Decision rule

There is **no A*02:01 gate**. Score all typed, relevant HLA-A/B/C alleles against the verified junction; consider class II on its own evidence. A miss in a two-anchor lookup is not evidence that the minimal-epitope route is closed. A long peptide can broaden the processing possibilities in an APC, but cannot make an unpresented class-I tumour antigen appear. Do not substitute format choice for the unpulsed-target test. See the [decision memo](fusion-targeting-decision.md) for the positive and negative controls.

Ask the custodian for material availability and where approved analyses can run. Keep identifying information, individual HLA calls, raw reads and consent documents out of Git and issue threads. This is a feasibility plan, not a clinical diagnostic result.
