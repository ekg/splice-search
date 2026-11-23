# Evidence notes for the fusion inhibition vision

**Reviewed 11 November 2026.** This focused pass supports [VISION.md](../VISION.md).
It is not an exhaustive new systematic review and does not alter the archived
inhibitor report or its source registry. Proposed experiments and prioritisation in
the vision are research judgments, not published results.

**Follow-up (2026-11-23):** the [decision memo](fusion-targeting-decision.md) adds direct junction RNAi, WT spindle-TACC3 rescue, FGFR3-directed degradation, a surface-antibody comparator, and RNA-confirmed osteosarcoma pathology. This dated ledger documents the earlier pass.

## Source ledger

| Source | Evidence used | Limit in this pass |
|---|---|---|
| [Singh 2012, Science](https://pmc.ncbi.nlm.nih.gov/articles/PMC3677224/), DOI 10.1126/science.1220834 | Oncogenic fusion and kinase-dependent phenotypes | Preclinical discovery evidence, not proof of molecularly selective inhibition |
| [Wang 2023, Oncotarget](https://pmc.ncbi.nlm.nih.gov/articles/PMC9924825/), PMID 36780330 | Coiled-coil deletion mapping, variant activity and maturation/stability | Full text reviewed; requirements refer to tested constructs, not a universal clinical rule |
| [Nelson 2018, Oncotarget](https://pubmed.ncbi.nlm.nih.gov/30344944/) | Secretory pathway/membrane context and ERK | Primary abstract and indexed text inspected; no new localisation experiments |
| [Shibata 2022, Bioorg Med Chem Lett](https://pubmed.ncbi.nlm.nih.gov/35085722/), DOI 10.1016/j.bmcl.2022.128584 | SNIPER(TACC3)-11 depletion precedent and cIAP1 dependence | Primary abstract, also preserved in repository; normal-TACC3 sparing and a clinical window are not established by this evidence |
| [Li 2022, Molecular Therapy](https://pubmed.ncbi.nlm.nih.gov/35151844/), DOI 10.1016/j.ymthe.2022.02.009 | HSP90–CDC37 dependency | Primary record and indexed article text; altered sensitivity does not establish specific recognition of the fusion |
| [Wang 2024, OncoTargets and Therapy](https://pubmed.ncbi.nlm.nih.gov/39717713/), DOI 10.2147/OTT.S492659 | Reported RNA suppression and antiproliferative effects in bladder models | Abstract reviewed; full text was not accessible in this pass. Exact junction specificity, rescue sufficiency and collateral effects were not independently established here |
| [Polson 2018, Science Translational Medicine](https://pubmed.ncbi.nlm.nih.gov/30111643/), DOI 10.1126/scitranslmed.aar2718 | KHS101 activity associated with HSPD1 and metabolism | Does not assign the same off-target profile to every KHS-derived degrader |
| [Williams 2013, Human Molecular Genetics](https://pmc.ncbi.nlm.nih.gov/articles/PMC3554204/), DOI 10.1093/hmg/dds486 | SW780 carries FGFR3–BAIAP2L1 | Published online in 2012; journal issue in 2013. Verify actual stocks rather than relying on names |
| [AACR B120 2025](https://doi.org/10.1158/1535-7163.TARG-25-B120) | Reported KHS-C4 F3T3 degradation and cell effects | Conference abstract preserved in repository, not a full independent validation package |
| [AACR B041 2026](https://aacrjournals.org/clincancerres/article/32/14_Supplement/B041/786785/Abstract-B041-PROTAC-mediated-degradation-of-TACC3) | Additional reported C4 degradation and apoptosis | Search-indexed abstract text only; publisher returned HTTP 403. No inference of clinical safety, efficacy or brain penetration |

No verbatim article text was added in this update. Primary source links and concise
claim boundaries are retained instead. A source being indexed or peer reviewed is
not itself a check of every experimental conclusion.

## Excluded source

Wu et al., **Precise editing of FGFR3-TACC3 fusion genes with CRISPR-Cas13a in
glioblastoma**, DOI 10.1016/j.ymthe.2021.07.002, PMID 34274537, **was retracted in
2024**. The [PMC article](https://pmc.ncbi.nlm.nih.gov/articles/PMC8571169/) explicitly
marks the retraction; the [retraction record](https://pubmed.ncbi.nlm.nih.gov/38701794/)
has DOI 10.1016/j.ymthe.2024.04.032. It is excluded as efficacy or specificity evidence.
This paper is distinct from the Wang 2024 bladder study in the original survey.
The survey's existing source check does not imply that all related publications
outside its registry are unretracted.

## Clarifications when using the archived survey

- **SW780 is not an F3T3-positive model.** Use it, if relevant and authenticated, as
  an alternative-FGFR3-fusion comparator. The survey's Stage 1 list groups it with
  RT4/RT112 incorrectly.
- **Normal FGFR3 sparing is not sufficient for fusion selectivity.** A TACC3-directed
  agent must also be assessed against normal TACC3 and its cellular functions.
  Likewise, HSP90 inhibition can remove the fusion without specifically recognising it.
- **Degradation does not automatically bypass exposure or resistance.** It still
  requires tissue and cellular access and productive machinery. Any superiority to
  ATP-site inhibition must be shown at comparable pathway suppression and exposure.
- **Cas13 acts on RNA.** Do not call RNA knockdown a DNA knockout, and do not infer
  fusion dependence solely from killing when collateral RNA damage is possible.
- **Deletion mapping is context-specific.** Do not infer that every clinically detected
  breakpoint is active or inactive from a single set of engineered constructs.

These qualifications guide the new programme; they are not a comprehensive audit
of all clinical, pharmacokinetic or numerical claims in the archived survey.

## Search scope and reproducibility

The focused search covered FGFR3–TACC3 junction targeting, coiled-coil requirements,
trafficking, HSP90, TACC3 degradation, KHS101/HSPD1, Cas13 specificity/retractions,
and SW780 fusion identity. Primary records were preferred. Abstract-only claims are
labelled above. No compound was ordered, model manipulated, or experimental result
generated. Repository consistency checks validate the historical data structure and
arithmetic, not the biological truth of this proposed programme.
