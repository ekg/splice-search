# Decision log — how the shortlist was reached

Research question as posed: identify the most promising candidate inhibitors of
FGFR3–TACC3 for experimental investigation, with separate laboratory and clinical
rankings, GBM separated from extracranial disease, a critical evidence table, a
resistance analysis and a staged validation plan.

## Framing decisions

1. **"Approved FGFR inhibitor" was treated as a starting search term, not an answer.**
   The report leads with the observation that any pan-FGFR inhibitor will look active in
   an engineered F3T3 model, so the discriminating criteria became: fusion-selective
   killing, potency relative to *unbound* human exposure, and (for GBM) tumour exposure.
2. **Potency was re-expressed against unbound exposure.** This is the one piece of
   original analysis in the report: label `Cmax`/`Cmin` × `(1 − protein binding)` gives
   single-digit-to-low-twenty-nanomolar free concentrations for all three approved
   pan-FGFR inhibitors — i.e. roughly 4–10× the F3T3 cellular GI50, which is a thin
   margin, not a comfortable one. Arithmetic and assumptions: `scripts/unbound_exposure.py`.
3. **Clinical evidence was graded by denominator, not by journal.** A 23% ORR in 13
   patients (FIGHT-207 CNS subset) was explicitly subordinated to the 8% ORR in 74
   patients (FIGHT-209) for the same drug in the same disease.
4. **No individualised treatment recommendation.** The deliverable is a research
   prioritisation; dosing statements are limited to what labels and trials report.

## Why these five, and why not the others

| Compound | Kept because | Principal reservation |
|---|---|---|
| Erdafitinib | Only agent with a dedicated F3T3 glioma trial plus endogenous GSC potency data plus UC approval | Thin unbound margin; CNS exposure unmeasured; retinopathy DLT |
| Pemigatinib | Chemically distinct; the single most durable GBM response in the literature (15.9-month CR) | Dedicated GBM trial stopped for futility (ORR 8%) |
| Futibatinib | Only clinically approved *covalent* FGFR inhibitor → the resistance/gatekeeper arm | No F3T3 cohort at all; 2.9 h half-life |
| Vepugratinib | FGFR3-selective: the only way to test whether FGFR3 alone is sufficient | No GBM data, no fusion-only efficacy estimate, not purchasable |
| Fexagratinib | The F3T3-selected glioma trial with individual durable outliers; brain-oriented chemotype | Low average activity; limited development path |

| Rejected | Reason |
|---|---|
| Infigratinib | FDA approval withdrawn 16 May 2024; phase 0 showed inadequate tumour exposure and poor target modulation; drug unavailable |
| Debio 1347 | No F3T3-specific peer-reviewed dataset located; no brain data |
| Dovitinib / ponatinib / lucitanib | Multi-kinase, off-target toxicity, no F3T3 evidence |
| PD173074 | Tool compound only |
| H3B-6527 / fisogatinib | FGFR4-selective — wrong isoform |
| Rogaratinib | Considered and dropped: I could not verify its current development status or any F3T3 data from a primary source, so it is not named in the report |

## Judgment calls made under uncertainty

- **"Not reported" over inference.** Where a value was absent (brain `Kp,uu`,
  dabogratinib fusion potency, vepugratinib PK) the table says so rather than importing
  a number from a related compound.
- **Contradictions were kept, not smoothed.** The BLC2001 fusion-subgroup response
  (4/11) and the institutional series reporting poor fusion responses are both stated,
  as historical estimates. For current interpretation use the independently reviewed BLC2001 label and CDx bridging populations **separately** ([updated evidence](fusion-targeting-decision.md#how-far-does-the-clinical-analogy-reach)).
- **Conference abstracts were used but labelled.** CTNI-61 (n=5 evaluable), FIGHT-209
  (ASCO), FORAGER-1 (ASCO), the infigratinib phase 0 (ASCO) and the PROTAC abstracts are
  all marked `[C]`. The infigratinib phase 0 is the weakest-linked but most decision-
  relevant of these, and is flagged as such.
- **The TACC3-degrader axis was included as an alternative, not a candidate.**
  No PK, no selectivity data in primary literature, no supply — promoting it would
  violate the report's own rule against moving a laboratory probe into a clinical slot.

## What would change the rankings

| Observation | Effect |
|---|---|
| Unbound tumour concentration in non-enhancing F3T3 GBM below the cellular GI50 for erdafitinib/pemigatinib | GBM ranking collapses to "exposure-limited"; the field's priority becomes a CNS-penetrant FGFR3-selective agent |
| A dedicated F3T3 UC cohort showing fusion ORR ≈ mutation ORR | Removes the "fusion is more drug-sensitive" premise; FGFR3-selective agents lose their differentiation argument |
| Reproducible fusion-selective degradation in vivo with oral PK | Degraders move from alternative to candidate, because they bypass the ATP-site exposure problem |
| Resistance biopsies showing FGFR3 kinase-domain mutations in F3T3 GBM after erdafitinib | Futibatinib/vepugratinib/dabogratinib move up on mechanistic grounds despite absent efficacy data |

## Session facts

- Report search date: **2026-11-11**; session `01a1cb70-7479-7460-8a11-5c16d3ce355d`,
  model `lunaroute/glm-5.3`, cwd `/home/erikg/fgfr3-tacc3`.
- 65 research tool calls; full log in `data/raw/tool-calls.jsonl`, rendered summary in
  `notes/search_log.md`.
- No subagents, no code execution beyond read-only API queries and arithmetic.
