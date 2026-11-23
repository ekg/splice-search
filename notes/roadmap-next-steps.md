# Next steps — 90-day plan

**Written 2026-11-12.** Proposed sequencing, not a funded protocol. Week 0 = week commencing
**2026-11-16**. Companion to [`VISION.md`](../VISION.md) (research goal) and
[`design-memo-fusion-directed-inhibition.md`](design-memo-fusion-directed-inhibition.md)
(mechanism of one route). Nothing here has been performed in this repository.

Motivating case: a relapsed osteosarcoma with an RNA-supported, in-frame FGFR3–TACC3 fusion. Neither cellular coverage nor patient-tumour dependence is established. Extracranial disease does not eliminate exposure confounds. **Amended 2026-11-23:** the [decision memo](fusion-targeting-decision.md) sets the current order: selective RNA depletion versus kinase blockade first, immune presentation in parallel.

---

## The gating decision

**Is the expressed fusion required for growth, and does its removal do anything that kinase blockade does not?** Kinase and spindle effects can coexist. Neither a phospho stain nor a response in an engineered line establishes dependence in the case.

---

## Days 0–14 — three cheap, decisive actions

| # | Action | Cost / effort | What it settles |
|---|---|---|---|
| 1 | **Ask which relapse material is fusion-supported and fit for a junction-specific RNA or protein assay**; pFGFR3/pFRS2/pERK can be companion stains | pathology review first | Maps the target and its signalling context. The phospho stains cannot distinguish the fusion from normal receptors or establish dependence. |
| 2 | **Authenticate every model line** by junction RT-PCR + Sanger against local stocks | days | RT4 and RT112 are F3T3; **SW780 is FGFR3–BAIAP2L1 and is excluded** (errata E5); confirm any GBM GSC (GIC-1123-type) on receipt |
| 3 | **Order reagents**: erdafitinib, futibatinib, KHS101, FGFR3 N-terminal antibody, pERK/pFRS2 antibodies, NanoBiT vectors, doxycycline-inducible lentiviral system | 1–3 weeks lead time | Removes the reagent bottleneck from the critical path |

Rationale for (1): long reads establish transcript architecture in the material assayed, not uniform expression or protein abundance.
It does not establish dependence, and it does not tell you *which function* of the fusion the
tumour is using.

**Readout hierarchy (corrected 2026-11-15).** Phospho-ERK is a *wiring* readout, not a
kinase-activity readout: if a retained FGFR3 tail shifts output toward PLCγ/PKC, an active kinase
can give a weak ERK signal and be scored as inactive. Therefore:
- **primary:** pFGFR3 (activation loop Y647/Y648) and pFRS2 — direct evidence of kinase activity;
- **secondary (wiring):** pERK1/2, pPLCγ1, pSTAT3;
- treat "pERK negative" as uninformative on its own. See
  [`fusion-variant-architecture.md`](fusion-variant-architecture.md) §3 and §5.

---

## Weeks 2–8 — the causal controls

Two experiments, run in parallel, in the patient's own cells where culture is feasible.

### Experiment A — fusion knockdown with rescue
- siRNA or ASO across the junction; measure viability, pERK, and mitotic phenotype
  (spindle morphology, micronuclei, aneuploidy).
- Rescue with a knockdown-resistant fusion construct to prove on-target effect.
- **Do not use Cas13 for this yet**: collateral RNA damage confounds the interpretation, and
  the 2021 GBM Cas13 precedent was retracted (see errata).

### Experiment B — inducible CC-only poison
- TACC3 exons 13–16 with no kinase domain, doxycycline-inducible (design memo §5–6).
- This is simultaneously the dependence assay and the first direct test of the
  dimerisation hypothesis.
- Counter-screen: wild-type TACC3 homodimerisation and mitotic integrity in a non-fusion
  line. This is where most CC-directed programmes die; find out cheaply.

### Original decision table (superseded 2026-11-23; retained as prediction history)

**Not actionable.** The original µM criterion cannot be applied to an expressed bait. Negative pERK or any one phospho readout does not prove kinase independence; a positive dish experiment does not justify a clinical attempt. A negative experiment without adequate target engagement is uninterpretable. See the replacement [lab decision criteria](fusion-targeting-decision.md#the-experiment-to-give-the-cellular-testing-lab).

| Result | Interpretation | Decision |
|---|---|---|
| Knockdown kills; pFGFR3/pFRS2 fall; poison kills at ≤10 µM with ≥5× window vs WT TACC3 | Kinase-dependent **and** dimerisation-dependent | Proceed to chemistry (bivalent degrader) **and** to a clinical attempt |
| Knockdown kills; pFGFR3/pFRS2 unchanged but pERK/pPLCγ1/pSTAT3 change, or poison kills | Output not kinase-driven, or a non-MAPK wiring branch | Re-read stage 2 before concluding "mitotic": distinguish kinase-active-but-non-ERK from kinase-inactive. Only the latter predicts FGFR-inhibitor failure |
| Knockdown kills; pFGFR3, pFRS2 and all downstream readouts flat | Mitotic/TACC3 axis | FGFR inhibitors predicted to fail; pivot to TACC3/taxane axis |
| Poison kills everything, including WT-TACC3 controls | No therapeutic window | Abandon CC-directed chemistry; retain degradation with a junction-proximal binder |
| Neither knockdown nor poison kills | Fusion not the driver in this tumour | Stop this case; do not build a platform on it |

Recording these thresholds *before* the data exist is the point. Update the table, do not
rewrite history, if a threshold proves wrong in practice.

---

## Weeks 6–16 — branch, then commit to one chemistry aim

Historical proposals below, now conditional on verified engagement, parent sparing and additional value over the RNA/kinase benchmarks; no compound here is known to be resistance-proof.

| Aim | Case for | Case against |
|---|---|---|
| **Bivalent avidity degrader** (FGFR3-kinase-domain head + TACC3-coil head) — *flagship* | Could gain selectivity from recognition in cis; neither selectivity nor resistance profile is established | Needs a med-chemistry collaborator and a binding-head discovery step |
| Plain TACC3 PROTAC — *fast follower* | Precedent exists (SNIPER(TACC3)-11; KHS-C4 abstracts) | Crowded; competes on chemistry without a differentiation story; does not spare wild-type TACC3 |
| Junction neoantigen — *orthogonal* | Preclinical CTL work in osteosarcoma (Zhan 2024); case coverage, HLA and natural presentation unknown. Can be tested independently of growth dependence | Not a dimerisation strategy; competitive (SITC 2025 neopeptide screen exists); a collaboration, not a programme |

---

## Two strategic cautions

1. **Do not let one osteosarcoma dictate the platform.** Use it as the clean dependence test,
   but build reagents against RT112/RT4 and a GBM GSC, where the programme will be judged.
   VISION scopes GBM and urothelial carcinoma; other models test mechanism.
2. **The dimerisation interface is a tool target, not a product target.** It is wild-type
   TACC3 sequence. Success validates the *mechanism* for a degrader or bivalent design; it
   does not turn a coiled-coil binder into a drug.

---

## This week (week 0)

1. Order and run the pERK / pFGFR3 / pFRS2 stains on the block.
2. Clone the CC-only poison into an inducible vector; authenticate RT112/RT4 alongside.
3. Complete the prediction record in Appendix A — before the pERK result exists.
4. **Resolve the expressed ORF from long reads, not from genomic breakpoints.** Coding boundaries and inserted bases must be translated together. Dropping 9 nt alone does not shift phase.
   Confirm frame from FLNC/IsoSeq reads, and record the insertion and its support.

---

## Appendix A — prediction record (template, complete before results)

Fill this in and commit it. The value is in having the prediction on file before the data.

```
Case: osteosarcoma, FGFR3-TACC3 (de-identified)

Known at time of prediction
- Fusion detected: in-frame by collaborator-reported long-read ORF; cellular coverage and protein unknown
- Breakpoint: FGFR3 exon __ / TACC3 exon __
- Co-alterations: TP53 __ RB1 __ MYC __ CDK4 __ other __
- Specimen available: FFPE block __ frozen __ viable cells __

Prediction (circle one, then justify in one line)
- A) kinase-active        B) mitotic-function        C) fusion not the driver
Justification:

Falsification criteria (what result would prove the prediction wrong)
-

Next experiment implied by this prediction
-

Signed / dated:
```

---

## Appendix B — open repository tasks

- Corrected `v2` of the archived report body (four identifiers and the SW780 error are
  recorded in [`errata.md`](errata.md) but still present in the archived text).
- Branch protection on `main` now that the repository is shared.
- Decide whether the raw session transcript is committed or only its hash.
