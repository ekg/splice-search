# Design memo — fusion-directed inhibition of FGFR3–TACC3

**Date:** 2026-11-11. **Status:** design analysis, not a protocol. **Motivating case:** an
relapsed osteosarcoma with an RNA-supported, in-frame FGFR3–TACC3 fusion. **Updated 2026-11-23:** use the [decision memo](fusion-targeting-decision.md) for priorities and decision criteria.

**Scope:** how to attack the fusion protein itself — dimerisation, degradation, and
dominant-negative constructs — rather than the ATP site. Companion to
`reports/2026-11-11_FGFR3-TACC3_candidate-inhibitors.md`, which covers pharmacological
inhibitors; §10 below carries the tumour-specific implications.

**Question that triggered this memo:** can we block dimerisation of the fusion itself,
not just "the tails"? And can we deliver a second, disabled fusion that poisons the first?

**Relationship to the programme vision.** This memo is a mechanism annex to
[`VISION.md`](../VISION.md); the vision sets the research goal and the experiment order,
this memo works through one route in detail. It adopts the vision's four separate claims,
which are not interchangeable:

1. **Fusion inhibition** — reduces activity, abundance or production of F3T3;
2. **FGFR3 isoform selectivity** — prefers FGFR3 over FGFR1/2/4 (says nothing about F3T3 vs normal FGFR3);
3. **Molecular fusion selectivity** — engages or removes F3T3 while sparing *both* unfused parents;
4. **Selective tumour dependence** — preferentially impairs fusion-dependent cells.

Most of what follows concerns molecular recognition and dependence. Neither suffices to predict clinical benefit; distribution and a safety window matter too.

---

## 0. Verdict

1. **"The fusion's dimerisation" is the TACC3 coiled coil** — there is no other
   fusion-encoded dimerisation module. That coiled coil is **wild-type TACC3 sequence**,
   which is the central obstacle: any agent that binds it also binds the mitotic protein
   the cell needs.
2. **A conventional small molecule against the coiled coil is a low-probability
   programme.** Coiled coils are the archetypal undruggable PPI (no pocket; the bZIP
   inhibitor T-5224 reached phase II and was discontinued). A **bivalent/avidity** design
   is the only architecture I would take into chemistry, because it gets selectivity from
   geometry rather than from the shared interface.
3. **Use CC-only as a mechanistic probe.** Neither binding nor kinase-domain counting establishes dominant-negative activity. A bait could inhibit or stabilise the fusion, or harm the normal spindle.

---

## 1. What "the fusion's dimerisation" actually is

| Interface | Function | Shared with wild-type? | Druggability |
|---|---|---|---|
| **TACC3 coiled coil** (≥5 heptads of exon 13 + exons 14–16) | Forces the two FGFR3 kinase domains into proximity; constitutive, ligand-independent | **Yes — identical WT sequence** | Poor: shallow, extended α-helical PPI, no cavity |
| **FGFR3 kinase-domain asymmetric dimer** | Required for trans-autophosphorylation | Yes (WT FGFR3) | Real allosteric site class; no F3T3-specific compounds exist |
| **FGFR3 ectodomain** | Retained in these variants | Yes | Antibody-accessible if at the surface; RT112 ectodomain-antibody activity is reported, not proof of CC disruption (Yang 2024, PMID 39082679) |
| **The junction** | Only genuinely fusion-unique surface — **but its sequence is variant-specific** | **No** | Intracellular; consider peptide–HLA or a binder to the junction **with its flanks**. Accessibility must be measured |

**Established:** the coiled-coil region (exons 13–16, minimum 5 heptads of exon 13) is
required for transformation, and disulfide-bond formation is required for stability
(Wang et al., *Oncotarget* 2023; DOI 10.18632/oncotarget.28359). Membrane delivery and ERK
output are also required (Nelson et al., *Oncotarget* 2018; PMID 30344944).

**Inference [H]:** because the interface is the only element holding the kinase domains
together, disrupting it should be functionally equivalent to kinase inhibition — but with a
different resistance profile (§4).

**Variant caveat — read this before designing a reagent.** The table describes the *canonical*
variant (FGFR3 1–760 + TACC3 648–838). Junction position and retained FGFR3 tail are
**variant-specific**: a collaborator case (CDC_001) carries FGFR3 **1–798** + a 4-residue
insertion (RGMG) + TACC3 **583–838**, i.e. the disordered C-terminal tail (765–798) is retained
and the junction sequence is different. Consequences: junction-directed reagents must be built
per variant; the retained tail may change downstream wiring (so kinase activity cannot be
inferred from pERK alone); and the TACC3 start site changes how much sequence sits N-terminal to
the coiled coil. Details and the comparator panel: [`fusion-variant-architecture.md`](fusion-variant-architecture.md).

**A near-neighbour that is not a model for this.** The other recurrent bladder FGFR3 fusion,
**FGFR3–BAIAP2L1** (t(4;7)), retains the IRSp53/MIM actin-binding domain rather than the
TACC coiled coil (Williams et al., *Hum Mol Genet* 2013; DOI 10.1093/hmg/dds486). It is a
different assembly mechanism; SW780, the standard BAIAP2L1 line, is therefore a comparator
for "another FGFR3 fusion" and **not** an F3T3 model. The archived report grouped it with
RT4/RT112 incorrectly — see `notes/errata.md`, E5.

---

## 2. Feasibility of small-molecule dimerisation blockade

| Modality | Feasibility | Basis |
|---|---|---|
| Small molecule, orthosteric on the coiled coil | **Low** | Coiled coils lack defined pockets; numerous attempts have had limited success and the bZIP inhibitor T-5224 was discontinued after phase II (Arora & Mason, *InsiliCoil* review, PMC12930490, 2025) |
| Peptide / peptidomimetic (incl. stapled) | **Plausible** | De novo coiled-coil peptides are an established PPI-disruption scaffold class (Fletcher et al., *Chem Sci* 2018; DOI 10.1039/C8SC02643B); the minimal unit (5 heptads + exons 14–16) is peptide-sized |
| Bivalent / avidity (kinase-domain head + CC head) | **Untested design** | Test whether linking both elements in one polypeptide creates preference over separate co-expressed parents |
| Degradation (SNIPER/PROTAC) | **Exists preclinically** | See §7 |
| Genetic (dominant-negative construct) | **Exists as a tool; delivery-limited** | See §5–6 |

Only ~117 protein–protein interactions across the human interactome have any reported
inhibitor at all, and α-helical interfaces are among the hardest; treat any coiled-coil
small-molecule programme as a discovery project with a binary readout, not a lead
optimisation exercise.

---

## 3. The selectivity problem, and the two ways around it

The TACC3 coiled coil is required for mitosis in every dividing cell. A CC-directed agent
is therefore a mitotic poison with a fusion-shaped target. Two routes to selectivity:

1. **Avidity / bivalent design.** One head on the FGFR3 kinase domain, one on the TACC3
   coiled coil. WT TACC3 homodimers present only the second; WT FGFR3 presents only the
   first; only the fusion presents both at fixed intramolecular geometry. Whether this produces selective engagement is unknown: compare each arm alone and both WT parents co-expressed in trans.
2. **Junction-directed.** Peptides spanning the fusion junction are being mined as HLA
   ligands (36 peptides screened against HLA-A\*01:01; SITC 2025 abstract 939,
   DOI 10.1136/jitc-2025-SITC2025.0939) and iPSC-derived CTL activity was reported in osteosarcoma models, without establishing the CDC_001 peptide–HLA pair (Zhan et al.,
   *Int Immunopharmacol* 2024; PMID 39306889). Neither is a dimerisation strategy, but the
   junction is the only truly fusion-unique target.

**Note on "obligate heterodimer" engineering.** The classic knob-into-holes / acid–base
coiled-coil pairing tricks require mutating *both* strands. The endogenous fusion cannot be
mutated, so this route first requires gene editing of the fusion itself — a two-step
therapy, and therefore out of scope for a drug.

---

## 4. Why dimerisation blockade is still worth pursuing

An agent with no ATP-site interaction could retain activity against some forms of ATP-site resistance. This is one
documented failure mode of the current drug class: gatekeeper (V555M), molecular-brake
(N540K), V553L/M and E587Q mutations accounted for a third of acquired resistance in
FGFR-driven urothelial cancer (Facchinetti et al., *Cancer Discov* 2023;
DOI 10.1158/2159-8290.CD-22-1441). A dimerisation disruptor has no ATP pocket to mutate.

It also has a second, under-appreciated property: the TACC3 moiety carries mitotic
functions independent of kinase output, and in some cellular contexts F3T3 localises to
spindle microtubules and drives mitotic errors **without** canonical MAPK/PI3K activation
(Singh et al., *Science* 2012, DOI 10.1126/science.1220834; discussed in Brown et al.,
*Oncogene* 2023, DOI 10.1038/s41388-023-02705-7). Fusion depletion partly corrected a spindle defect that kinase inhibition did not correct in RT112 (Sarkar 2017, PMID 28855393). A CC-directed agent could correct **or aggravate** it.

---

## 5. Dominant-negative constructs — the kinase-dead inversion

**Claim under test:** co-express a second, disabled version of the fusion so that it
hetero-dimerises with the oncogenic protein and shuts it down.

**Toy model, not established mechanics.** Two full fusion chains carry two kinase domains. A CC-only partner would leave one kinase domain; a kinase-dead fusion would leave one catalytically competent domain among two domains. This accounting predicts neither activation state nor downstream signalling. A phosphorylated inactive chain could still scaffold signalling.

Stoichiometry for the CC-only design, assuming random pairing, two-stranded dimers and
equal affinities, ignoring WT competition (heteropair fraction among fusion chains = p/(1+p), p = bait:fusion ratio):

| bait : fusion | fusion chains in heteropairs (activity unknown) |
|---|---|
| 1 : 1 | 50% |
| 3 : 1 | 75% |
| 10 : 1 | 91% |

These numbers describe idealised occupancy, not signal inhibition.

**Assumptions to state plainly [H]:** random pairing; strictly two-stranded dimers; no
higher-order assembly. If the fusion forms higher-order oligomers — plausible given TACC3
self-association and the disulfide-dependent species reported by Wang 2023 — even the direction of error in the table is unknown.

**Caveat:** kinase-dead RTKs *can* act dominant-negatively in other systems (the
EGFR K721R precedent), but that efficacy depends on the dead chain being a poor substrate
and on trapping the partner in an inactive conformation. In a coiled-coil-driven system
neither is guaranteed. If a kinase-dead construct is used anyway, it must additionally
carry activation-loop and docking-tyrosine → phenylalanine substitutions, and its behaviour
must be measured rather than assumed.

---

## 6. Three architectures, graded

| Design | Construct | Mechanism | Selectivity vs WT TACC3 |
|---|---|---|---|
| **A. CC-only poison** | TACC3 exons 13–16, no kinase | Occupies one CC strand, leaving the fusion with a single kinase domain | **Poor** — pairs equally with WT TACC3; expect mitotic toxicity |
| **B. Bivalent poison fusion** | CC strand + low-affinity FGFR3-kinase-domain binder | Test whether both elements are engaged in cis rather than in trans | **Unmeasured** |
| **C. bioPROTAC / "ubiquitin body"** | anti-FGFR3 or anti-TACC3 binder + E3 ligase (SPOP/CRBN) | Removes the protein instead of poisoning assembly | Binder-dependent |
| D. kinase-dead F3T3 | FGFR3(K508M)-TACC3 ± Y→F | See §5 | Not selective |
| E. mislocalisation | CC + NLS/ER-retention signal | Drags the fusion out of the membrane compartment it requires (Nelson 2018) | Poor (shares CC) but simple to build |

Design **E** is underrated: it exploits a hard requirement (membrane localisation) rather
than competing for an interface, and it is trivial to clone.

---

## 7. What already exists that removes or blocks the whole protein

- **TACC3-directed degradation.** SNIPER(TACC3) chemistry dates to 2014 (Ohoka et al.,
  *Cell Death Dis*, DOI 10.1038/cddis.2014.471); SNIPER(TACC3)-11 degrades F3T3 in RT4 cells
  while sparing wild-type **FGFR3** (Shibata et al., *Bioorg Med Chem Lett* 2022;
  DOI 10.1016/j.bmcl.2022.128584); PROTAC KHS-C4-class compounds degrade at low nanomolar
  with fusion-selective killing (AACR abstract B120, 2025;
  DOI 10.1158/1535-7163.TARG-25-B120). **Read the selectivity claim carefully:** the SNIPER uses a TACC3 ligand (KHS108); KHS101 is related but not the ligand named for compound 5a by Shibata — so "sparing wild-type FGFR3" does **not** mean "sparing wild-type TACC3".
- **Antibody–drug conjugate.** AMB302/GR1017 binds the retained FGFR3 ectodomain and
  delivers a topoisomerase-I payload: regression in F3T3 bladder models and survival benefit
  in orthotopic F3T3 GBM PDX (AACR abstract 2634, 2023; DOI 10.1158/1538-7445.AM2023-2634).
  Mechanistically indifferent to dimerisation; the most practical fusion-dependent killing
  strategy with in vivo data.
- **A note that applies to all of the above.** None of these modalities is variant-specific by
  construction: an FGFR3-directed or TACC3-directed reagent engages whatever carries that domain.
  Only junction-directed reagents (neoantigen, or a bivalent binder keyed to the junction
  geometry) are variant-specific, which is another argument for the avidity design.
- **Chaperone interface.** The fusion binds HSP90/CDC37 ~4-fold more than wild-type FGFR3
  (Li et al., *Mol Ther* 2022; DOI 10.1016/j.ymthe.2022.02.009). Blocking the *interface*
  rather than the HSP90 ATP pocket would be more selective than ganetespib-class drugs, but
  no such clinical molecule exists.
- **Selective RNA depletion as the benchmark.** Parker Kerrigan et al. (PMID 33241214) demonstrated parent-sparing junction RNAi in cells; use this as the causal control. Separately, CRISPR-Cas13a against the fusion transcript is
  reported to suppress bladder cancer growth in vitro and in vivo (Wang et al. 2024;
  PMID 39717713) — the phenotype any new modality must match. Two cautions: this is
  abstract-level evidence whose junction specificity and collateral-RNA effects were not
  independently established in this pass; and the earlier 2021 GBM Cas13a paper
  (PMID 34274537) was **retracted in 2024** (PMID 38701794) and is excluded everywhere in
  this repository. Do not cite it, and do not describe RNA knockdown as a DNA knockout.

---

## 8. The rate-limiting problem is delivery, not design

Every construct in §5–6 is a genetically encoded intracellular protein. For a bone tumour
with lung metastases the realistic routes are:

| Route | Problem |
|---|---|
| mRNA–LNP | liver-tropic; bone and sarcoma transfection poor |
| AAV | limited bone/sarcoma tropism; immunogenicity on re-dosing |
| Ex vivo engineering | no established cell-therapy product for osteosarcoma |
| Intratumoral | feasible for a limb primary; useless for lung metastases |

This is the reason the same molecule is more realistically pursued as a **cell-penetrating
stapled peptide** (CC-only poison is short enough; Fletcher 2018) — with the usual
intracellular-delivery and protease-stability caveats.

---

## 9. Minimal validation protocol (≈6 weeks, tells you whether to continue)

**Question:** does disrupting the coiled coil kill fusion-dependent cells, and at what cost
to wild-type TACC3?

0. **Authenticate the models first.** Confirm the junction by RT-PCR/Sanger in every line
   before use. RT4 and RT112 are FGFR3–TACC3; **SW780 is FGFR3–BAIAP2L1** and cannot serve as
   an F3T3 positive control (errata E5). Verify against your own stocks, not against names in
   the literature.
1. **Dimerisation assay.** NanoBiT/BRET split-luciferase F3T3 pair in a fusion-dependent
   line. Establishes the assay window and confirms the fusion dimerises in cells.
2. **Genetic proof.** Doxycycline-inducible CC-only poison (TACC3 exons 13–16).
   Read pFGFR3/pFRS2/pERK, viability, and mitotic phenotype (spindle morphology,
   micronuclei, aneuploidy).
3. **Selectivity counter-screen.** Same assay against wild-type TACC3 homodimers, plus
   mitotic integrity in a non-fusion line. Most dimerisation programmes die here; find out
   cheaply.
4. **Orthogonal confirmation.** CC-deleted and disulfide-null F3T3 variants (Wang 2023
   defines the requirements) to prove the effect is on-target rather than generic.

**Four outcomes, all informative:**

| Result | Interpretation | Action |
|---|---|---|
| Assembly and fusion-associated signalling fall, then cells die | Candidate on-target mechanism | Require rescue and parent controls |
| Cells die but pERK unchanged | Non-MAPK signalling, spindle dysfunction or toxicity are possible | Measure proximal phospho-signals and WT spindle TACC3 |
| No effect | Inadequate engagement or no dependence in this model | Check engagement before stopping |
| Everything dies, including WT-TACC3 controls | Intrinsically toxic; no therapeutic window | Abandon the CC-directed chemistry |

**Go/no-go for chemistry:** require reproducible suppression with normal-parent functional sparing. Expressed bait is measured by intracellular abundance relative to the fusion; a nominal extracellular µM cutoff does not apply.

---

## 10. What this means for the osteosarcoma case

- **Bulk fusion RNA does not establish clonality, protein or dependence.** Seek junction-specific coverage in relapse material. Phospho stains are not fusion-specific; selective perturbation with rescue is more informative than a high or low baseline pERK.
- **Precedent for FGFR dependence in osteosarcoma exists but via a different alteration:**
  FGFR1 amplification as a BGJ398 sensitivity biomarker (Guagnano et al., *Cancer Discov*
  2012; DOI 10.1158/2159-8290.CD-12-0210). Yeung 2026 (PMID 42185943, Table 3) reports two RNA-confirmed F3T3 osteosarcomas, neither treated with an FGFR inhibitor. Zhan 2024 is preclinical immunology, not a prevalence or drug-response estimate; in paediatric
  sequencing cohorts, FGFR3::TACC3 accounted for 3 of 41 FGFR-altered tumours among 1,395
  cases (Lazo de la Vega et al., *JCO PO* 2022; PMID 36446043).
- **Clinical reality if a drug is pursued:** NCI-COG Pediatric MATCH arm B (NCT03210714,
  20 evaluable, 1 osteosarcoma, both responses in LGG with FGFR1 hotspot mutations; Chou
  et al., ASCO 2023 abstr 10007), NCI-MATCH (NCT02465060) and RAGNAR (NCT04083976) are all
  **active, not recruiting**. In RAGNAR's tumour-specific analysis the exploratory cohort
  ORR was 3.8% (2/53), and the paediatric cohort's distinctive adverse events were
  **epiphysiolysis and limb fracture** (Carranza et al., *JCO PO* 2026;
  DOI 10.1200/PO-25-01094) — material in a patient who may be skeletally immature or have
  had limb-salvage surgery.
- **Parallel research question:** is the junction naturally presented on tumour HLA? Neither clonality nor recognition is established. The best evidenced parent-sparing approach in cells is junction RNAi at another breakpoint.

---

## 11. Established vs hypothesis

| Statement | Status |
|---|---|
| TACC3 exons 13–16 (≥5 heptads) and a disulfide bond are required for F3T3 activity | **Established** (Wang 2023) |
| Membrane localisation and ERK output are required for transformation | **Established** (Nelson 2018) |
| Coiled coils are poorly druggable with small molecules; T-5224 discontinued | **Established** (Arora & Mason 2025) |
| TACC3-directed degradation kills F3T3 cells, sparing WT FGFR3 | **Established preclinically** (Shibata 2022; AACR B120) |
| Degraders spare wild-type TACC3 | **Not established — likely false** (shared warhead) |
| A CC-only construct is dominant-negative in F3T3 cells | **Hypothesis** — the central test in §9 |
| Kinase-dead F3T3 is dominant-negative here | **Hypothesis, likely weak** (trans-phosphorylation) |
| Bivalent avidity design achieves fusion selectivity | **Hypothesis** (design argument only) |
| Dimerisation blockade is resistance-proof to ATP-site mutations | **Inference** from mechanism; untested |
| F3T3 drives osteosarcoma | **Unestablished as a dependency** — pathology and preclinical CTL evidence, no case-specific functional proof |

---

## 12. Sources added for this memo

Resolved with identifiers in `data/sources/resolved.csv`:
Zhan 2024 (PMID 39306889) · Lazo de la Vega 2022 (PMID 36446043) · Chou 2023 (ASCO 10007,
DOI 10.1200/JCO.2023.41.16_suppl.10007) · Carranza 2026 (DOI 10.1200/PO-25-01094,
PMID 42456086) · Ohoka 2014 (DOI 10.1038/cddis.2014.471, PMID 25375378) · Fletcher 2018
(DOI 10.1039/C8SC02643B, PMID 30393526) · Arora & Mason 2025 (PMC12930490, PMID 41370672) ·
SITC 2025 abstract 939 (DOI 10.1136/jitc-2025-SITC2025.0939) · Brown 2023 (DOI
10.1038/s41388-023-02705-7, PMID 37130917) · Guo 2012 (PMC3600089, PMID 23240775).

Trial records added: `data/trials/NCT03210714.json`, `data/trials/NCT02465060.json` (both
ACTIVE_NOT_RECRUITING as of 2026-11-11).
