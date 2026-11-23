# Research vision for selective FGFR3–TACC3 fusion inhibition

**Updated 11 November 2026. Research programme, not patient treatment advice.**

## The goal

Develop and validate ways to **disable the FGFR3–TACC3 fusion itself**, ideally while
preserving normal FGFR3 and TACC3 function. The inhibitor survey is the starting
evidence base and source of benchmark compounds. The intended outcome is a causal,
experimentally supported strategy for fusion inhibition, followed by a credible
route to a useful intervention.

The central research question is whether the fusion creates a vulnerability beyond
the FGFR3 ATP-binding site: its new RNA or protein junction, TACC3-dependent assembly,
altered protein conformation, or dependence on protein stability and cellular
location. These possibilities should compete on evidence. A novel modality is not
automatically better than a kinase inhibitor.

**Near-term priority:** establish fusion dependence with selective genetic controls,
benchmark kinase inhibition, and test whether removing the fusion produces an
advantage over inhibiting its kinase. In parallel, investigate whether the junction
or assembly interface offers a genuinely fusion-selective recognition mechanism.
Do not begin by assuming that a druggable pocket exists at the junction.

The [original survey](reports/2026-11-11_FGFR3-TACC3_candidate-inhibitors.md) remains
an archival research record. The [vision evidence notes](notes/vision_evidence.md)
identify sources, access limits, and important qualifications to that survey.
All experiments below are **proposed**, not performed in this repository.

## What success means

Keep four claims separate:

1. **Fusion inhibition:** reduces the activity, abundance, or production of F3T3.
2. **FGFR3 isoform selectivity:** prefers FGFR3 over other FGFR family members.
   This does not establish preference for F3T3 over normal FGFR3.
3. **Molecular fusion selectivity:** preferentially engages or removes F3T3 while
   sparing both unfused parent proteins in a controlled comparison.
4. **Selective tumour dependence:** preferentially impairs fusion-dependent cells.
   This can yield a useful window without molecular fusion selectivity, but must not
   be presented as evidence of fusion-specific binding.

The programme should seek durable suppression, a normal-cell safety window, and
activity in relevant tissue. Molecular specificity is a desirable route to that
goal, not a substitute for measuring those outcomes. Conversely, a clean biochemical
binding preference is not enough if delivery or tumour dependence is absent.

## What the evidence supports

| Observation | Evidence and limit | Consequence for this programme |
|---|---|---|
| F3T3 can be an oncogenic kinase driver | The discovery study demonstrated transformation and kinase-dependent phenotypes in preclinical systems. [Singh 2012](https://pmc.ncbi.nlm.nih.gov/articles/PMC3677224/) | Kinase inhibition is a required positive comparator, not an obsolete approach. |
| TACC3 sequence contributes to activation | Deletion mapping supported a requirement for five exon-13 heptads plus exons 14–16 in the tested constructs, with effects on stability and maturation. [Wang 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC9924825/) | Assembly is a justified target hypothesis. Deletion phenotypes do not prove a druggable interface or generalise to every variant. |
| Protein context matters | Secretory-pathway entry or membrane localisation was important for transformation in the tested models. [Nelson 2018](https://pubmed.ncbi.nlm.nih.gov/30344944/) | Assays of an isolated kinase or short junction peptide cannot establish activity against the native fusion. |
| Direct fusion depletion has a chemical precedent | SNIPER(TACC3)-11 reduced F3T3 and inhibited growth of fusion-positive cells; the study implicated cIAP1. [Shibata 2022](https://pubmed.ncbi.nlm.nih.gov/35085722/) | Degradation merits a near-term mechanistic test. It does not establish sparing of normal TACC3 or a therapeutic window. |
| Proteostasis is a vulnerability | HSP90–CDC37 supports F3T3 stability. [Li 2022](https://pubmed.ncbi.nlm.nih.gov/35151844/) | Chaperone inhibition is a useful comparison but acts on many clients, so it is not a fusion-specific mechanism. |
| Junction RNAi can spare both parents in cells | [Parker Kerrigan 2020](https://pubmed.ncbi.nlm.nih.gov/33241214/): different RNA join, 7/10 reagents depleted the fusion; parent sparing shown for the lead in cells. | Strong direct comparator; case-specific sequence, rescue and tissue delivery still needed. See the [2026-11-23 decision memo](notes/fusion-targeting-decision.md). |
| Cas13 RNA suppression has preliminary evidence | A 2024 bladder study reported Cas13a-associated suppression in RT4/RT112 and tumour models. [Wang 2024](https://pubmed.ncbi.nlm.nih.gov/39717713/) | Treat as supporting preclinical evidence, not a validated specificity standard. Use orthogonal depletion and rescue. |

Two evidence cautions are essential. The **2021 GBM Cas13a paper was retracted**;
exclude its results from the rationale ([retraction notice](https://pubmed.ncbi.nlm.nih.gov/38701794/)).
It is not the separate 2024 bladder study above. Also, recent KHS-C4/C4 degradation
claims remain **conference-abstract evidence**, not a replicated demonstration of
clinical usefulness or normal-parent sparing. Details are in the evidence notes.

## Routes to test

### Junction-directed RNA suppression

**Hypothesis:** an RNA reagent spanning an expressed fusion junction can distinguish
the chimera from either normal transcript. This is the clearest sequence-based
specificity hypothesis and a strong starting point for causal controls.

The limitations are variant coverage, RNA accessibility, off-target effects,
intracellular delivery and, for glioma, distribution through infiltrative brain
tumour. A reagent for one junction is not a universal F3T3 intervention. RNAi or an
antisense approach can establish dependency without claiming that delivery is solved.
Cas13 must be evaluated for collateral RNA damage; fusion-triggered general RNA
toxicity and loss of fusion function are different mechanisms.

**Discriminating result:** independently targeted reagents lower fusion RNA and
protein without lowering normal FGFR3/TACC3, and a reagent-resistant fusion restores
the relevant phenotype. Failure of rescue requires checking expression, localisation,
and the rescue sequence before concluding that the fusion is dispensable.

### Fusion protein degradation

**Hypothesis:** removing F3T3 may eliminate functions or protein pools that remain
after kinase inhibition, or extend suppression beyond the exposure interval.
Neither advantage is established merely by observing a lower protein band.

TACC3-directed degraders have the strongest direct chemical precedent among the
non-ATP-site routes considered here. A ligand binding normal TACC3 might still show
fusion-biased degradation through ternary-complex geometry or localisation, but that
is a hypothesis requiring measurement. A future junction-specific binder could offer
a different recognition route; its existence and intracellular delivery are unresolved.

**Discriminating result:** fusion loss precedes pathway suppression and cell death;
the effect depends on the proposed degradation machinery; suitable inactive controls
lose activity; and depletion has an advantage over matched kinase inhibition.
Measure normal TACC3, normal FGFR3, and proteome-wide effects, not just F3T3.
Where feasible, use a functional degradation-resistant fusion rescue and a
non-degrading control that retains target binding. Showing that degradation occurs
is not sufficient to show that fusion removal, rather than normal TACC3 depletion
or IAP-related effects, causes the phenotype.

For KHS-derived chemistry, include controls for the parent ligand's other biology:
KHS101 has published HSPD1-associated activity in glioblastoma
([Polson 2018](https://pubmed.ncbi.nlm.nih.gov/30111643/)). This does not prove every
derivative has that mechanism, but it prevents assigning all cytotoxicity to F3T3 loss.

### Coiled-coil and assembly disruption

**Hypothesis:** interrupting the TACC3-dependent assembly required for productive
signalling can inhibit F3T3 without competing at the ATP site.

This has a stronger functional rationale than an assumed junction pocket, but a
difficult specificity problem: the retained TACC3 sequence is also present in the
normal protein. Peptides, intracellular binders, or small molecules would need to
recognise a fusion-specific assembly state or demonstrate a usable functional window.
Drug accessibility and preservation of normal spindle functions are major constraints.

**Discriminating result:** a perturbation changes assembly and early signalling at
matched fusion abundance, folding, and localisation. Testing whether an orthogonal
oligomerisation mechanism restores activity can help separate loss of assembly from
generic destabilisation, although a failed rescue is not conclusive because geometry
may differ. A deletion that simply destroys the protein is not proof of an
assembly-selective mechanism.

### Protein junction recognition and fusion-specific conformation

**Hypothesis:** the novel junction, or an adjacent conformation produced by domain
juxtaposition, supplies a binding surface absent from both normal parents.

This is attractive for molecular specificity but presently a higher-risk discovery
route. A unique amino-acid sequence need not form a stable, accessible pocket.
The junction is on the intracellular portion of the usual fusion architecture, so
an ordinary extracellular antibody does not solve access. Intracellular binders and
their delivery are a separate development problem. Junction diversity also limits
coverage.

**Discriminating result:** binding to the intact fusion in cells, appropriate
counterselection against both parent proteins, a mapped interaction, and loss of
binding after a local change that preserves fusion function. Binding to an isolated
peptide, a predicted structure, or a docking score alone does not pass this gate.
Structure prediction can prioritise experiments, not validate druggability.

### Trafficking and downstream dependencies

The fusion's cellular context may expose useful vulnerabilities, but inhibiting
general secretory pathways, chaperones, mitosis, or downstream signalling is unlikely
to be intrinsically fusion-specific. Keep these as mechanism controls or combination
routes, promoted only when dependency and a safety window are demonstrated.

A junction-derived immune target is a separate exploratory programme: peptide
presentation, HLA restriction, specificity and safety must be demonstrated. It would
target fusion-bearing cells rather than directly inhibit the fusion protein. It is
not assumed to follow from identifying a novel junction sequence.

## The first experimental programme

### Establish the actual target in each model

Record the expressed RNA junction, transcript accessions, translated sequence,
retained domains, abundance, localisation, lineage and co-alterations. Exon numbers
alone are insufficient because transcript conventions differ. Use endogenous
fusion-positive models where available, ideally multiple variants in both urothelial
and glioma contexts. Engineered systems complement these models; they do not replace
them.

RT4 and RT112 are candidate endogenous urothelial models, subject to stock-specific
authentication and junction confirmation. **SW780 is an FGFR3–BAIAP2L1 comparator,
not an F3T3 model** ([Williams 2013](https://pmc.ncbi.nlm.nih.gov/articles/PMC3554204/)).
The original survey's model list should be read with this correction.

The comparison panel should include fusion-negative lineage-matched cells, normal
relevant cells, normal FGFR3 plus normal TACC3 expressed separately, an alternative
FGFR3 driver, and a kinase-inactive fusion control. Match expression where possible
and document the remaining mismatch. Acute depletion is important because a viable
fusion-knockout clone may select for compensating changes.

### Establish dependence before ranking mechanisms

Use at least two independently targeted junction-directed perturbations where
sequence permits, with an orthogonal suppression method and a resistant-fusion
rescue. Confirm normal-parent sparing at RNA and protein levels. Measure early
pathway output and later death or regrowth separately. For Cas13, include measures
that distinguish target loss from broad RNA damage and nuclease-related toxicity.

If suppression changes growth without a persuasive rescue, retain uncertainty about
causality. If robust, selective depletion has little effect in an endogenous model,
investigate whether that tumour remains fusion-dependent before optimising a drug
against the fusion.

### Compare inhibition and removal fairly

Compare a well-characterised reversible FGFR inhibitor, a mechanistically distinct
kinase inhibitor, selective RNA suppression, and a validated degrader when accessible.
Use the survey to choose tools, but verify identities, purity, availability and
assay-specific activity before committing resources.

Readouts should include:

- Fusion RNA and protein, both normal parent proteins, and direct engagement or
  degradation evidence appropriate to the modality.
- Early fusion phosphorylation and pathway output such as ERK, measured before
  substantial cell death; distinguish fusion from normal FGFR3 in antibody readouts.
- Apoptosis, growth and clonogenic regrowth after withdrawal, with sufficient follow-up
  to separate delayed proliferation from loss of reproductive survival.
- Localisation, protein maturation and assembly where needed to test the proposed
  mechanism; broad off-target and normal-cell effects for promising leads.

Match the depth and duration of pathway suppression and relevant exposure when
claiming degradation outperforms inhibition. Otherwise a difference can reflect
pharmacokinetics rather than an additional fusion function. Record free versus total
exposure and assay conditions. Human exposure is a useful constraint for repurposed
drugs, not a pre-existing value for new chemistry.

Matched ERK suppression alone does not establish an advantage from non-kinase fusion
functions: verify sustained fusion kinase inhibition and multiple relevant outputs.
If that hypothesis remains, a degradation-resistant, kinase-inactive fusion rescue
could test it, with expression/localisation controls and cautious interpretation of
a failed rescue.

### Pursue structural specificity only with a functional assay

Use exact model sequences to map candidate junctions, assembly regions and accessible
surfaces. Compare variants and the separate parents. Couple binding or structural
work to the qualified cellular assay above, so a hit must explain a biological
effect. Keep junction recognition and coiled-coil disruption as parallel hypotheses;
do not make every route depend on an unvalidated structural prediction.

## Decisions that advance or stop a route

| Gate | Advance when | Stop or re-scope when |
|---|---|---|
| Causal dependence | Selective suppression and a valid rescue connect the fusion to the phenotype in more than one relevant model | Effects track general toxicity, expression artefacts or collateral damage |
| Mechanism | Direct engagement, suppression or degradation precedes downstream effects and is supported by mechanism-specific controls | Only endpoint viability or a docking prediction supports the claim |
| Selectivity | Fusion-versus-parent comparisons and normal-cell controls show a reproducible window | Normal TACC3, normal FGFR3 or unrelated essential processes are affected at the same useful exposure without a compensating safety window |
| Durability | Suppression or loss of regrowth persists under a fair exposure comparison | Apparent superiority disappears when exposure and pathway inhibition are matched |
| Coverage | Activity is reproduced across defined variants and relevant endogenous models | Activity is restricted to one variant or engineered system; retain that narrower claim |
| Translation | Achievable exposure, target modulation and tolerability coincide in relevant tissue | Toxicity or inadequate delivery prevents target suppression; improve delivery or change the indication |

Before a screen, specify effect sizes, assay precision, replication, and go/no-go
criteria for that experiment. Report dose/time-response data and uncertainty rather
than treating an arbitrary fold-selectivity cutoff as an established standard.
Molecular selectivity, cell-killing selectivity and exposure margins must be reported
separately because they measure different things.

For glioma, an extracranial result is not sufficient. Require relevant unbound brain
or tumour exposure and spatially appropriate target modulation, including the
infiltrative compartment where feasible. Total brain concentration or CSF alone
does not establish adequate tumour exposure. RNA and intracellular-binder routes
also need distribution and intracellular delivery evidence.

Resistance remains possible with every modality. A non-ATP-site approach might
retain activity against some kinase-inhibitor resistance variants, but that requires
testing. E3 machinery changes, recognition-site changes, altered trafficking or
fusion-independent signalling are candidate escape routes to investigate, not
established F3T3 resistance mechanisms for an untested intervention.

## Concrete next deliverables

1. **A model and variant register:** exact sequences and provenance, authentication,
   endogenous versus engineered status, available normal-parent controls, and access
   gaps. Do not order reagents until sequence identity is resolved.
2. **A causal benchmark dataset:** orthogonal fusion suppression and rescue alongside
   kinase-inhibitor controls, with normal-parent and normal-cell measurements.
3. **A degradation feasibility result:** reproduce fusion depletion with suitable
   mechanism controls and determine whether it adds anything to matched inhibition.
4. **A structural feasibility decision:** determine whether an accessible junction or
   fusion-specific assembly state warrants a binder or chemistry programme.
5. **An updated research decision:** select the best-supported modality, define its
   variant and tissue scope, or conclude that conventional kinase inhibition remains
   the strongest route while the specificity hypotheses are unresolved.

The first milestone is not a larger list of inhibitors. It is a defensible answer to
**which feature of the fusion can be perturbed selectively, whether the tumour still
depends on that feature, and whether that perturbation offers an advantage worth
developing**.
