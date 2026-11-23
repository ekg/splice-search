# Fusion variant architecture — and the CDC_001 tail-retained variant

**Written 2026-11-15.** This note corrects a simplification that runs through the archived
report and the design memo: that FGFR3–TACC3 is one architecture. It is at least two, and the
difference is functional.

**Provenance.** The case-specific architecture below is **unpublished internal data** from the
collaborator repository `github.com/ivazquez/cdc_001` (commit `6d07e24`), reported by the
analyst who generated it. Structural boundaries are from UniProt (P22607 FGFR3, Q9Y6A5 TACC3).
Nothing here is a published clinical result, and the case is referred to only as CDC_001.

---

## 1. The two reference points

| | Canonical / literature | CDC_001 (this case) |
|---|---|---|
| Protein | FGFR3 1–760 + TACC3 648–838 | **FGFR3 1–798 + RGMG + TACC3 583–838** |
| FGFR3 contribution | through the last kinase-domain residue; **disordered C-terminal tail lost** (761–806) | kinase domain intact **plus disordered tail to 798**; loses only 799–806 (8 aa) |
| TACC3 contribution | starts 11 aa into the coiled coil | starts **54 aa before** the coiled coil; includes 65 extra N-terminal residues (583–647) |
| How established | RT112 reference fusion; literature | PacBio IsoSeq: 464 FLNC reads span the junction, **406 agree on the same junction**; 9 nt untemplated insertion, no microhomology either side |

**Structural facts (UniProt):**
FGFR3 is 806 aa; kinase domain 472–761; disordered region 765–806; annotated phosphotyrosines
**Y647, Y648 (activation loop), Y724, Y760**. TACC3 is 838 aa; **coiled coil 637–837**.

**Consequence of those numbers — and a correction to what I said earlier.**
Because the canonical fusion keeps residues 1–760, it **retains Y760**. The PLCγ-docking
tyrosine is therefore *not* the difference between the variants. The difference is the
**disordered C-terminal tail (765–798)**: present in CDC_001, absent in canonical. Also note
that **Y770 is not an annotated phosphotyrosine** in UniProt; it appears in the case's structure
render as a tyrosine "of interest," which is a hypothesis, not an annotation.

---

## 2. Why the genomic reconstruction disagreed — and which answer wins

Reconstructing the ORF from Illumina WGS breakpoints produces an **out-of-frame** product
(FGFR3 truncated at exon 17, no TACC3 added). That is an artefact of the method: the observed nucleotide boundaries and intervening bases must be translated together.
The insertion is 9 nt; adding or dropping a multiple of three cannot by itself shift reading
phase. The breakpoint-only inference does not supersede the observed ORF.

**The long-read answer wins**, for three reasons: the insertion is directly observed rather than
inferred; there is no microhomology to make the boundary ambiguous; and 406/464 reads agree on a
single junction. Anyone reconstructing from PURPLE/LINX blocks will reproduce the wrong protein.

**Corollary for the record:** the short-read conclusion in the case repository
(`notebooks/02`: "does not make an in-frame FGFR3-TACC3 protein") is **superseded**. It should
never be cited as evidence that this rearrangement is out of frame. Recorded in
[`errata.md`](errata.md) so it is not propagated.

---

## 3. What the architecture predicts — and what it does not

| Feature | Prediction | Status |
|---|---|---|
| Coiled coil retained (637–837 present in both variants) | Constitutive, ligand-independent dimerisation; **all dimerisation-directed reasoning in the design memo applies** | High confidence — domain retention is unambiguous |
| Extra TACC3 583–647 | N-terminal to the minimal region (exon 11 = codon 648; exons 11–12 dispensable per Wang 2023), so predicted **dispensable for transformation** but potentially affecting stability/maturation | Hypothesis — test by comparing protein levels, not just phenotype |
| Disordered FGFR3 tail 765–798 retained | Changes the docking/regulation surface relative to canonical; may alter signalling balance and turnover | **Unknown direction.** This is the single most interesting question the comparator panel answers |
| Kinase domain intact, activation-loop Y647/Y648 present | Kinase-competent; autophosphorylation expected | High confidence structurally; **not yet demonstrated in this tumour** |
| Junction segment RGMG | Novel arrangement with flanking FGFR3/TACC3 | RGMG itself occurs in normal proteins. A flanked segment might bind an intracellular recogniser or yield a presented peptide; neither follows from sequence length. See [reference audit](fusion-targeting-decision.md). |

**What it does not settle:** whether the fusion is expressed as protein in this tumour, whether
it is clonal, and whether the tumour depends on it. Domain retention says what the protein
*could* do, not what this tumour *uses*.

---

## 4. The comparator panel (case repository) as a template

The case repository builds four ORFs — this is the right design and our programme should adopt it:

| Construct | Purpose |
|---|---|
| `observed` | 1–798 + RGMG + TACC3 583–838 |
| `tail_truncated_matched` | same TACC3 segment (583–838), FGFR3 truncated at exon 17 → **isolates the disordered tail** while holding the partner constant |
| `common_patient_junction` | FGFR3 ends at 758 in the script; TACC3 starts at 648. Not the 1–760/648–838 literature reference above |
| `wildtype_5prime` | unrearranged FGFR3 → baseline |

**Missing members we would add before drawing mechanistic conclusions:** kinase-dead
(**K508M**), coiled-coil-deleted, and a fusion-negative isogenic control in the same parental
line. Without those, "the observed construct transforms and the comparator does not" cannot be
separated from expression-level or transfection artefacts.

---

## 5. What this changes in our documents

1. **Design memo §1** — the interface table is assembled from the canonical variant. Add: the
   junction sequence and the retained-tail extent are **variant-specific**, so junction-directed
   reagents and tail-dependent signalling arguments must be built per variant.
2. **Roadmap gating experiment** — pERK alone is the wrong primary readout. If the tail alters
   downstream wiring, an active kinase can produce a weak ERK signal. Use **pFGFR3
   (Y647/Y648) and pFRS2** as the kinase-activity readouts, with pERK and pPLCγ1 as wiring
   readouts.
3. **Errata E7/E8** — the archived report describes the canonical architecture only; the
   variants differ, and one earlier statement of mine (that canonical F3T3 loses the PLCγ site)
   was wrong.

---

## 6. Open questions this exposes

1. **Clonality.** The case's short-read analysis did not detect the fusion at diagnosis and
   found stronger evidence at relapse. Per-sample FLNC counts and assay sensitivity can
   constrain, not necessarily resolve, timing and cellular prevalence. Copy-number-adjusted
   cancer-cell fraction at WGD ploidy is the cheap companion measurement.
2. **Wiring.** The case's bulk ERK signatures do not track the fusion (T1, without short-read detection, had
   the highest output; T3, strongest fusion, the lowest on Hallmark KRAS-UP), and the case
   notebook correctly calls these descriptive. If true, it argues against MAPK being the fusion's
   main output here — which makes the tail-retained architecture more interesting, not less.
3. **Dependence.** Nothing in the case repository tests whether removing the fusion impairs the
   cells. That remains the gating experiment.

---

## 7. Sources

- UniProt P22607 (FGFR3, 806 aa; kinase 472–761; disordered 765–806; pY 647/648/724/760) —
  `https://rest.uniprot.org/uniprotkb/P22607.json`
- UniProt Q9Y6A5 (TACC3, 838 aa; coiled coil 637–837) —
  `https://rest.uniprot.org/uniprotkb/Q9Y6A5.json`
- Wang et al. 2023, coiled-coil requirements (PMID 36780330, DOI 10.18632/oncotarget.28359)
- Case repository `github.com/ivazquez/cdc_001` @ `6d07e24`: `scripts/build_fusion_constructs.py`,
  `scripts/render_fgfr3_structure.py`, `notebooks/02_mapk_signature_across_timepoints.ipynb`,
  `references/rna_timepoints.tsv` — **unpublished internal data**
