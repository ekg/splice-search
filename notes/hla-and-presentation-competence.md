# HLA type and presentation competence — the blocking prerequisite for any epitope work

**Written 2026-11-15.** Companion to [`vaccine-target-junction.md`](vaccine-target-junction.md).
Everything in that note is contingent on two unknowns: **which HLA alleles the patient carries**,
and **whether the tumour can still present anything**. Both are answerable quickly. Until they
are, no peptide should be synthesised and no TCR work should start.

---

## 1. HLA type — two routes

### Route A: clinical typing (fastest, definitive)

A standard clinical HLA type (PCR-SSP/SSO or NGS-based, 4-digit class I) from blood or any
germline material takes **days**. For a living patient this is a lab order, not a research
project, and it is the right first move. Check whether it was already done: a patient who went
through a fusion-guided therapy decision may already have it in the record.

### Route B: computational typing from existing sequencing

Solved problem, mature tools. What matters is *which sample* and *which input*.

| Tool | Input | Notes | Citation |
|---|---|---|---|
| **LOHHLA** (not a typer — see §3) | WGS + HLA type | HLA loss of heterozygosity | McGranahan et al., *Cell* 2017, PMID 29107330 |
| **OptiType** | WGS/WES/RNA | Fast, class I only, 4-digit | Szolek et al., *Bioinformatics* 2014, PMID 25143287 |
| **HLA\*LA** | WGS CRAM | Graph-based, accurate; best short-read option | Dilthey et al., *Bioinformatics* 2019, PMID 30942877 |
| **arcasHLA** | RNA-seq BAM/FASTQ | Convenient here (five bulk RNA timepoints); class I + II | tool paper not verified in this pass — no identifier given deliberately |
| **Polysolver** | WES/WGS | Class I, well-validated | tool paper not verified in this pass |
| **SpecHLA / HLA-HD** | short or long read | Higher accuracy incl. class II, slower | not verified in this pass |

**Two rules, both learned the hard way in this field:**

1. **Type from a normal/germline sample, not the tumour.** Tumour HLA LOH and allele-specific
   expression bias the calls; a tumour-only call can silently lose an allele.
2. **Run two tools and require concordance.** Four-digit disagreements happen; resolve them
   before designing peptides around them.

Depth: 30× WGS is ample for class I at 4-digit. RNA needs roughly ≥20M reads. Class II typing
from short reads is materially less reliable — treat it as indicative.

---

## 2. Why this gates everything

`scripts/junction_neoantigen_candidates.py` shows the dependency plainly. Of 39
junction-spanning 9–11mers, coarse anchor triage gives:

| Allele | full-motif candidates | Consequence |
|---|---|---|
| A\*02:01 | 3 / 39 | test `LLPPAPRGM` (P2 = L, PΩ = M) and other A2-compatible 9-mers first |
| A\*01:01 | 0 / 39 | minimal-epitope route effectively closed |
| A\*24:02 | 0 / 39 | as above |
| B\*07:02 | 0 / 39 | as above |

So the HLA result decides **which modality** is worth pursuing, not just which peptide:
A\*02:01 → minimal epitope is testable; anything else → long peptide (class I + II) or TCR
discovery against whichever allele is present.

---

## 3. Presentation competence — the "and so on"

HLA type says which peptides *could* be shown. These say whether the tumour still shows them.
All are computable from data already in the pipeline.

| Measurement | Source | Why it matters |
|---|---|---|
| **HLA LOH** (LOHHLA or ASCAT-based) | WGS + HLA type | If the tumour lost the haplotype presenting the peptide, the approach cannot work. **The single most important companion measurement.** Method: McGranahan 2017, PMID 29107330 |
| **B2M status** (SNV/indel/CN) | PURPLE/LINX | Classic escape; loss voids the approach |
| **HLA-A/B/C expression** | RNA (TPM) | Crude proxy for class I competence |
| **Antigen-processing machinery**: TAP1/2, PSMB8/9, **NLRC5** | RNA | NLRC5 is the class I transactivator; low NLRC5 predicts poor presentation independent of HLA type |
| **IFN-γ / antigen-presentation signature** | RNA | Distinguishes "cold but competent" from "cold and deaf to IFN" |
| **HLA-ABC and B2M protein** | IHC on the block | Direct, cheap, and the only protein-level check |

This converts "is there an epitope?" into "is there an epitope **and** a cell able to display it?"

---

## 4. Decision tree

```
HLA type known? ──no──> clinical typing (days) or two-tool genomic typing (normal sample)
      │yes
      ▼
HLA LOH or B2M loss? ──yes──> STOP the epitope route; document why
      │no
      ▼
Class I expression + APM (NLRC5, TAP, PSMB) intact? ──no──> deprioritise; consider NK-directed logic
      │yes
      ▼
A*02:01 present? ──yes──> synthesise lead 9-mers; binding assay; ELISPOT
      │no
      ▼
Long peptide (VFAHDLLPPAPRGMGSMHGANETPS) + class II, or TCR discovery on the patient's allele
```

---

## 5. Boundary on data access

Computational typing is routine on files the team already controls. It is **not** a licence to go
looking for this individual's records in public sources: even where data are public, a minor's
genomic record should be handled under the family's and the IRB's terms, and re-identification is
their decision, not an analyst's. If the data sit in a controlled-access commons, pulling them is
the data custodian's call; once the files are in hand, everything above is mechanical.

---

## 6. What to ask for, in one line each

1. Clinical HLA type, or a germline CRAM suitable for typing.
2. Whether the tumour has HLA LOH (needs HLA type first) and B2M status from the existing WGS.
3. HLA-ABC and B2M IHC on the diagnostic or relapse block.
4. RNA-based APM signature (NLRC5, TAP1/2, PSMB8/9) from the existing five timepoints.
