# Errata and verification record

The report was recorded **verbatim** from the pi session log
(`data/raw/session-provenance.json` → `report_message_index` 111, 44,015 chars,
session `01a1cb70-7479-7460-8a11-5c16d3ce355d`). It was deliberately **not edited**
during commit: the point of an archive is that what was delivered stays delivered.
Corrections accumulate here instead.

Two of the corrections below (E5, E6) were contributed by the separate evidence pass in
[`vision_evidence.md`](vision_evidence.md) and re-verified here against the primary paper
before recording.

## Citation identifier errors

| # | Where in report | As delivered | Correct record | How confirmed |
|---|---|---|---|---|
| E1 | §4.2 and reference key, Facchinetti 2023 | `10.1158/2159-8290.CD-23-0727` | **`10.1158/2159-8290.CD-22-1441`**, PMID 37377403 | Europe PMC DOI resolution; the record's *Comment in* is `CD-23-0728`, the likely contaminant |
| E2 | §3A, Starrett 2026 (dabogratinib) | `10.1158/1535-7163.MCT-25-0783` | **`10.1158/1535-7163.MCT-25-0652`**, PMID 41084837, *Mol Cancer Ther* 2026;25:408–415 | PubMed title search → esummary |
| E3 | §3A, Acquaviva 2014 (ganetespib) | `10.1158/1541-7786.MCR-13-0609` | **`10.1158/1541-7786.MCR-14-0004`**, PMID 24784839, *Mol Cancer Res* 2014;12:1042–1054 | PubMed title search → esummary |
| E4 | §2.1, ctDNA detection of FGFR3 fusions | `10.1016/j.annonc.2024.12.001` (and a second variant `…2024.11.006`) | **`10.1016/j.annonc.2024.11.017`**, *Ann Oncol* 2025 | Crossref bibliographic query |

## Substantive errors

| # | Where in report | As delivered | Correct position | How confirmed |
|---|---|---|---|---|
| E5 | §3A (Weickhardt row), §4.1 table, §6 Stage 0 model list | "RT112 and SW780 (**both F3T3**)"; "≥2 endogenous F3T3 UC lines (RT112, RT4, **SW780**)" | **SW780 is not an F3T3 model.** It carries **FGFR3–BAIAP2L1** t(4;7). Only RT4 and RT112 are FGFR3–TACC3 among those lines. SW780 remains useful only as an *alternative-fusion comparator* — and note it dimerises through a different domain (IRSp53/MIM actin-binding), so it is not even a mechanism-matched comparator for a dimerisation programme | Primary text, Williams et al., *Hum Mol Genet* 2013 (PMC3554204): section "Identification of a FGFR3-BAIAP2L1 fusion protein" concerns SW780; the paper also states TACC3 fusions retain the TACC microtubule-binding domain while BAIAP2L1 retains the IMD domain |
| E6 | Reference key, first citation | "Williams et al., **Oncogene 2012**; PMC3554204" | **Williams SV, Hurst CD, Knowles MA. *Hum Mol Genet* 2013;22(4):795–803**, DOI `10.1093/hmg/dds486`, PMID 23175443 (published online 2012) | Europe PMC record for PMC3554204; DOI resolution |

**Consequence of E5.** Any experiment that treated SW780 as a fusion-specific positive
control was testing a different fusion with a different dimerisation mechanism. The
model-authentication requirement in the design memo (§9) exists partly because of this.

## Architecture corrections (E7, E8)

| # | Where | As delivered | Correct position |
|---|---|---|---|
| E7 | §2.3 of the archived report ("the C-terminal ~45 residues are replaced") | Presented as a property of FGFR3–TACC3 generally | True of the **canonical** variant only. Junction position and retained FGFR3 tail are variant-specific: a collaborator case (CDC_001, unpublished) is FGFR3 **1–798** + RGMG + TACC3 **583–838**, retaining the disordered tail (765–798) and losing only 8 residues. See [`fusion-variant-architecture.md`](fusion-variant-architecture.md) |
| E8 | My own statement in discussion (2026-11-14) that the canonical fusion loses the PLCγ-docking site | Wrong | Canonical FGFR3 1–760 **retains Y760**; UniProt annotates Y647, Y648, Y724 and Y760 as phosphotyrosines on an 806 aa protein with the kinase domain ending at 761. The variant difference is the **disordered tail 765–798**, not the PLCγ site. Also: **Y770 is not an annotated phosphotyrosine** — it appears in the case's structure render as a hypothesis |

**Superseded conclusion, recorded so it is not propagated:** a reconstruction of CDC_001 from
Illumina WGS breakpoints yields an out-of-frame product (FGFR3 truncated at exon 17, no TACC3).
Use the observed coding boundaries including a **9 nt untemplated insertion**: the collaborator
reports one join in 406/464 junction-spanning FLNC reads and an in-frame translated ORF with
split junction codons. The insertion **alone** cannot change reading phase (9 is divisible by 3). Any statement that this
rearrangement is "out of frame" or "not a classical FGFR3::TACC3 chimera" is **superseded**.

## Targeting corrections (2026-11-23; includes later working notes and discussion)

| # | Previous claim | Correction and effect on decisions |
|---|---|---|
| E9 | RGMG is absent from the germline and eliminates central tolerance; non-A2 closes the minimal-epitope route. | **Wrong.** The motif occurs in 195 records (65 gene IDs) in GENCODE v37. None of the 50 full overlapping 8–11-aa windows matches that reference exactly; this is not a TCR safety test. There are 39 windows for **9–11** aa, not 8–11; `LLPPAPRGM` is a 9-mer. Test actual alleles and natural presentation. Neither an anchor miss nor the presence of a putative long antigen selects the modality. |
| E10 | Any HLA LOH or B2M alteration kills the immune route; general FGFR3/TACC3 expression, a phospho stain or FLNC support establishes coverage or clonality. | LOH is allele- and cell-specific; loss of functional B2M principally threatens classical class I in affected cells. RNA-expression fractions require a **junction-specific** measurement in malignant cells. Kinase activity, fusion protein, dependence and presentation are separate measurements. Short-read non-detection is not proof of absence. |
| E11 | One preclinical CTL paper is the only osteosarcoma evidence. | [Yeung 2026, Table 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC13239132/) reports **two** RNA-confirmed F3T3 osteosarcomas, none treated with an FGFR inhibitor. Selected cohort, no prevalence denominator or response estimate. |
| E12 | A coiled-coil-only heterodimer must be inactive, and a kinase-dead one active; sequestration implies inhibition; extracranial location eliminates exposure issues. | Hypotheses, not established mechanisms. [Sarkar 2017](https://pubmed.ncbi.nlm.nih.gov/28855393/) gives positive evidence for *harmful* sequestration of WT TACC3. Measure assembly, fusion-associated signalling, spindle WT TACC3 and normal-cell effects. Extracranial delivery remains unproven. |
| E13 | Cas13 is the main RNA precedent; clinical UC evidence cannot be broken out by variant. | [Parker Kerrigan 2020](https://pubmed.ncbi.nlm.nih.gov/33241214/) directly tested junction RNAi with parental protein controls. UC BLC2001 has an independently reviewed **2/18 FGFR3-fusion** response count and a **different** CDx bridging subset with investigator-reviewed V1/V3 counts. See the [decision memo](fusion-targeting-decision.md); do not pool or transfer to osteosarcoma. |

## Retracted work in this area (excluded)

**Wu et al., "Precise editing of FGFR3-TACC3 fusion genes with CRISPR-Cas13a in
glioblastoma", *Mol Ther* 2021;29(11):3305–3318 (PMID 34274537) was retracted in 2024**
(notice PMID 38701794, DOI `10.1016/j.ymthe.2024.04.032`; PMC8571169 carries the retraction
marker). It is **excluded** as efficacy or specificity evidence anywhere in this repository.

It was never cited in the report or the design memo — the Cas13a study used here is the
separate 2024 bladder paper (PMID 39717713, DOI `10.2147/OTT.S492659`). It is nevertheless
carried in the registry as `wu2021retracted` with grade `EXCLUDED`, so that
`scripts/fetch_sources.py` demonstrates the retraction flag working
(`notices: Retraction in:38701794`) rather than merely asserting that the check runs.

## Retraction check, current state

`scripts/fetch_sources.py` extracts `commentCorrectionList` and `isRetracted` from every
Europe PMC record. As of 2026-11-11, across 64 registry rows: **no retraction or
expression-of-concern flag on any cited source.** Flags observed are *Comment in*
(editorial commentary) ×8, *Preprint in* ×2, one *Erratum* (the pemigatinib case report,
PMID 38978962), and the deliberate `wu2021retracted` row above.

## Things I could not verify (and therefore softened)

| Claim area | Status | Consequence |
|---|---|---|
| Unbound brain `Kp,uu` for any FGFR inhibitor | No primary value located | CNS penetration is inference from clinical outcomes only |
| `Kp` values in secondary reviews (e.g. infigratinib brain:plasma ≈0.68) | Review text only; original not retrieved | Excluded rather than cited second-hand |
| BLC2001 fusion-subgroup response (4/11) | Legacy secondary estimate | Superseded for decision-making by the explicitly labelled populations in E13. |
| KHS101 target identity | KHS101 binds TACC3 at ~1 µM and destabilises it indirectly; Polson 2018 associates KHS101 activity with HSPD1/metabolism | Design memo describes the warhead as "a TACC3 ligand" without claiming exclusive target engagement |
| Fusion variant–response relationship in patients | Small descriptive V1/V3 subgroup counts exist in UC; no validated predictor for the case junction | E13; do not extrapolate response from deletion mapping or extrapolate between lineages |
