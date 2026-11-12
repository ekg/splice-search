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
| BLC2001 fusion-subgroup response (4/11) | Secondary literature, not the primary NEJM paper or supplement | Labelled "[B, secondary source]" and paired with the contradicting series |
| KHS101 target identity | KHS101 binds TACC3 at ~1 µM and destabilises it indirectly; Polson 2018 associates KHS101 activity with HSPD1/metabolism | Design memo describes the warhead as "a TACC3 ligand" without claiming exclusive target engagement |
| Fusion variant–response relationship in patients | No stratified clinical data exist | Stated as a gap, not extrapolated from deletion mapping |
