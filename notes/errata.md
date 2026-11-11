# Errata and verification record

The report was recorded **verbatim** from the pi session log
(`data/raw/session-provenance.json` → `report_message_index` 111, 44,015 chars,
session `01a1cb70-7479-7460-8a11-5c16d3ce355d`). It was deliberately **not edited**
during commit: the point of an archive is that what was delivered stays delivered.

Three citation identifiers in the delivered text are wrong. They are listed here so
the report can be read correctly without rewriting it. Everything else in
`data/sources/resolved.csv` resolves to a live record except the URL-only items and
the note below.

| # | Where in report | As delivered (wrong) | Correct record | How confirmed |
|---|---|---|---|---|
| 1 | §4.2 and reference key, Facchinetti 2023 | `10.1158/2159-8290.CD-23-0727` | **`10.1158/2159-8290.CD-22-1441`**, PMID 37377403 | Europe PMC DOI resolution; the PubMed record also lists a *Comment in* `CD-23-0728`, which is likely what contaminated the DOI |
| 2 | §3A, Starrett 2026 (dabogratinib) | `10.1158/1535-7163.MCT-25-0783` | **`10.1158/1535-7163.MCT-25-0652`**, PMID 41084837, *Mol Cancer Ther* 2026;25:408–415 | PubMed title search → esummary |
| 3 | §3A, Acquaviva 2014 (ganetespib) | `10.1158/1541-7786.MCR-13-0609` | **`10.1158/1541-7786.MCR-14-0004`**, PMID 24784839, *Mol Cancer Res* 2014;12:1042–1054 | PubMed title search → esummary |
| 4 | §2.1, ctDNA sensitivity of FGFR3 fusion detection | `10.1016/j.annonc.2024.12.001` (and a second variant `…2024.11.006`) | **`10.1016/j.annonc.2024.11.017`**, *Ann Oncol* 2025, "Genomic correlates of response and resistance to the irreversible FGFR1-4 inhibitor futibatinib…" | Crossref bibliographic query |

**Not an error, recorded for completeness.**
- The pemigatinib case report (Liu 2024) carries an **Erratum** (PMID 38978962, DOI `10.1093/noajnl/vdae116`). Europe PMC flags it automatically; it appears in `resolved.csv` under `notices`. The report says so.
- `aacrB041` (AACR 2026 abstract on TACC3 PROTAC + taxanes) has **no DOI** in the record; only the publisher URL was captured, and that URL returns HTTP 403 to scripted access. The claim it supports (preclinical taxane sensitisation) is therefore abstract-level only. See `data/sources/url_checks.csv`.
- The AACR B041 / Ann Oncol 462P / FDA label / Federal Register URLs return 403 or are JSON endpoints; they were read during the session through search-provider extraction or the API. Nothing in the report depends on the *page* being scriptable.

## Retraction check

`scripts/fetch_sources.py` extracts `commentCorrectionList` and `isRetracted` from every
Europe PMC record. Result as of 2026-11-11: **no retraction or expression-of-concern
flags** on any cited primary paper. Flags found were *Comment in* (editorial commentary)
for 8 records, *Preprint in* for the two FGFR3/ERBB3 resistance papers, and the *Erratum*
above. Raw output: `data/sources/resolved.csv`, column `notices`.

## Things I could not verify (and therefore softened in the text)

| Claim area | Status | Consequence |
|---|---|---|
| Unbound brain `Kp,uu` for any FGFR inhibitor | **No primary value located** for erdafitinib, pemigatinib, futibatinib, fexagratinib, vepugratinib, dabogratinib | Report states CNS penetration is inferred from clinical outcomes only |
| `Kp` values quoted in secondary reviews (e.g. infigratinib brain:plasma ≈0.68) | Seen only in review text via search extraction, original not retrieved | Deliberately **excluded** from the report rather than cited second-hand |
| BLC2001 fusion-subgroup response (4/11, 36%) | From secondary literature summarising the trial, not from the primary NEJM paper or its supplement | Labelled "[B, secondary source]" and paired with the contradicting series |
| FGFR3-selective agents in GBM | No model or clinical data located | Stated as "not rankable for GBM" rather than ranked low |
| Dabogratinib fusion-specific activity | Not itemised in the accessible abstract text | Table entry says so explicitly |
| Whether Facchinetti's resistance cohort contained F3T3 patients at all | Not resolved from the abstract | Report says "not fusion-stratified" |
