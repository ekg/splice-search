# Splice Search

**[Read the report: RNA junctions and the rearranged April tumour genome](reports/splice-search/README.md).** We searched 15,112,246 long RNA molecules from one femur specimen without starting from genes or DNA calls. Of 5,274 recurrent split models, 440 had a specific sequence hit in at least one of eight short-read libraries; 28 were compatible with 26 previously supported local DNA joins. These counts describe different kinds of evidence, not numbers of functional gene fusions.

- [All candidates and how to look one up](scripts/splice_atlas/GUIDE.md): the complete row-level atlas, including singletons and failed screens, stays on the analysis host. The report and aggregate tables are readable here; the row-level atlas itself is not published, because it carries per-molecule evidence and coordinates.
- [How the search worked](reports/splice-search/methods.md): what was frozen, what was counted and what each test can miss.
- [The original FGFR3–TACC3 research vision](VISION.md) and [inhibitor survey](reports/2026-11-11_FGFR3-TACC3_candidate-inhibitors.md) are preserved. Their published disease cohorts and hypotheses are **not** treatment evidence for this specimen. The literature search date (2026-11-11) and `make all` reproduction instructions below apply to that archive, not to the sequencing analysis.

The GitHub repository is `ekg/splice-search` and is public, with the patient's family's consent. Frozen analysis paths on the host still use `fgfr3-tacc3`; moving those inputs would break their provenance.

## Read this first

| Want | Open |
|---|---|
| Operating a long-running analysis (timeouts, checkpoints, resource limits) | [`AGENTS.md`](AGENTS.md) |
| **Targeted RNA timeline, April DNA rearrangement and an additional deposited RNA isoform** | [`notes/longitudinal-targeted-timeline.md`](notes/longitudinal-targeted-timeline.md) · [per-library counts](data/derived/longitudinal_targeted_v1.tsv) |
| **Genome-wide DNA junction census, April femur vs PBMC:** all 1,423 nominees audited; 672 supported by splits and observed mate pairs, 69 split-supported with pair geometry not testable | [Findings and limits](notes/genome-wide-dna-sv-census.md) · [741-row event table](data/derived/dna_syng_genome_events.tsv) · [how to read the tables](notes/genome-wide-dna-sv-files.md) |
| **Full HPRC r2 panel:** no exact junction word for 741/741 supported models; 13 other nominees have uniquely anchored joins on public paths | [1,423-row panel-context table](data/derived/dna_syng_full_panel_context.tsv) · [results, `impg` and limits](notes/impg-syng-junction-query-run.md) |
| **DNA-first SYNG pilot:** 28 non-FGFR3 junction nominees; 9 of 10 audited supported by paired tumour/PBMC WGS | [Results and scope](notes/dna-syng-breakend-pilot.md) · [candidate table](data/derived/dna_syng_pilot_v1.tsv) |
| Longitudinal intake and normal-panel readiness | [`notes/longitudinal-first-checkpoint.md`](notes/longitudinal-first-checkpoint.md) |
| **Analysis plan: a specimen-by-specimen tumour history and HPRCv2 matched-normal diplotype** | [`notes/longitudinal-tumour-and-normal-genome-plan.md`](notes/longitudinal-tumour-and-normal-genome-plan.md) |
| **Where this method sits in the literature** (alignment-free, pangenome-filtered junction discovery) | [Survey and open questions](notes/pangenome-junction-methods-survey.md) · [short methods blurb](notes/methods-blurb.md) |
| **Blind RNA-first discovery and recount on 15.1 million April molecules:** 5,274 recurrent split models in one library, not a count of independent fusions | [Long-read results and control](notes/rna-first-full.md#full-library-catalogue-and-recount) · [held-out protocol](notes/rna-first-heldout.md) |
| **Frozen April RNA signatures in eight unfiltered short-read libraries and the DNA census:** 28 recurrent RNA models compatible with 26 supported DNA models; not 28 proven rearrangements | [Results, evidence classes and why the generic rule missed the known splice](notes/rna-first-short-and-dna.md) · [per-library counts](data/derived/rna_syng_final_short_library_summary.tsv) |
| **Blind 1% Iso-Seq fusion pilot: split-supported models, known-junction recovery and short-arm misses** (2026-11-25) | [`notes/fusion-census-pilot.md`](notes/fusion-census-pilot.md) |
| **Plan: discover and rank genome-wide RNA fusions, then benchmark short-read filtering** | [`notes/genome-wide-fusion-analysis-plan.md`](notes/genome-wide-fusion-analysis-plan.md) |
| **Public Iso-Seq junction evidence, HPRC2/CHM13 graph and exon projections** (2026-11-24) | [`notes/isoseq-syng.md`](notes/isoseq-syng.md) |
| **Which approach to test first**: junction RNAi versus kinase inhibition, spindle rescue, osteosarcoma evidence and reference-peptide audit (2026-11-23) | [`notes/fusion-targeting-decision.md`](notes/fusion-targeting-decision.md) |
| The research goal, hypotheses and next experiments | [`VISION.md`](VISION.md) |
| Sources and model/selectivity qualifications for the vision | [`notes/vision_evidence.md`](notes/vision_evidence.md) |
| 90-day plan: what to do next, with kill criteria decided in advance | [`notes/roadmap-next-steps.md`](notes/roadmap-next-steps.md) |
| Fusion variant architecture (canonical vs tail-retained) and the CDC_001 case | [`notes/fusion-variant-architecture.md`](notes/fusion-variant-architecture.md) |
| Candidate junction antigen: sequence, self matches and the natural-presentation test | [`notes/vaccine-target-junction.md`](notes/vaccine-target-junction.md) |
| HLA typing and presentation competence for the immune branch | [`notes/hla-and-presentation-competence.md`](notes/hla-and-presentation-competence.md) |
| Design memo: dimerisation blockade, degradation, dominant-negative constructs | [`notes/design-memo-fusion-directed-inhibition.md`](notes/design-memo-fusion-directed-inhibition.md) |
| The original inhibitor survey (archival) | [`reports/2026-11-11_FGFR3-TACC3_candidate-inhibitors.md`](reports/2026-11-11_FGFR3-TACC3_candidate-inhibitors.md) |
| Known citation errors (3 DOIs) and retraction check | [`notes/errata.md`](notes/errata.md) |
| How the shortlist was chosen, what was rejected and why | [`notes/decision_log.md`](notes/decision_log.md) |
| What is missing and what would change the answer | [`notes/evidence_gaps.md`](notes/evidence_gaps.md) |
| Every source, resolved to PMID/DOI/PMCID with quality flags | [`data/sources/resolved.csv`](data/sources/resolved.csv) |
| The arithmetic behind "unbound concentration" | [`scripts/unbound_exposure.py`](scripts/unbound_exposure.py) → [`data/derived/unbound_exposure.csv`](data/derived/unbound_exposure.csv) |
| Trial status, including why studies stopped | [`data/trials/trials_summary.csv`](data/trials/trials_summary.csv) |
| The 65 tool calls that produced it | [`notes/search_log.md`](notes/search_log.md) |

## Archived survey conclusions (see report and qualifications)

- Shortlist: **erdafitinib, pemigatinib, futibatinib, vepugratinib, fexagratinib**;
  alternatives: **dabogratinib**, **TACC3-directed degraders**, **FGFRi + SRC/ERBB3**.
- In the **all-F3T3** recurrent high-grade glioma TARGET cohort, 1/12 patients responded to fexagratinib. The pemigatinib (n=74 GBM), erdafitinib (n=30 HGG) and 3/13 CNS response figures in the archived report concern **FGFR-altered cohorts**, not F3T3-only denominators.
- Unbound plasma concentrations of the approved pan-FGFR inhibitors sit within roughly
  4–10× of F3T3 cellular GI50 — a narrow margin that AAG binding variability can erase.
- No unbound brain `Kp,uu` exists for any of these drugs. Every CNS claim in the
  literature, including in this report, is inference from clinical outcomes.

## Layout

```
VISION.md          research goal, modality hypotheses, causal tests and decision gates
reports/            Splice Search report and archived inhibitor survey
data/sources/       sources.csv (hand registry) -> resolved.csv (machine-verified)
                    abstracts/<key>.txt (one per source), gene_ids.json, url_checks.csv
data/trials/        raw ClinicalTrials.gov v2 JSON + summary CSV (11 studies)
data/labels/        openFDA label sections used for the exposure arithmetic
data/compounds/     PubChem MW/formula for every compound in the tables
data/derived/       sequencing evidence summaries and archived exposure calculations
data/raw/           tool-calls.jsonl (full research log), session provenance + hash
notes/              roadmap, design memo, variant architecture, search log, errata,
                    decision log, evidence gaps
                    vision_evidence.md (focused sources and interpretation corrections)
scripts/            export, fetch, resolve, derive — all rerunnable
```

## Reproduce the archived inhibitor survey

```bash
python3 scripts/export_session_artifacts.py   # re-extract report + log from the pi session
python3 scripts/fetch_sources.py              # Europe PMC (+ Semantic Scholar fallback)
python3 scripts/fetch_registry_data.py        # CT.gov, openFDA, PubChem, NCBI Gene, URL checks
python3 scripts/unbound_exposure.py           # arithmetic + anchor assertions
python3 scripts/make_search_log.py            # render the audit trail
```

The original survey scripts use only the Python standard library and public APIs (Europe PMC, Semantic
Scholar, ClinicalTrials.gov v2, openFDA, PubChem, NCBI E-utilities). Re-running them
will change timestamps and may change trial statuses — that is the point; the committed
CSV snapshots are the record of the 2026-11-11 state.

## Scope and caveats

This is **research prioritisation, not treatment advice**. It is not medical guidance for
any patient, and no statement here should be used to select therapy. Potency values are
not comparable across assays unless stated; total concentrations are not unbound
concentrations; CSF is not tumour; and "response" in a pretreated GBM cohort is not a
survival benefit.

