# Is the FGFR3–TACC3 junction a vaccine target?

**Opened 2026-11-15; corrected 2026-11-23.** It is a *candidate antigen source*, not a validated epitope. The target of a T cell would be a processed junction peptide bound to an HLA molecule on a tumour cell, **not free RGMG and not the 25-mer as such**. Immune targeting kills a cell; it does not inhibit the fusion protein. It need not require oncogene dependence.

## Sequence: what was and wasn't checked

The reported CDC_001 product is FGFR3 1–798 | RGMG | TACC3 583–838. The reported 9-nt insertion and bases on either side together determine the junction codons. Applying the reported protein boundaries to the two versioned reference translations yields **`VFAHDLLPPAPRGMGSMHGANETPS` (fusion 788–812)**. Confirm this against the `observed` ORF with the custodian. It is a potential long-peptide **test reagent**. Antigen-presenting cells can process long peptides for different HLA molecules; this does not guarantee class I or class II presentation, CD4 help, or recognition of the tumour.

- **Enumerate windows, do not designate a winner by motif.** For a four-residue internal junction segment, there are 11, 12, 13 and 14 overlapping windows of lengths 8, 9, 10 and 11 respectively (50 total; 39 for 9–11). Six 9-mers contain all four residues. `LLPPAPRGM` is a **9-mer**; its two anchors do not establish an A*02:01 ligand. A missing A*02:01 allele or a failed two-anchor heuristic does not close the short-peptide route or mandate a long peptide.
- **Search for self.** Across 104,760 GENCODE v37 translation records, `RGMG` occurs under 65 gene IDs. None of the 50 full windows matches exactly, but 8 are one substitution from a same-length stretch of a WT parent. There is **no inference of absent tolerance or cross-reactivity**. Full [method and results](fusion-targeting-decision.md#a-result-obtainable-without-individual-level-data). Reference proteins are not all normal tissues' presented peptides or all human variation.
- **A previous screen is not a prediction for this case.** [SITC 2025 abstract 939](https://doi.org/10.1136/jitc-2025-SITC2025.0939) screened 36 peptides for a different join/HLA context. [Zhan 2024](https://pubmed.ncbi.nlm.nih.gov/39306889/) is preclinical osteosarcoma work, not evidence for CDC_001 pHLA. [SARC028](https://pubmed.ncbi.nlm.nih.gov/28988646/) studied pembrolizumab, not a junction vaccine or a required combination.

## Decision criteria (proposed; no individual HLA, binding, MS or T-cell results here)

1. Verify the translated join, high-resolution HLA type and whether malignant cells at the relevant timepoint express **the join**, not just FGFR3. Which allele is retained and expressed? See [presentation competence](hla-and-presentation-competence.md).
2. Rank all candidate windows across the actual class I alleles with a validated predictor. Consider class II separately. Binding/stability measurements test an allele–peptide pair; peptide-pulsed APCs and responding PBMCs test the available repertoire against *supplied* antigen. Neither measures tumour presentation.
3. If material permits, seek the junction ligand among tumour HLA-eluted peptides, using an authentic standard. Non-detection without suitable yield/sensitivity is inconclusive. The decisive functional question is recognition of **unpulsed, HLA-matched fusion-positive targets** at physiological expression, ideally case-derived; require fusion-loss and HLA blocking controls plus HLA-matched negative/normal targets. A positive overexpression model alone establishes feasibility, not prevalence or presentation in the case.
4. If only pulsed targets are recognised, do not advance this as a validated tumour target. If native recognition is restricted and reproducible, assess malignant-cell coverage, near-self peptides and recognition of normal cells before considering a vaccine or TCR platform. This is research, not a first-dose timeline.

For local enumeration only:

```bash
python3 scripts/junction_neoantigen_candidates.py --fasta constructs_aa.fa --record observed \
    --insertion RGMG --lengths 8,9,10,11 --out candidates
```

TSV/FASTA outputs are **not** HLA-binding predictions. Keep the observed sequence, HLA typing and individual-level outputs inside the authorised workspace.
