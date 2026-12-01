# Where a pangenome-guided, alignment-free junction scan sits in the literature

Survey notes, December 2026. Four rounds of targeted queries — not a systematic review. Written to be checked and argued with before anything is claimed in public.

## Short version

Junction discovery splits into four families, and our tool is a hybrid of the last two. Each *ingredient* is precedented; the *combination* — read-derived junctions discovered alignment-free and then filtered by exact-match absence from a haplotype-resolved pangenome — we could not find published. The population-absence claim is real but bounded: 464 haplotypes resolve common variation (roughly ≳1% allele frequency), not rare variation, and a genome panel cannot answer the separate question of whether a junction appears in normal transcriptomes.

## The four families

| Family | Examples | Anchor |
|---|---|---|
| Short-read callers | STAR-Fusion / FusionInspector, Arriba, JAFFA, deFuse, SOAPfuse, InFusion, FuSeq, Pizzly, CICERO | split alignments, then a filter cascade |
| Long-read callers | JAFFAL, LongGF, FusionSeeker, CTAT-LR-Fusion, pbfusion, GFSeeker, Genion, GFHunter | chimeric alignments to transcriptome and/or genome |
| Alignment-free k-mer | FusionCatcher (hybrid), ChimeRScope, FuSeq | k-mer composition of reads against a transcript index |
| Graph / pangenome | Dr. Disco (de Bruijn breakpoints), Sibbesen et al. pantranscriptome, PanGraphRNA, Vizitig | paths in a graph rather than one linear reference |

Ours: alignment-free, read-first, graph-backed, with two features that appear together nowhere in this list — junction identity taken from the **read's own sequence**, with **tolerance for multi-placed arms**, and **exact-match absence against a haplotype-resolved pangenome** as a specificity filter.

## Population filtering: what already exists

**At the DNA level** it is routine. Panel-of-normals for somatic calling (GATK, Illumina Connected Insights), gnomAD-SV (~445k SVs from 10,738–14,891 genomes), and the 1kGP long-read resource (>100,000 biallelic SVs in 1,019 people) are the standard references. Applying them to *fusion junctions* is not routine; they are built for SNV/indel/SV calls from aligners.

**At the RNA level** the precedent is expression-based, not haplotype-based:
- annoFuse explicitly filters "fusions occurring in healthy normal tissue" as one of its QC steps;
- FusionInspector clusters recurrent fusions across TCGA tumours *and* GTEx normals;
- and normal chimerism is pervasive: 9,495 non-diseased samples across 53 tissues, 291 fusions recurrent in ≥2 normal samples, 81 tandem chimeras in 462 healthy individuals, population-specific polymorphic fusions in GTEx, and ChiTaRS 8.0 shipping healthy-cohort lists precisely so disease calls can be compared against them.

**Pangenomes are used for RNA**, but for expression, allele-specific expression and splicing — not for junction specificity.

## Two claims, examined

**"A pangenome filter makes it very unlikely the junction is a population pattern."** Directionally yes, with a number attached. HPRC2 is 232 individuals / 464 haplotypes, selected by MaxVar to capture *common* variation. At that size a 1% allele sits on ~4.6 haplotypes and is likely seen; a 0.1% allele sits on ~0.5 and is usually missed. So absence argues against frequency roughly ≳1%, and says little below it. Bigger references exist for a frequency-aware version: gnomAD-SV and the 1kGP long-read SV set.

**Two different populations are in play.** Absence from assembled *genomes* does not bear on presence in normal *transcriptomes*. A junction can be missing from every haplotype and still be an ordinary transcriptional chimera. The genome panel answers "is this DNA adjacency common germline variation?"; a normal-tissue RNA catalogue answers the other question. A complete specificity argument needs both.

**"No one has done this before."** Too strong as stated. Alignment-free k-mer junction detection exists, graph-based breakpoint discovery exists (Dr. Disco), population SV filtering exists, and normal-tissue fusion filtering exists. What does not appear in the literature we searched is the specific combination: alignment-free, read-derived junction sequences, filtered by exact-match absence from a haplotype-resolved pangenome. Defensible phrasing is "we are not aware of a published implementation of this combination."

There is an instructive inversion: personalized pangenome work *removes* rare variants from the graph because they cause mismapping. We use the graph the other way round — as an exclusion set for tumour-specific adjacencies.

## Why the niche matters

Fusion calling is precision-poor and everyone says so: best positive predictive value around 52% in one comparative study, and a 2026 long-read benchmark found no caller above F1 0.35 on simulated fusions at 95% identity (CTAT-LR-Fusion 0.35, JAFFAL 0.29, Genion 0.20, FusionSeeker 0.14, GFSeeker 0.07, LongGF 0.04). With normal-tissue chimerism this common, a haplotype-aware absence filter targets the dominant error mode rather than tuning thresholds.

## What this implies for our reporting

1. State the filter as **allele-frequency-bounded**, never binary: "not found in 466 haplotypes; inconsistent with frequency ≳1%; not evidence against 0.1%."
2. Pair the genome panel with a **normal-transcriptome** comparison (ChiTaRS / GTEx chimeric catalogues) for the RNA half of the question.
3. Point a future version at **gnomAD-SV or 1kGP long-read** for frequency-aware scoring instead of presence/absence.
4. Treat **multi-placement tolerance** — gating on the junction's uniqueness rather than each arm's — as the methodological contribution. That is the part that lets a repeat-rich but genuinely novel adjacency through, and the part we have not seen described.

## Sources

- GFSeeker, splicing-graph long-read fusion detection — https://pmc.ncbi.nlm.nih.gov/articles/PMC12777712/
- CTAT-LR-Fusion — https://pmc.ncbi.nlm.nih.gov/articles/PMC10925146/
- Long-read fusion benchmark summary — https://benchmarks.rewirebio.io/use-cases/tumour-rna-fusion-detection/
- Arriba — https://ncbi.nlm.nih.gov/pmc/articles/PMC7919457/
- FusionCatcher — https://doi.org/10.1101/011650
- Comparative fusion caller analysis — https://ccmb.brown.edu/sites/default/files/Comparative%20Analysis%20of%20Fusion%20Detection%20Algorithms.pdf
- annoFuse — https://pmc.ncbi.nlm.nih.gov/articles/PMC7737294/
- FusionInspector, tumour vs normal catalogues — https://pmc.ncbi.nlm.nih.gov/articles/PMC10261907/
- Dr. Disco, graph-based breakpoints — https://www.biorxiv.org/content/10.1101/2021.05.17.441778v1.full
- Haplotype-aware pantranscriptome — https://doi.org/10.1038/s41592-022-01731-9
- PanGraphRNA — https://pmc.ncbi.nlm.nih.gov/articles/PMC13327034/
- Annotated spliced pangenomes / splicing quantification — https://journals.plos.org/ploscompbiol/article?id=10.1371%2Fjournal.pcbi.1012665
- HPRC2 — https://pmc.ncbi.nlm.nih.gov/articles/PMC13419748/
- 1kGP long-read structural variation, 1,019 humans — https://www.nature.com/articles/s41586-025-09290-7
- gnomAD structural variants — https://gnomad.broadinstitute.org/news/2019-03-structural-variants-in-gnomad
- Personalized pangenome references — https://doi.org/10.1038/s41592-024-02407-2
- Chimeric RNAs in 9,495 non-diseased samples — https://academic.oup.com/nar/article/48/4/1764/5713453
- Recurrent chimeric RNAs in non-cancer tissues — https://pmc.ncbi.nlm.nih.gov/articles/PMC4824105/
- Tandem chimeras in 462 healthy individuals — https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0104567
- Polymorphic fusions in GTEx — https://doi.org/10.1093/nar/gkae258
- ChiTaRS 8.0 — https://academic.oup.com/nar/article-lookup/doi/10.1093/nar/gkae1126
- Panel-of-normals practice — https://gatk.broadinstitute.org/hc/en-us/community/posts/360061543792-Panel-of-Normals-Documentation
