# Splice Search: RNA junctions and the rearranged April tumour genome

**The search found more than FGFR3–TACC3.** In April femur cDNA, **5,274** local junctions had a physical split on at least two long-read molecules. **440** also had an exact, model-specific hit in short-read RNA. **28** were compatible with **26** independently nominated, supported April DNA joins. Those are three different questions: *did a junction recur in the cDNA, was its sequence seen in another assay, and can a measured DNA rearrangement explain it?* They do not have to give the same answer.

**PHF8 → EXOC4** is the clearest additional *named, processed-splice candidate* by those tests. Three different full-length April cDNAs split at the junction. Both RNA boundaries coincide with annotated exon edges on the retained sides of a supported DNA join. Three short-read libraries had sequence-diverse support, including a relapse femur and a lung nodule. In contrast, **C19orf47 → ZNF227** had diverse short-read support in **six** libraries but no compatible DNA nominee. A later [targeted DNA test](existing-material.md) at that locus found a **tumour-specific chr19 join at base resolution, absent from matched blood** — outside the frozen census, and a demonstration that the 741 is a floor rather than a ceiling. PHF8 → EXOC4 is in frame after the strand correction — PHF8(1–123)::EXOC4(587–end) — while C19orf47 → ZNF227 terminates seven residues past the junction ([coding test](coding.md), [junction peptides](junction-peptides.md)). Neither has been detected as protein.

### Where to read the evidence

| Question | Deliverable |
|---|---|
| Which candidates have sequence, splice and DNA evidence? What about the rest? | [Candidate results](candidates.md): all six classes, the seven splice-compatible DNA contexts, named RNA-only examples and the FGFR3–TACC3 exception. |
| How is the tumour genome rearranged? | [Genome overview and chromosome map](genome.md): junction geometry, where ends concentrate and what remains after setting aside narrow depth peaks. |
| Could any junction encode a protein? | [Coding-frame and open-reading-frame test](coding.md): no support for a fusion protein, and why the test cannot exclude one. |
| Is FGFR3::TACC3 on the cell surface, and is the TACC3 coiled coil outside? | [Protein topology and trafficking](fusion-protein-topology.md): type I surface receptor; the coiled coil is cytoplasmic. |
| Could these junctions give peptides for a targeted mass-spec search? | [Junction tryptic peptides](junction-peptides.md): method, counts and verdicts; sequences stay in the authorised workspace. |
| What else is in the material we already have? | [Targeted DNA re-look and a 10x platform scan](existing-material.md): a tumour-specific chr19 join our census missed, and why a 3′ library's negatives are weak. |
| What entered the search; what did a vote mean? | [Methods, thresholds, controls and source code](methods.md). |
| Where is the row for **any** candidate, including a singleton or failed screen? | [Atlas file dictionary and example queries](../../scripts/splice_atlas/GUIDE.md). The row-level atlas itself is host-only — it carries per-molecule evidence and coordinates — but every model is listed in the aggregate tables, and the guide shows how to query the host copy. |

### What each layer contributes

| Observation | Result | What the count means |
|---|---:|---|
| Blind April long-read discovery | 15,112,246 molecules → 219,904 local models | All candidate models retained; not a survey of every ordinary exon splice. Genes, DNA nominees, published probes and deposited RNA calls did not seed the search. |
| Recurrent physical splits | 5,274 | ≥2 screened physical split molecules per model in **one** cDNA library. 4,327 models had exactly two; 3,234 had ≥2 different complete cDNA spellings. |
| Recount in eight short-read libraries | 440 with a specific hit; 330 in ≥2 libraries | Exact crossing sequence searched in 809,746,951 original fragments. 227 models had ≥2 distinct paired sequences **within each of ≥2 libraries**. Not de novo discovery outside April. |
| Match to a supported local DNA join | 28 RNA / 26 DNA | **21** RNA models contained the genomic crossing sequence itself; **seven** instead fit splicing across the rearranged region. Eleven RNA models (ten DNA joins) also met the multiple-library diversity criterion. |
| Tumour DNA compared with matched blood | 741 supported local joins | 672 supported by splits and observed mate pairs; 69 split-supported with pair geometry not testable. One WGS pair, not 741 independent mutations. |

### A genome with both dispersed joins and focal pileups

The 741 supported joins touch **23 primary chromosomes**. There are 210 cross-chromosome joins and 531 within-chromosome joins, including flips, backtracks and forward skips. Their distribution is not uniform. **127** touch the same **499-base chr18 depth peak**. Even after setting aside all 220 models touching any flagged narrow tumour peak, **521** remain, including **152** between chromosomes. All **26** DNA models with a generic recurrent RNA link are in this latter group. That comparison is descriptive: not all DNA ends could transfer between references, not all joins need produce RNA, and short reads do not phase the joins into derivative chromosomes.

### Why the known FGFR3–TACC3 splice matters

The April DNA model explains **all 112 observed RNA bases** as 51 from FGFR3, 13 normally intronic TACC3 bases and 48 downstream exonic TACC3 bases after excision of 194 bases. The full RNA window occurred on **434** April molecules. The strict short-read assay was positive by its diversity rule in **seven of eight libraries**; the September 2024 diagnostic femur had three fragments but just one paired sequence and is **indeterminate**, not negative. The first supported detection was the December 2024 resection, not a date of origin.

The generic two-parent RNA/DNA rule **missed** this splice because it assigned the retained TACC3 RNA base to the discarded side of the DNA cut. The three-piece explanation was checked separately; it is **not** a 29th generic match. This is why “no compatible DNA nominee” cannot mean “no rearrangement.” [Local derivative evidence](../../notes/april-paired-DNA.md) · [specimen timeline](../../notes/longitudinal-targeted-timeline.md).

### Scope and access

The report describes molecules from these libraries. It does not establish transcript or protein function, tumour dependence, hereditary status, a treatment implication, or the genotype of other lesions. An independent RNA preparation spanning a nominated splice and longer DNA molecules connecting the break to unique flanks would answer different questions from another count of the same stored reads.

Host-only atlas (per-molecule evidence, coordinates, sequences, model IDs and link matrices are **not** in Git):

```text
/moosefs/erikg/fgfr3-tacc3/scratch/longitudinal-v1/host-private/rna-discovery-v2/splice-search-atlas-v1/
```

The underlying [RNA release](../../data/derived/rna_syng_final_RNA_short_and_DNA_release.json), [DNA release](../../data/derived/dna_syng_genome_release.json) and [panel acceptance](../../data/derived/dna_syng_full_panel_acceptance.json) predate this report. The GitHub repository is now **`ekg/splice-search`**; the old filesystem name is retained for those frozen runs. [Report checksums and completeness checks](report-release.json).
