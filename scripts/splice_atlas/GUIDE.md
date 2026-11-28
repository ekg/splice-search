# Complete host-private Splice Search atlas

Start with `index.html` in this directory. It lists **every frozen April RNA local model once**, grouped by the question its evidence can answer. It includes failures of the crossing-sequence screen, single molecules and colinear chains. Click `genome-map.html` for the chromosome-pair counts with and without extreme tumour depth peaks. These are ordinary offline files; do not serve, email or upload the directory. Only the repository report and aggregate counts are for the renamed private Git repository.

The database, coordinates, inserts, exact sequence families and model-to-model links belong **only on the analysis host**. Location: `$H/splice-search-atlas-v1/`, where `H=/moosefs/erikg/fgfr3-tacc3/scratch/longitudinal-v1/host-private/rna-discovery-v2`. The frozen paths retain the original project name. A `seal.json` binds the exact outputs and source release hashes. The atlas reads existing ledgers, not reads or alignment files; the evidence has not been independently reproduced on new biological material.

| File or SQLite table/view | Unit and use |
|---|---|
| `rna_candidates.tsv.gz` / `candidate` | One row per frozen local RNA model. Read `RNA_evidence` before the counts. Includes the representative cut, annotation, ambiguity flags, observed molecule counts, exact and stored-path recounts, model-specific Q20 hits and distinct paired sequences in **each** library, opportunity, and counts of compatible DNA nominees by original stratum. `review_lane` is a reading aid, not a confidence score. |
| `rna_equivalent_cuts.tsv.gz` / `representation` | One row per *whole* allowed RNA cut pair; CHM13 interbase coordinates, two oriented path segments, actual unassigned sequence. Canonical ordering is not the transcriptional direction. Keep end positions paired within one row; do not form combinations of separate shifts. An empty insert is a measured empty string, not an unknown insert. |
| `gene` | Maps each retained-base exon or gene-span label to a model. These are possible contexts, not unique parental assignments. The `unique_exonic_sense_pair_all_cuts` field of `candidate` is much stricter: one oriented pair consistently across all allowed cuts. A dot means not uniquely assigned, not a negative RNA measurement. |
| `sequence_families.tsv.gz` / `family_candidate` | One observed, countable bridge word per row. Exact sequence, long-molecule recount, whether it is specific/shared, eight short-library counts and statuses. Count a shared sequence at the family level only. |
| `family_contexts.tsv.gz` / `family_context` | Which models proposed each bridge and all model windows in which it occurs. One proposer does not guarantee one possible context. Do not add model-by-model counts to get a library total. |
| `dna_candidates.tsv.gz` / `dna_candidate` | All 1,423 original DNA nominees: original first-reason tier, GRCh38 cuts, retained sides, **actual** insert and coupled alternatives, matched blood (PBMC) checks, physical union, panel result and RNA transfer opportunity. `gene_spans1/2` are DNA context. A null component denotes a model outside the supported map. |
| `supported_event`, `breakend`, `dna_match`, `library` | Existing detailed supported DNA evidence, per-end depth measurements, DNA-axis assessability, and short-library QC. `supported_event.RNA_*` refers to the *separate* deposited-caller study, not the RNA-first survey. The `link` table's `other_audited` combines non-supported DNA strata for comparison only; use `dna.tier` for the original reason. |
| `rna_dna_links.tsv` / `link` | All audited RNA/DNA link records, including weak RNA and `same_cuts_other_insert` witnesses. A compatible result requires identical cuts **and** insert, or a positive retained-side transcript-span test. A cuts-only/different-insert row is not a matching allele. One DNA model can have more than one RNA model. |
| `aligned_gaps.tsv` / `aligned_gap` | Separate audit of all 27 recurrent alignment-gap nominees ≥50 bp. Their two supported overlapping chr18 spellings are not added to the 741 graph-based DNA models. |
| `genome.json`, `neighborhood`, `genome-map.html` | Window-incidence description on the GRCh38 retained base of each supported model. Contains loops and parallel edges. Only observed adjacencies connect bins; neighboring bins are **not** automatically connected. The default 10-kb groups, bin-origin shifts, width sensitivity, peak-exclusion view and chromosome-pair counts describe proximity, **not** physical phase, copy number, mechanism, or a count of somatic events. |

**Reading the counts.** A ZMW is one April PacBio movie/hole, not a cell. `N_split_ZMW` counts screened molecules with a physical split. `N_colinear_ZMW` is a differently interpreted chain. `N_exact_ZMW` counts the model-specific bridge anywhere in the original library; it includes discovery molecules, not just new ones. `N_walk_ZMW` requires a balanced, base-verified 63-mer on a stored path at the right offset. These are different assays, not disjoint votes. `N_graph_physical` and `N_alignment_physical` can overlap. SQL `NULL` (TSV `NA`) means not assessable. An assessed zero carries a library-specific status: low flank opportunity, no length opportunity, or both flanks sampled. Diverse short support means ≥2 distinct paired sequences **within the same library**; this is a duplication proxy, not molecular barcoding. See `library` for denominators. Never pool lanes as different libraries.

**Lookup example (Python standard library, no SQLite CLI needed).** From the atlas directory, open the database read-only:

```python
import sqlite3
con = sqlite3.connect('file:atlas.sqlite?mode=ro&immutable=1', uri=True)
for row in con.execute('''SELECT id, RNA_evidence, N_split_ZMW, N_exact_ZMW,
                                 n_libs_diverse, n_supported_transcript_span
                          FROM candidate WHERE unique_exonic_sense_pair_all_cuts=?
                          ORDER BY N_split_ZMW DESC''', ('PHF8|EXOC4',)):
    print(row)
```

To follow *any* model, including unlabelled ones, bind its ID as `?` in each query below. IDs are local evidence keys, not gene names. For a candidate without a unique assay, follow the family contexts instead of replacing `NULL` with zero.

```sql
SELECT * FROM candidate WHERE id=?;
SELECT * FROM representation WHERE model=? ORDER BY cut_no;
SELECT family_candidate.*, proposing FROM family_context JOIN family_candidate USING(family_id) WHERE model=?;
SELECT l.*, d.tier, d.gene_spans1, d.gene_spans2, d.hq_union_T, d.hq_union_N
FROM link AS l JOIN dna AS d ON l.DNA=d.id WHERE l.RNA=?;
```

For **all** rows rather than a shortlist, stream the gzip TSVs or `SELECT * FROM candidate`; neither requires a top-N cutoff or a gene filter. For the supporting evidence behind one reported splice, start with `link`, use the exact `RNA` and `DNA` IDs in the catalogue and the original `post-RNA-DNA-comparison-v1/` witnesses under `$H`. No unscreened short-read discovery, new WGS scan or reconstruction of complete derivative chromosomes is implied.
