# `impg` SYNG junction-query interface: requirements

**Implemented and merged in [`pangenome/impg` PR #341](https://github.com/pangenome/impg/pull/341).** See the [completed full-panel comparison](impg-syng-junction-query-run.md) and [1,423-row table](../data/derived/dna_syng_full_panel_context.tsv). The original requirements follow. Given a frozen DNA junction model, answer two questions separately: **Does its exact sequence occur anywhere in the public panel? Does one assembled haplotype path contain the two proposed arms joined in the required order and orientation?** Hits for the two arms on different contigs—even from the same donor and haplotype—do not establish that join. A short exact hit at a paralog establishes a sequence occurrence, not the proposed locus.

## First use case

Annotate the [1,423 frozen April WGS nominees](genome-wide-dna-sv-census.md) against `~/hprcv2/HPRC_r2_assemblies_0.6.1.syng` and its source `.agc`. The full index lists **38,790 paths across 466 sample/haplotype sets** (metadata v1, k=63). The original census used **357 paths from four sets** (metadata v2, k=31). This is a panel comparison, **not** a rerun of the WGS, a new discovery count, or matched-normal diplotype inference. Preserve the original tiers and attach results by model ID.

## Interface contract

Expose a batched query over `impg`’s existing signed-node mapping and stored-path walks. Implemented CLI shape:

```text
impg junction-query --index <syng-prefix> --assemblies <source.agc> \
    --models <private-models.jsonl> --out <result-directory>
```

| Part | Requirement |
|---|---|
| **Panel identity** | Open the index read-only. Bind the node dictionary, GBWT, path names/lengths, positional sidecars, seed parameters, AGC and selected path set in a versioned receipt. Validate path-to-source bindings before reporting coordinates. Do not relabel v1 as v2, reuse node IDs across builds, or enable a legacy patient-inference override. |
| **One model in** | Accept a stable ID, reporting reference, two **0-based interbase** cuts with retained sides (`L`: below the cut; `R`: at or above), and the intervening bases oriented from end 1 to end 2. Empty insertion is not unknown insertion. Preserve coupled microhomology placements; never independently vary the two cuts. No gene name, RNA call or BAM required. The released event TSV gives insertion **lengths** only; use the private frozen models for actual sequence queries. |
| **Same-path evidence** | Find both arms on a *single named assembly path*. Check order, strand, spacing and intervening sequence against actual assembly bases, including the reverse complement. Return both arm intervals and whether they support the proposed loci or are multiply placed. Homologous hits in many haplotypes are not paralogous hits within one haplotype. Never stitch across contig boundaries or assembly gaps. |
| **Short or missing seeds** | Keep the query definition independent of index k. Reproduce the original **40-nt individual flank** tests and **22+22 / 33+33 nt** junction words plus any insertion. Longer flanks may find candidate placements in k=63; they must not silently replace the requested words. A seed miss, ambiguous bases, missing path start or search cap is not an absence result. |
| **One result per input ID** | Report literal status **per word** (`present`, `absent_after_exhaustive_search`, `not_assessed`) separately from placement status (verified same-path join, ambiguous locus, no verified join, or unassessable with reason). For absence, require an exact search of both strands of **every selected source path**, via AGC sequence or an equivalent verified exact index. Say “absent from these assembled sequences,” not “absent in humans.” |
| **Auditable output** | Emit a summary JSONL and an optional hit table keyed by ID: sample/haplotype, contig, strand, half-open arm intervals, literal and placement evidence, path and haplotype counts, paths assessed/expected, and any omitted hits. Distinguish a cap on *displayed* hits from a cap that made the *search* incomplete. Do not echo private query sequences into logs or aggregate exports. |

## Acceptance before applying it to the census

1. **Four-set parity:** reproduce the original per-assembly flank and junction-word counts on the four-set panel. Compare base occurrences, not node IDs or how many seeds k=31 and k=63 happen to share.
2. **Discriminating fixtures:** recover a join present only on a held-out fifth assembly, in both query orientations. Reject arms on separate contigs. Report a repeated flank as ambiguous. Test an insertion and coupled microhomology; count equivalent cuts as one model. A seedless short word known to be present must be found by the exact fallback or explicitly left unassessed.
3. **Full-panel feasibility:** benchmark a batch of public queries first. Deduplicate words and share panel reads across the batch; do not build a dense node-by-haplotype table or decompress the whole panel once per query. Report time, peak RAM, scratch and path coverage. Use the [project runtime and storage rules](../AGENTS.md).

**First deliverable:** a separate panel-context table for all 1,423 nominees, including the 741 supported models, with the original four-set result alongside the full-panel result. A public haplotype explanation changes reference specificity; it does **not** establish that the patient carries that haplotype or erase the observed tumour molecules.
