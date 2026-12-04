# Could PHF8→EXOC4 and C19orf47–ZNF227 give tryptic peptides for a targeted search?

[Report overview](README.md) · [Coding test](coding.md) · [Existing material](existing-material.md)

**Short answer: yes, exploratory candidates exist for both — 7 distinct junction-spanning tryptic peptides for PHF8→EXOC4 (6 of them distinguishable from the reference proteome) and 6 for C19orf47–ZNF227 (all distinguishable). Neither junction has a supported coding frame, so every one of these is exploratory.** Sequences and per-molecule evidence stay in the authorised workspace; this page carries the method, the counts and the verdicts.

## What was used, and what was deliberately not used

- The **exact strand-oriented junction sequence as read from the cDNA molecules** — 31 read bases each side of the junction, taken in the transcript's own 5′→3′ orientation.

**Direction is established from the molecules and their anchors, not from the word.** The stored junction word is canonicalised, so its spelling says nothing about which way the RNA ran; an analysis that flips whenever the reverse complement matches is invariant to input orientation but can be confidently wrong about transcription. Direction here is fixed by two independent anchors per junction: each 31-base arm is placed exactly and uniquely on GRCh38, and the coding strand of the gene at each placement gives the transcriptional sense.

| junction | arm A placement | arm B placement | gene strands | stored junction word |
|---|---|---|---|---|
| PHF8→EXOC4 | chr7:133,895,599 **−** | chrX:53,999,870 **+** | EXOC4 **+**, PHF8 **−** | **antisense** to both genes |
| C19orf47–ZNF227 | chr19:40,324,006 **−** | chr19:44,217,791 **+** | C19orf47 **−**, ZNF227 **+** | **sense** to both genes |

All four PHF8→EXOC4 molecules contain the reverse complement of the stored word, i.e. they read chrX(−) then chr7(+) — already in transcriptional sense — and all four C19orf47–ZNF227 molecules read sense directly. **No molecule required flipping**; the earlier version of this analysis flipped the PHF8 molecules into antisense and produced six peptides that shared nothing with the corrected list. The self-test now asserts two things: the same molecule entered either way gives identical peptides *for a given direction call*, and the sense and antisense calls give **different** peptides — so a spelling-driven flip cannot pass.

- The **complete FLNC molecules** that carry each junction (4 each; median 2,761 nt for PHF8→EXOC4, 1,186 nt for C19orf47–ZNF227).
- **Not** stitched reference exon pairs, and **not** the DNA breakpoint. For PHF8→EXOC4 that distinction matters: the supported DNA join is elsewhere and the RNA is spliced across it, so a peptide built from the DNA cuts would be the wrong molecule.

## Which annotated coding frames are supported: none, for either junction

| junction | annotated CDS transcripts covering both retained bases | ordered pairs tested for frame | frame-compatible |
|---|---:|---:|---:|
| PHF8→EXOC4 | yes — 2 on one arm, 12 on the other (in the reverse-complement reading) | 24 | **0** |
| C19orf47–ZNF227 | **no** — no annotated CDS transcript covers both retained bases | 0 (not testable) | — |

So these are two different situations, and they should not be reported as one:

- **PHF8→EXOC4**: there *is* annotated coding sequence on both sides, and every ordered transcript pair fails the phase test. That is a negative result about the annotation, not an absence of annotation.
- **C19orf47–ZNF227**: there is **not enough annotated coding sequence to decide anything**. No transcript pair exists to test.

## Method

1. For each molecule, locate the junction in transcript orientation and fix the junction base position.
2. Translate all three frames. For each frame record the open stretch either side of the junction, the distance to the nearest upstream stop, and whether an in-frame ATG lies within the read — so an exploratory frame can never be mistaken for a supported one.
3. Digest in silico with trypsin (cleave after K or R unless the next residue is P), allowing up to **two missed cleavages**.
4. Keep peptides of **7–30 aa** that contain residues from both sides of the junction.
5. Test distinguishability against the normal human reference proteome: all three translated frames of the 104,760 GENCODE v37 coding transcripts (314,280 frames), comparing with **leucine and isoleucine treated as equivalent**.
6. Positive control: the previously reported FGFR3–TACC3 17-mer `GMGSMHGANETPSGRPR` (residues 800–816 of the reconstructed fusion ORF) run through the same digest.

## Results

| junction | distinct junction-spanning peptides (7–30 aa) | distinguishable from reference (L≡I) | also found in reference | length range | frames contributing | verdict |
|---|---:|---:|---:|---|---|---|
| **PHF8→EXOC4** | 7 | **6** | 1 | 7–19 aa | 0, 1, 2 | exploratory candidates exist; **no supported coding frame** |
| **C19orf47–ZNF227** | 6 | **6** | 0 | 10–25 aa | 0, 1, 2 | exploratory candidates exist; **no annotated coding sequence to decide a frame** |
| FGFR3–TACC3 (control) | 1 | **1** | 0 | 17 aa | 2 (documented) | control passes: the 17-mer is recovered by trypsin with ≤2 missed cleavages and is absent from the reference |

Three observations worth handing to a proteomics reader:

1. **The candidates are short and mostly carry missed cleavages.** That is expected when the open stretch either side is tens of codons: the junction often sits inside a tryptic peptide rather than at a clean cleavage boundary. Short + missed-cleavage peptides are harder to target than a clean 15–20-mer, so a search should treat them as a prioritised list rather than a set of assays.
2. **The distinguishability filter is doing real work**: 12 of the 13 candidates have no match in the reference proteome under leucine/isoleucine equivalence, and the one that does — an 11-mer at PHF8→EXOC4 — is exactly the kind of ordinary peptide the filter should keep out.
   Start-codon position is counted only inside the junction-containing open stretch, after the last upstream stop, so an ATG past a stop, or in another frame, is not reported as support.
3. **Frame choice is unresolved for both junctions, and it changes the answer.** The peptide list differs by frame; without an annotated coding frame or protein evidence there is no principled way to prefer one. Any search should cover all three frames and report which frame a hit would imply.

## What this is not

A predicted peptide is not a detected peptide. Nothing here shows translation, processing, HLA binding or presentation. The next step is exactly what was proposed: search the existing spectra against a database containing these junction sequences in all three frames, alongside the canonical proteome, with the FGFR3–TACC3 17-mer as the positive control.

Reproduce with [`scripts/splice_atlas/junction_tryptic.py`](../../scripts/splice_atlas/junction_tryptic.py); the per-peptide table (`junction-tryptic-peptides.tsv`) and summary live in `results/share-salisbury-v1/peptides/` on the analysis host, because they carry specimen-derived sequence.
