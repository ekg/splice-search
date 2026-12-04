# Could PHF8→EXOC4 and C19orf47–ZNF227 give tryptic peptides for a targeted search?

[Report overview](README.md) · [Coding test](coding.md) · [Existing material](existing-material.md)

**Short answer. PHF8→EXOC4 is an in-frame fusion and yields clean junction peptides worth searching. C19orf47–ZNF227 is in frame with its 5′ parent but stops seven residues past the junction, so it yields one short peptide and no full-length protein.** Both conclusions come from translating the actual cDNA molecules and matching the products to the parental proteins, not from frame arithmetic on annotated CDSs.

## The in-frame answers

**PHF8 → EXOC4** — junction between codons, in frame on both sides:

```
PHF8 (ENST00000413386.5) residues 1–123   |   EXOC4 (ENST00000253861.5) from residue 587
window:  LNLAFRAWTRKE|STIIVEKTVQDL
396 codons open to the first stop  →  predicted product ≈ 519 aa
```

Established by exact match, not assumption: 20 residues upstream identical to PHF8 protein at 104–123, 12 residues downstream identical to EXOC4 protein at 587–598. Reproduced in three of four molecules (the fourth is 5′-truncated before the matched region). Junction-spanning tryptic peptides in this frame:

| peptide | length | missed cleavages | distinguishable (L≡I) |
|---|---:|---:|---|
| `ESTIIVEK` | 8 | 0 | yes |
| `KESTIIVEK` | 9 | 1 | yes |
| `AWTRKESTIIVEK` | 13 | 2 | yes |

`ESTIIVEK` is the one to try first — fully tryptic at both ends, no missed cleavage.

**C19orf47 → ZNF227** — in frame with the 5′ parent, then termination:

```
C19orf47 residues 1–…   |   NYAISEL  STOP
window:  APRPRQTPRQGV|NYAISEL*PSPE
```

All four molecules agree: 20 residues upstream identical to C19orf47 protein at 34–53, then **seven residues into ZNF227 and a stop**, with no ZNF227 protein match downstream. The single junction-spanning tryptic peptide is `QGVNYAISEL` (10 aa, no missed cleavages, distinguishable), which ends at the stop. There is no full-length ZNF227 fusion protein here.

Both products are predicted translations. Neither has been observed.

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

## Why the annotated-frame test gave a different answer

An earlier test compared CDS offsets of annotated transcripts at the retained bases and concluded that no ordered pair was in frame for PHF8→EXOC4. **That result is superseded here**, and the reason matters: the test was written before the stored junction word was shown to be antisense to both genes while the molecules are already in transcriptional sense, so it compared phases in the wrong reading. Matching actual translation products to parental proteins is the stronger test and gives an exact 20/12-residue match across the junction. For C19orf47–ZNF227 the earlier verdict coincidentally stands, but the mechanism is a stop codon rather than a phase mismatch.

## Method

1. For each molecule, locate the junction in transcript orientation and fix the junction base position.
2. Translate all three frames. For each frame record the open stretch either side of the junction, the distance to the nearest upstream stop, and whether an in-frame ATG lies within the read — so an exploratory frame can never be mistaken for a supported one.
3. Digest in silico with trypsin (cleave after K or R unless the next residue is P), allowing up to **two missed cleavages**.
4. Keep peptides of **7–30 aa** that contain residues from both sides of the junction.
5. Test distinguishability against the normal human reference proteome: all three translated frames of the 104,760 GENCODE v37 coding transcripts (314,280 frames), comparing with **leucine and isoleucine treated as equivalent**.
6. Positive control: the previously reported FGFR3–TACC3 17-mer `GMGSMHGANETPSGRPR` (residues 800–816 of the reconstructed fusion ORF) run through the same digest.

## All three frames, for completeness

Because a reader may want to know what the non-coding frames would give: across all three frames there are 7 distinct junction-spanning peptides for PHF8→EXOC4 (6 distinguishable; the one that matches the reference proteome, an 11-mer, is an ordinary sequence and comes from a non-coding frame) and 6 for C19orf47–ZNF227 (all distinguishable). Those lists are exploratory and **not** what should be searched first — the in-frame peptides above take precedence.

## What this is not

A predicted peptide is not a detected peptide. Nothing here shows translation, processing, HLA binding or presentation. The next step is exactly what was proposed: search the existing spectra against a database containing these junction sequences in all three frames, alongside the canonical proteome, with the FGFR3–TACC3 17-mer as the positive control.

Reproduce with [`scripts/splice_atlas/junction_tryptic.py`](../../scripts/splice_atlas/junction_tryptic.py); the per-peptide table (`junction-tryptic-peptides.tsv`) and summary live in `results/share-salisbury-v1/peptides/` on the analysis host, because they carry specimen-derived sequence.
