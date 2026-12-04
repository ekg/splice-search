# Could any of these junctions encode a protein?

[Report overview](README.md) · [Candidates](candidates.md) · [Genome](genome.md) · [Methods](methods.md)

**Short answer: the data give no support for a fusion protein, and they cannot exclude one.** Neither test below measures a peptide. They ask two narrower questions: does the observed cDNA carry an unusually long open reading frame across the junction, and does the junction join two annotated coding exons in the same frame?

## 1. Reading frames in the original molecules

Every molecule that supported one of the **32 recurrent RNA models with a compatible DNA link** was re-read from its original block FASTA (**175 distinct April molecules**, median 467 bases after the junction, minimum 136). The frozen bridge had to occur exactly once, so the junction position and the read's own 5′→3′ orientation are known per molecule.

| Measure | Observed | Same-read null | Reading |
|---|---:|---:|---|
| Open frame across the junction, ≥30 codons (best of 3 phases) | 49/175 (28.0%) | 3,267/10,492 (31.1%) | at or below chance |
| Open frame across the junction, ≥50 codons (best of 3 phases) | 23/175 (13.1%) | 1,609/10,492 (15.3%) | at or below chance |
| In-frame ATG upstream **and** ≥30 open codons downstream | 25/175 (14.3%) | — | compatible with, not evidence for, translation |
| Same test on the reverse-complement strand, ≥30 codons | 56/175 (32.0%) | — | no orientation preference |

The null is the **same read** evaluated at 60 random offsets, which controls for base composition and read length without assuming a random-genome model. Ten of the 32 models had at least one molecule with a ≥50-codon open frame; the largest single contribution was 10 of 28 molecules in one unlabelled trans model, against a 16.9% same-read null. With 32 models examined and no pre-specified candidate, that is not a finding after accounting for multiple comparisons.

A junction that creates a genuine in-frame fusion should sit well above its own read's null. None does. The measurements also cannot see a short peptide, a non-annotated ORF, or translation of a transcript that is not the one we sequenced.

## 2. Annotated coding frames

For the 28 linked models in the supported DNA tiers, we took the representative coupled cut, the retained base on each arm, and every RefSeq CHM13 transcript whose CDS covers that base **in the arm's reading direction**. Frame compatibility requires `(donor offset + 1) mod 3 = acceptor offset mod 3` for a donor and acceptor from different genes. Both global read orientations were tested, because the atlas's own exon labelling allows a reverse-complement reading; only one is biological per model, and only the ordered donor→acceptor pair is counted.

| Result | Models |
|---|---:|
| Any annotated exon covering a retained base | 11/28 |
| Exons on both arms | 6/28 |
| Same-direction exons on both arms | 2/28 |
| CDS transcripts on **both** arms (testable) | 2/28 |
| Ordered transcript pairs tested | 28 |
| **Frame-compatible transcript pairs** | **0** |

Both testable models fail this test: **PHF8 → EXOC4** tests 24 ordered transcript pairs across its 2 EXOC4-side and 12 PHF8-side coding transcripts and none is in frame, and the other model tests 4.

**Correction, added after the strand and molecule work: this CDS-offset result is superseded for PHF8 → EXOC4.** Translating the complete cDNA molecules themselves and matching the products to the parental proteins gives an unambiguous in-frame call that this test missed — PHF8 residues 1–123 (20 exact residues upstream) joined to EXOC4 from residue 587 (12 exact residues downstream), with 396 codons open to the first stop. The likely cause of the earlier miss is orientation: this test was written before the stored junction word was shown to be antisense to both genes while the molecules are already in transcript sense, so the CDS offsets were compared in the wrong reading. The C19orf47–ZNF227 verdict stands, but for a different reason — it is in frame with C19orf47 and then hits a stop seven residues into ZNF227, so the reading ends rather than continuing out of frame.

## What this does and does not change

- It does **not** retract any RNA observation. The split molecules, the exact bridges, the short-read hits and the DNA compatibility stand as reported.
- It does **not** support a fusion protein for C19orf47 → ZNF227: in-frame translation terminates seven residues past the junction.
- It **no longer excludes** one for PHF8 → EXOC4. The corrected reading gives PHF8(1–123)::EXOC4(587–end), ~519 aa. What remains unmeasured is the protein itself: no peptide, no ribosome, no localisation, no activity.
- Most of the 28 models are not testable this way: only 7 have a CDS on either arm, because the retained bases are intergenic, UTR, or antisense in RefSeq CHM13 at the representative cut. That is a property of the annotated cut, not proof that no coding transcript exists.
- Alternative equivalent cuts, GENCODE instead of RefSeq, unannotated isoforms, and 5′ truncation could all change an individual verdict. A peptide or ribosome-profiling experiment would answer the protein question directly; this analysis cannot.

[Per-model aggregate table](coding-summary.tsv) · [checksums and seals](coding-release.json). Row IDs in the public table are report-local; the mapping to frozen model IDs, coordinates and sequences stays in the host-private atlas.
