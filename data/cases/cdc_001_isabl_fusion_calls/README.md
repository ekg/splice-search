Erik, here are our pipeline's fusion calls on the same specimens, for cross-checking against splice-search. There are two parts: (1) long reads, the Iso-Seq library, and (2) short reads, the femur FFPE Illumina library. Both support your FGFR3–TACC3 junction model.

## Summary

| Pair | Long: ctat-LR-fusion | Long: pbfusion | Short: STAR-Fusion | Short: FusionCatcher | Short: FuSeq |
|---|---|---|---|---|---|
| FGFR3→TACC3 | 448 | 464 | not called (3 raw split reads) | not called | not called |
| ACTN4→DPY19L3 | 53 + 11 | 49 | 14 | 7 split + 6 pairs | not called |
| PHF8→EXOC4 | 3 | – | – | – | – |
| PHF3→LINC01789 | 25 (6 isoforms) | – | – | – | – |
| FKBP15–RNF183 | 121 | 124 | – | – | – |
| RIF1–PSORS1C1 | 46 + 13 | 60 | – | – | – |
| GPM6B–LRRC17 | 26 (+ minor isoforms) | 26 | – | – | 5 |
| ATAT1–INPP5D | 19 | 19 | – | – | – |

Numbers are supporting reads; "–" means not called.

---

## 1. Long reads (PacBio Iso-Seq)

**Data and pipeline**
- Isabl analysis 415 (PACBIO-FUSION). Experiment `IID_H000058_T05_02_TR01`; PacBio run `m84286_260529_173316_s4`, so read IDs should match your molecules directly. Please confirm it is your April femur library.
- pbfusion 0.5.0: pbmm2 ISOSEQ alignment to GRCh38, GENCODE v37.
- ctat-LR-fusion with `--examine_coding_effect` (CTAT lib, GENCODE v37), long reads only.
- 531 merged calls: 42 called by both tools, 450 ctat-only, 39 pbfusion-only.
- Attached files (`long_reads/`):
  - `merged_fusion_calls.tsv`: both tools merged, one row per ctat isoform
  - `ctat-LR-fusion.fusion_predictions.abridged.tsv`
  - `pbfusion.breakpoints.groups.bed`
  - (The 448 supporting reads are not committed; ask for `FGFR3--TACC3_reads.fasta`.)

**FGFR3–TACC3: agrees with your 51 + 13 + 48 model**
- The junction in the reads is `...CTGCCCCCGGCCCCAC | GTGGGATGGGCAG | CATGCACGGTGCAAATGAGA...`.
  - The middle 13 bases match TACC3 intron 8 exactly at chr4:1,737,034–1,737,046.
  - The genome continues `...GCAG|GTGAGG` after them. That cryptic GT donor is spliced to the normal exon 9 acceptor at 1,737,241.
- So, as you found, no insertion is needed. Two places in the repo still describe one, from our earlier reading:
  - `notes/vaccine-target-junction.md` line 7: "reported 9-nt insertion".
  - `data/cases/cdc_001_architecture.json` line 18: `"junction_insertion": "9 nt untemplated; no microhomology either side"`. Both halves are contradicted: the extra bases are templated by TACC3 intron 8, and there is a 4-bp microhomology at the FGFR3 side (next bullet).
- The protein is unchanged: FGFR3 1–798 | RGMG | TACC3 583–838. The read translation has no stop codon and is in frame with TACC3 from aa 583.
- The FGFR3/intron boundary is ambiguous by up to 4 bp. FGFR3 ends `...CCCCAC` and the intron has `GCCAC` just before the 13-mer, a microhomology that fits your DNA join.
- The breakpoints ctat reports (chr4:1807242 / 1737232, `INCL_NON_REF_SPLICE`) are shifted by the aligner. Don't use them as exact coordinates; they are also why ctat left the coding-effect columns blank.

**Other candidates (ctat coding effect)**
- ACTN4→DPY19L3: INFRAME (ACTN4 CDS 1–170 → DPY19L3). The two DPY19L3 acceptors give the 53 + 11 reads.
- PHF8→EXOC4: INFRAME (PHF8 CDS 1–1341 → EXOC4 CDS 1735–2925).
- PHF3→LINC01789: non-coding partner. Its reads are split 12, 5, 3, 3, 1, 1 across the six isoforms.
- ATAT1–INPP5D: FRAMESHIFT.
- FKBP15–RNF183, RIF1–PSORS1C1 and GPM6B–LRRC17: no coding effect reported.

Please check whether these last four, called by both long-read tools, are among your 26 DNA-supported models.

---

## 2. Short reads (Illumina, femur FFPE RNA)

**Data and pipeline**
- Experiment `IID_H000058_T04_02_TR01` (CDC_001_FEMUR_T4_FFPE, library BG017836): 89M reads, mean read length 271.
- Callers: STAR-Fusion (Isabl analysis 349), FusionCatcher (354) and FuSeq (359).
- Attached files (`short_reads/`):
  - `star-fusion.fusion_predictions.abridged.coding_effect.tsv`
  - `STAR_Chimeric.out.junction.FGFR3_TACC3.tsv`: STAR's raw chimeric reads between FGFR3 and TACC3
  - `fusioncatcher_final-list_candidate-fusion-genes.txt`
  - `fuseq_fusions.tsv`

**FGFR3–TACC3: none of the three callers reports it**
- STAR's raw `Chimeric.out.junction` has only 3 split reads at the junction, from 2 distinct alignments. That fits your finding that a generic rule misses this splice.
- STAR places the junction at FGFR3 chr4:1,807,236 | TACC3 1,737,034, with a 4-bp repeat flag. That is the same junction as the long reads and the same microhomology.
- There are also 3 reads joining the end of FGFR3 exon 17 (1,806,934) to TACC3 exon 9 (1,737,241), skipping the FGFR3 exon-18 + 13-mer segment. Their alignments are identical, so they are probably one fragment. By annotation this join is out of frame. No long read supports it.

**Other candidates**
- ACTN4→DPY19L3 is the candidate the short reads support best.
  - STAR-Fusion and FusionCatcher put it at the same breakpoints as the long reads (chr19:38,647,907 → 32,477,522).
  - FusionCatcher labels it out of frame, while ctat-LR-fusion says in frame. They are probably using different DPY19L3 transcripts; I haven't checked which one is expressed.
- GPM6B→LRRC17 is called only by FuSeq, with 5 reads (chrX:13,938,507 → chr7:102,933,774).
- No short-read caller calls the rest.

All of these files are in this folder, next to this README.
