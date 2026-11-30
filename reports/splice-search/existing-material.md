# Going back to material we already had

[Report overview](README.md) · [Candidates](candidates.md) · [Genome](genome.md) · [Coding](coding.md) · [Methods](methods.md)

Two analyses were run **after** the frozen report, on data already in hand. Neither adds a specimen; both were started because the contributed Arriba tables — used before only as DNA-model context — turned out to contain gene-pair calls for our named RNA candidates.

## 1. A tumour-specific chr19 DNA join that our census missed

The Arriba tables call **C19orf47–ZNF227** at high confidence in both Personalis lung nodules (4+3 and 2 split reads at reported exon/splice boundaries). Testing the caller's exact reported bases in the April femur WGS found nothing; widening to ±50 kb around the two loci found the junction about 1.3 kb away.

| Step | Front | Tumour (femur WGS) | Matched blood |
|---|---|---:|---:|
| Caller-nominated coordinates, ±600 bp, 102,688 reads examined | 13 pairs | **0** templates | **0** templates |
| ±50 kb around both loci | 2 windows | **51** split templates | **0** |
| Refined cut, ±600 bp (both ends recorded privately) | 1 pair | **51 split, 77 mate-pair, 94 distinct** | **0 split, 0 mate-pair** |
| Clipped read bases checked against the partner reference | 53 | **24 exact matches** | — |

One additional template supports a 3-bp microhomology-consistent alternative cut. The two loci are ~3.9 Mb apart on chromosome 19 and joined with opposite orientation, matching the blind RNA model's `strand_switch_cis` geometry. **Exact breakpoint coordinates stay in the host ledger**; this report carries counts only. [Counts](existing-material-summary.tsv) · [checksums](existing-material-release.json).

**This is a targeted, hypothesis-driven test, not part of the frozen census.** It is not added to the 741 supported models and changes no DNA tier. The 24/53 clip-verification rate and the ~1.3 kb offset from the caller's reported bases (Arriba reports exon/splice boundaries, not the DNA break) are recorded in the private ledger, not resolved here.

**What it says about the census.** This junction has 94 supporting templates in the same BAM the census read, yet it is absent from all 22,441 recurrent split models and 6,791 recurrent mate cells. The likely reason is the ZNF cluster's repeat content failing the census's unique-placement and graph-split requirements. So the 741 is a **floor with a demonstrated failure mode**, not a ceiling: at least one genuine, blood-negative, base-resolved junction sits outside it. It also gives C19orf47–ZNF227 a plausible DNA explanation after the earlier report recorded none.

## 2. The 10x libraries: a platform replication, and why its negatives are weak

The two lung nodules were also sequenced with 10x Multiome 3′ GEX — different chemistry, same lesions. Scanning all **109,791** frozen family words with the identical assay (exact both-strand, every matching base Q20, one vote per fragment):

| Library | Fragments (QC) | Families hit | Models hit | Also hit by Personalis WTS for that nodule | Hit here only |
|---|---:|---:|---:|---:|---:|
| 10x nodule A | 357,810,196 (350,080,684) | 1,506 | 1,531 | **369** | 1,162 |
| 10x nodule B | 377,563,843 (369,665,177) | 1,341 | 1,361 | **362** | 999 |
| Personalis S10 (for comparison) | 109,902,518 | — | — | — | 975 (WTS only) |

**C19orf47 → ZNF227: 0 fragments in both 10x libraries**, despite the diverse WTS hits in S10 and the DNA junction above.

That negative is close to uninformative, and the reason matters more than the number: 10x 3′ GEX reads are primed from the poly-A end, so a junction internal to a transcript is captured only when it happens to lie within the ~90–150 bases at the 3′ end of that molecule. A junction can therefore be abundantly expressed and still produce zero 3′ GEX fragments. The low cross-platform overlap (24–27% of models) is consistent with that, not with poor reproducibility of the sequences themselves.

What the scan does show: ~1,500 distinct junction families can be recovered from a fresh, differently-prepared library of the same nodules with an assay designed for WGS-style fragments — so the sequences are not artefacts of one library's chemistry. What it cannot do is turn non-detection into evidence of absence.

## Where this leaves the candidates

| Candidate | Before | Now |
|---|---|---|
| **C19orf47 → ZNF227** | reproducible RNA, no DNA model | RNA **and** a tumour-specific, blood-negative chr19 join at base resolution — outside the frozen census |
| **PHF8 → EXOC4** | splice-compatible DNA geometry | unchanged; the caller's PHF8–EXOC4 rows had 0 split reads and different coordinates from our model |
| All others | as reported | unchanged |

The DNA result strengthens one candidate's genomic plausibility and demonstrates a census limitation. It does not make the RNA a validated transcript, does not establish a protein (see the [coding test](coding.md)), and does not bear on the other lesions' genotypes — the Arriba call and this DNA junction come from different lesions at nearly the same locus.
