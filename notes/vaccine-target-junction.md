# Vaccine target from the FGFR3–TACC3 junction

**Written 2026-11-15.** Hypothesis note, not a validated target. Companion to
[`fusion-variant-architecture.md`](fusion-variant-architecture.md) and the design memo.

**Question:** is the fusion junction a usable vaccine antigen, and what exactly would the
antigen be?

---

## 1. Why the junction is the only candidate, and why it is a good one

The fusion protein is FGFR3 and TACC3 — both normal human proteins. The only non-self sequence
is at the join. In the collaborator case (CDC_001) that join is **FGFR3 1–798 | RGMG | TACC3
583–838**, and the four inserted residues come from a **9 nt untemplated insertion** — they are
not encoded in either parent gene and are not in the germline genome. That makes the epitope
non-self by construction, with no central tolerance to overcome.

A second point of design significance: the 4-residue insertion is **too small for an antibody
footprint** but irrelevant to a TCR, which reads a 9–11-mer of peptide bound to MHC. The property
that defeats the binder route is neutral here.

## 2. The design rule

**A candidate peptide must contain at least one residue from the untemplated insertion.**
Peptides lying wholly within FGFR3 or wholly within TACC3 are self-antigens: useless as vaccine
targets and a potential route to autoimmunity against FGFR3 or TACC3. Any candidate list that
includes flanking-only peptides is wrong.

## 3. The junction, and a verification requirement

Reconstructed from UniProt P22607 and Q9Y6A5:

```
... D S V F A H D L L P P A P | R G M G | S M H G A N E T P S G R P R E A K L ...
      786                   798   799 802  803
```

**Long peptide (primary antigen candidate): `VFAHDLLPPAPRGMGSMHGANETPS`** (fusion 788–812, 25 aa).

⚠️ **Verify against the case's `constructs_aa.fa` before synthesising anything.** This
reconstruction is from reference sequences; a one-residue difference in the junction
invalidates the peptide design.

## 4. What the enumeration shows — and the weakness

`scripts/junction_neoantigen_candidates.py` enumerates all junction-spanning 8–11-mers (39 for
9–11). Nonamers carrying at least three insertion residues:

| 9-mer | span | P2 | PΩ | GRAVY |
|---|---|---|---|---|
| `LLPPAPRGM` | 793–801 | L | M | 0.18 |
| `LPPAPRGMG` | 794–802 | P | G | −0.29 |
| `PPAPRGMGS` | 795–803 | P | S | −0.80 |
| `PAPRGMGSM` | 796–804 | A | M | −0.41 |
| `APRGMGSMH` | 797–805 | P | H | −0.59 |
| `PRGMGSMHG` | 798–806 | R | G | −0.83 |
| `RGMGSMHGA` | 799–807 | G | A | −0.46 |

**This is not an obviously strong class I epitope.** The FGFR3 side is proline-rich (`PPAP`), the
TACC3 side polar (`SMHG`), and anchor positions are poor for most common alleles. Coarse anchor
triage (heuristic, not prediction):

| Allele | Full-motif candidates | Read |
|---|---|---|
| A\*02:01 | 3 / 39 | worth testing; `LLPPAPRGM` (P2 = L, PΩ = M) is the lead |
| A\*01:01 | 0 / 39 | minimal-epitope route unlikely; rely on long peptide |
| A\*24:02 | 0 / 39 | as above |
| B\*07:02 | 0 / 39 | as above |

**Conclusion: the practical antigen is a long peptide, not a minimal epitope.** A 25-mer is
processed into whichever class I epitope the patient's alleles can actually present — removing
the need to guess the restricting allele — and supplies class II epitopes for CD4 help, where
binding is far more permissive (open groove, register shifting). This is the NeoVax-style design.

## 5. Delivery formats, fastest first

| Format | Time to first dose | Note |
|---|---|---|
| Long peptide + poly-ICLC (or Montanide) | GMP synthesis + IND / expanded access: months | Simplest; includes CD4 help; must be combined with checkpoint blockade — pembrolizumab gave **1/22 objective responses in osteosarcoma** (SARC028, PMID 28988646) |
| mRNA minigene (long peptide + MHC-I trafficking signal) | Weeks–months in an individualised neoantigen programme | Fastest personalised platform in existence; LNP biodistribution favours liver/spleen over lung metastases |
| DNA plasmid | Months | Cheapest manufacture, weakest immunogenicity |
| Peptide-loaded autologous DC | Months, bespoke | Strongest per-cell response, hardest logistics |

## 6. What must be true, in order

1. **Peptide binds the patient's HLA** — competitive binding or T2 stabilisation. Given the
   anchors above, this is a live risk, not a formality. **HLA type is a blocking prerequisite.**
2. **The junction is presented** — favourable: FGFR3 765–806 is intrinsically disordered
   (UniProt), and disordered segments are preferentially sampled by the DRiP pathway.
   Unfavourable: low transcript abundance in this case.
3. **Enough tumour expresses it** — fraction of malignant cells expressing the fusion (the
   case's CosMx data can answer this). This is the binding constraint on any antigen-directed
   approach.
4. **Antigen-presentation machinery intact** — HLA-ABC and B2M immunohistochemistry. B2M loss is
   common escape and would void the approach.

## 7. Honest limits

- Nothing here is evidence of presentation or immunogenicity. Predictions are triage only.
- The case's fusion appears absent at diagnosis and low-level at relapse on short reads, and may
  be spatially heterogeneous. An antigen-directed approach against a minority population cannot
  control the tumour.
- Osteosarcoma is immunologically cold; a vaccine alone is not a treatment plan.
- Every F3T3 junction is patient-specific, so the antigen is bespoke even though the platform is
  not.

## 8. How to run

```bash
# authoritative ORF (preferred)
python3 scripts/junction_neoantigen_candidates.py \
    --fasta constructs_aa.fa --record observed --insertion RGMG \
    --lengths 9,10,11 --alleles 'A*02:01,A*01:01' --out candidates

# or reconstruct from reference sequences
python3 scripts/junction_neoantigen_candidates.py \
    --reconstruct fgfr3.fa:1-798 tacc3.fa:583-838 --insertion RGMG --out candidates
```

Emits `<out>.tsv` (annotation) and `<out>.fasta` (for NetMHCpan). Then, in order: BLAST each
peptide against the human proteome; run NetMHCpan/MixMHCpred/BigMHC; measure binding
experimentally; ELISPOT on donor or patient PBMCs.

## 9. Sources

- Zhan et al. 2024, iPSC-derived CTLs targeting FGFR3–TACC3 in osteosarcoma (PMID 39306889) —
  preclinical; the only F3T3-directed cytotoxic evidence in this tumour type.
- SITC 2025 abstract 939, junction neo-peptide discovery for a *different* F3T3 junction
  (DOI 10.1136/jitc-2025-SITC2025.0939) — template for the pipeline, not transferable sequence.
- SARC028, pembrolizumab in advanced sarcoma (PMID 28988646) — 1/22 osteosarcoma responses.
- UniProt P22607 (FGFR3), Q9Y6A5 (TACC3) — sequence and disorder annotation.
- Case architecture: `github.com/ivazquez/cdc_001` @ `6d07e24` — unpublished internal data.
