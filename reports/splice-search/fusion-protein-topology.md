# Is the FGFR3::TACC3 fusion a cell-surface protein, and is the TACC3 coiled coil outside the membrane?

**Short answers.** (1) **Yes, the canonical fusion is a cell-surface protein**: it keeps FGFR3's signal peptide, extracellular immunoglobulin domains and transmembrane helix, so it is a type I membrane protein that reaches the plasma membrane — and published work shows membrane trafficking is *required* for its oncogenic activity. (2) **No — the TACC3 coiled coil is intracellular.** What sits outside the cell is the FGFR3 ectodomain; the coiled coil is on the cytoplasmic side of the membrane, where it drives dimerisation and ligand-independent kinase activation.

Nothing here is a measurement on Ida's tissue. It is an annotation-plus-literature structural assessment, and the last section says what it does and does not license.

## What the junction does to the protein

From the CHM13 RefSeq annotation used throughout this report (longest-CDS transcript per gene):

| | FGFR3 | TACC3 |
|---|---|---|
| CDS | 2,436 bp = 812 codons (stop included) | 2,550 bp = 850 codons |
| Our junction | cut at **codon 804**, 26 bp before the CDS end | resumes at **codon ~583** |
| Retained | signal peptide, Ig-like domains I–III, transmembrane helix, juxtamembrane, split kinase, most of the C-terminal tail | from residue ~583 through the C-terminal coiled-coil/TACC domain |

So the fusion keeps **essentially the entire FGFR3 protein** — including the transmembrane helix and the complete kinase domain — and appends the TACC3 C-terminus starting just before the coiled coil (the TACC/TACC3 domain begins around residue 600). That is the same architecture as the classic glioblastoma fusion recorded in Reactome as **FGFR3(23–760)–TACC3(647–838)**, which is annotated in the **plasma membrane** compartment ([R-HSA-8853127](https://www.reactome.org/content/detail/R-HSA-8853127)).

Topology, therefore:

```
extracellular   [ FGFR3 signal peptide → IgI–IgII–IgIII ]        ← outside the membrane
membrane        [ FGFR3 transmembrane helix ]
cytoplasmic     [ FGFR3 kinase ] [ TACC3 coiled coil ]           ← inside, not outside
```

## Why the coiled coil is inside

The transmembrane helix belongs to FGFR3 and is retained, so everything fused after it is cytoplasmic by construction. The coiled coil's job is mechanical, not structural: it holds two kinase domains together so they phosphorylate each other without ligand. Published structure–function work puts the requirement at roughly **five coiled-coil heptads**, with disulfide bonding also contributing to stability ([Wang et al., Oncotarget 2023](https://www.oncotarget.com/article/28359/text/)). A coiled coil on the outside of a cell would have nothing to dimerise there; the fusion's constitutive activation comes from cytoplasmic dimerisation.

The same TACC3 segment also explains the non-receptor phenotypes: FT3 does **not** localise to the mitotic spindle but sequesters endogenous TACC3 away from it, producing mitotic defects ([Sarkar et al., Open Biology 2017](https://royalsocietypublishing.org/rsob/article/7/8/170080/69968/FGFR3-TACC3-cancer-gene-fusions-cause-mitotic)) — again a cytoplasmic, coiled-coil-mediated effect.

## Evidence that surface delivery matters

- **Trafficking is required for transformation.** F3T3 is N-glycosylated, matures through ER and Golgi, and only the plasma-membrane-localised pool forms oncogenic foci and drives ERK signalling; cytoplasmically restricted versions fail to transform ([Nelson et al., Oncotarget 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC6188140/)).
- **Surface expression is measurable.** The same work detects F3T3 at the cell surface by flow cytometry (roughly 30% of cells positive under their conditions), and surface signal falls with HSP90 inhibition ([HSP90-CDC37 chaperone paper, 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9077375/)).
- **Folding support is cytosolic.** HSP90–CDC37 handles the kinase; the ectodomain is handled by the secretory pathway — consistent with a single-pass type I receptor, not a secreted or extracellular-coil protein.
- **Compartment matters for function.** A nuclear-localised F3T3 construct is not oncogenic ([Picca et al., Cancers 2023](https://www.mdpi.com/2072-6694/15/5555)), so "surface, not just expressed" is the operative statement.

## What our own data add — and what they cannot

- The junction is inside the FGFR3 coding sequence in this annotation (26 bp before the stop), so no truncation of the kinase or transmembrane region is implied. The TACC3 side resumes upstream of the coiled coil.
- The fusion transcript is not a clean two-exon join: 13 TACC3 bases are normally **intronic**, and a 194-bp interval is excised ([derivative reconstruction](../../notes/april-paired-DNA.md)). That adds a few non-canonical residues at the seam; it does not remove the transmembrane helix or the coiled coil.
- **We have measured no protein.** The HLA class I immunopeptidomics delivery in hand was searched against the canonical proteome only and came without raw spectra, so it cannot report a junction peptide; a junction peptide would in any case prove *translation and presentation*, not that the intact protein reached the surface.
- Our earlier [coding-frame test](coding.md) covered the 28 linked candidates and deliberately did not include this control, and the generic RNA–DNA rule missed this splice. The structural statement above therefore rests on the separately reconstructed three-piece derivative model, not on the generic pipeline.

## What this does and does not imply for therapy

- **Antibody/ADC approaches** depend on the ectodomain being outside — which is true of FGFR3 here — but the ectodomain is **wild-type FGFR3**, so an FGFR3-directed ADC would not distinguish fusion from normal receptor. A truly fusion-specific surface reagent would need the junction itself to be extracellular, and it is not.
- **Degraders and stapled peptides** directed at the TACC3 coiled coil act **inside** the cell. That is consistent with the EML4–ALK precedent and with the idea of a coiled-coil binder, but it requires the compound to reach the cytoplasm and the fusion protein to turn over; neither is measured here.
- **Junction-directed T-cell or vaccine strategies** remain possible because the junction peptide is presented by HLA class I even though the intact protein is transmembrane — but that is exactly the measurement we cannot make from the current proteomics delivery.

**Non-claims.** No surface localisation, protein level, turnover, dependence or drug sensitivity was measured in this specimen. The erdafitinib non-response is not explained by this note. The breakpoint-to-domain mapping is annotation-based and would need protein-level confirmation (IHC, surface flow on a fresh preparation, or targeted MS on the junction).
