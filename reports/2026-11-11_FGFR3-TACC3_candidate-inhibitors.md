# FGFR3–TACC3: candidate inhibitors for experimental investigation
**Search date: 11 November 2026.** Sources queried that day: PubMed/Europe PMC (API), ClinicalTrials.gov API v2 (study records, status, why-stopped), openFDA drug labels, Federal Register, Semantic Scholar (conference abstracts), publisher/ASCO/AACR pages where accessible. Trial status and regulatory status are as of that date.

**Nomenclature (confirmed).** The fusion partner is **TACC3** (transforming acidic coiled-coil containing protein 3; NCBI Gene 10460; 4p16.3). **TAC3** (NCBI Gene 6866; 12q13.3) is tachykinin precursor 3 / neurokinin B and is unrelated. Older papers and some databases contain the strings "FGFR3-TAC3", "TACC3s" and "F3T3"; all refer to FGFR3–TACC3. Throughout, "F3T3" = FGFR3–TACC3.

**Evidence labels used below:** **[A]** peer-reviewed, independent, with denominators or with endogenous-model plus genetic validation; **[B]** peer-reviewed but single-study, engineered-model, or small-n; **[C]** conference abstract, case report, press release, or vendor data; **[H]** my hypothesis/inference. No retraction notices appeared on the PubMed records retrieved for the primary papers cited.

---

## 1. Recommendation (short version)

**The shortlist is not the list of approved FGFR inhibitors.** Screening F3T3 models with any pan-FGFR inhibitor will "work" in engineered systems; the discriminating questions are (i) whether the effect is separable from lineage-matched, fusion-negative cells, (ii) whether it occurs at unbound concentrations that humans actually achieve, and (iii) whether drug reaches non-enhancing brain tumour.

**Five leading compounds for both purposes:** **erdafitinib, pemigatinib, futibatinib, vepugratinib (LY3866288/LOXO-435), fexagratinib (AZD4547)**.
**Three justified alternatives:** **dabogratinib (TYRA-300)**; a **TACC3-directed degrader (KHS-C4 / SNIPER(TACC3)-11 class)**; and a **rational bypass combination (FGFRi + SRC or FGFRi + ERBB3/EGFR)**.

**Laboratory ranking (best first).** GBM: erdafitinib ≈ pemigatinib > fexagratinib > futibatinib > vepugratinib. Extracranial: erdafitinib ≈ vepugratinib > futibatinib > pemigatinib > fexagratinib. The single most useful *mechanistic* probe is a covalent compound (futibatinib) paired with a reversible one, plus an FGFR3-selective compound to test isoform dependence.

**Clinical-translation ranking.** Extracranial (urothelial): erdafitinib > vepugratinib > dabogratinib > futibatinib > pemigatinib. GBM: erdafitinib > pemigatinib > fexagratinib > futibatinib; the FGFR3-selective agents cannot currently be ranked for CNS disease because no brain-exposure data exist.

**Three caveats that dominate the ranking.**
1. **F3T3-specific clinical benefit is real but modest and inconsistent.** Dedicated GBM trials read out at ORR 8% (pemigatinib, n=74) [C], 8% (fexagratinib, n=12) [A], and ~10% by IRC (erdafitinib, n=30 high-grade glioma, 24 F3T3) [C], while a small erdafitinib run-in reported 2 responses among 5 evaluable patients [C]. Small basket subsets (FIGHT-207 CNS: 3/13) [A] over-state what the dedicated trials delivered.
2. **Biochemical potency against FGFR3 is not evidence of F3T3 tumour activity.** Infigratinib is the cautionary case: nanomolar enzyme potency, but a phase 2 glioma trial with ORR 3.8% and median PFS 1.7 months [A], and a phase 0 study reporting limited tumour penetration and poor target modulation [C].
3. **No published unbound brain/tumour Kp,uu exists for erdafitinib, pemigatinib, futibatinib, vepugratinib or dabogratinib.** Every CNS claim in this document is therefore clinical-outcome inference, not exposure proof.

---

## 2. The biological target

### 2.1 Genomic origin and detection
- **Origin.** Recurrent translocation at **4p16.3**, where *FGFR3* and *TACC3* lie ~70 kb apart, so the rearrangement is often a small intragenic deletion/inversion rather than a cytogenetically visible translocation. First described in glioblastoma (Singh et al., *Science* 2012; DOI 10.1126/science.1220834) and in bladder cancer together with the alternative **FGFR3–BAIAP2L1** t(4;7) fusion (Williams et al., *Oncogene* 2012; PMC3554204).
- **Detection consequence.** Because the genes are 70 kb apart, **FISH is unreliable**; the discovery screen used RT-PCR across the junction with Sanger confirmation, and genomic breakpoints differ even when the transcript is identical (Di Stefano et al., *Clin Cancer Res* 2015; DOI 10.1158/1078-0432.CCR-14-2199, PMID 25609060). DNA-panel calling of F3T3 is therefore breakpoint-dependent and prone to false negatives; RNA-based NGS or junction RT-PCR is preferred. **ctDNA is a poor substitute**: in the FOENIX programme, tissue-known FGFR3 fusions were detected in ctDNA in only 11% of cases (Goyal et al., *Ann Oncol* 2025; DOI 10.1016/j.annonc.2024.12.001 — see also DOI 10.1016/j.annonc.2024.11.006 for the ctDNA analysis). FGFR3 immunohistochemistry with an N-terminal antibody is ~100% sensitive but has poor positive predictive value (~25% in one series), so it is a screening aid only (review: Picca et al., *Cancers* 2023; DOI 10.3390/cancers15235555).

### 2.2 Frequency in the two focus lineages (and elsewhere)
| Setting | Frequency | Source |
|---|---|---|
| IDH-wildtype GBM | ~2.9% of GBM (17/584 FGFR–TACC); 3.5% of IDH-WT grade II/III gliomas | Di Stefano 2015 [A] |
| IDH-wildtype GBM (MSK cohort) | 4.1% of 906 | Mata et al., *Acta Neuropathol Commun* 2020; DOI 10.1186/s40478-020-01058-6 [A] |
| IDH-wildtype GBM (Korean series) | 5.0% of consecutive cases (25) | Bae et al., *Biomedicines* 2024; DOI 10.3390/biomedicines12010150 [B] |
| Urothelial carcinoma | ~5% of bladder tumours/cell lines (4/43 lines); ~15% of FGFR-*altered* UC in a pooled series | Williams 2012 [B]; Song et al., *Pharmacol Res* 2025; DOI 10.1016/j.phrs.2025.107968 [C-level pooled analysis] |
| Other | NSCLC ~0.5%, oesophageal SCC 1.4–2.1%, cervical ~1.9%, HNSCC ~3.7%, rare nasopharyngeal | summarised in AACR abstract B120, 2025 (DOI 10.1158/1535-7163.TARG-25-B120) [C] |

### 2.3 Breakpoint variants and retained domains
- **FGFR3 side.** The fusion transcript almost always retains the signal peptide, the entire extracellular domain (three Ig-like loops), the transmembrane domain and the **complete tyrosine kinase domain**; the C-terminal ~45 residues are replaced (RT112 reference fusion = FGFR3 aa 1–760 joined to TACC3 aa 648–838) (Lombardi et al., *Oncotarget* 2017; PMC5732698 [A]).
- **TACC3 side.** Variable, but the **coiled-coil domain is always retained**. Systematic deletion mapping shows TACC3 exons 11–12 are dispensable, whereas **exons 13–16 are required**, and the minimal active unit is **five heptads of exon 13 plus exons 14–16**; a disulfide bond stabilises the fusion (Wang et al., *Oncotarget* 2023; DOI 10.18632/oncotarget.28359, PMID 36780330 [A]).
- **Clinically observed transcripts** include FGFR3 ex17–TACC3 ex6, ex8, ex10, ex11 and FGFR3 ex18 variants; 12 distinct isoforms were reported in one screen, and genomic breakpoints were unique in all nine cases sequenced (Di Stefano 2015 [A]). **Consequence:** breakpoint identity is a candidate response modifier (see §2.6) and should be recorded in every experiment and trial cohort.

### 2.4 Activation mechanism
1. **Coiled-coil–driven dimerisation** of the TACC3 moiety forces receptor proximity → trans-autophosphorylation → constitutive, **ligand-independent** kinase activity; disulfide bonding stabilises the dimer (Wang 2023 [A]).
2. **Membrane delivery is required** for transformation: forcing nuclear localisation or deleting the signal sequence abolishes oncogenicity, and **ERK signalling is required** downstream (Nelson et al., *Oncotarget* 2018; PMID 30344944 [A]).
3. **Ligands still amplify** the signal (FGF1 enhances fusion-driven phosphorylation), so "ligand-independent" ≠ "ligand-insensitive" (Lombardi 2017 [A]).
4. **Chaperone addiction.** The fusion binds HSP90/CDC37 ~4-fold more than wild-type FGFR3; HSP90 inhibition depletes the mature glycosylated species and causes ubiquitin-dependent degradation (Li et al., *Mol Ther* 2022; DOI 10.1016/j.ymthe.2022.02.009 [A]; earlier: Acquaviva et al., *Mol Cancer Res* 2014; DOI 10.1158/1541-7786.MCR-13-0609 [A]).
5. **Regulation by tyrosine phosphorylation** extends beyond the receptor itself: F3T3 is hyper-phosphorylated on additional sites relative to ligand-stimulated wild-type FGFR3, with preferential MAPK output (Nelson et al., *Mol Cancer Res* 2016; PMC4860128 [A]).

### 2.5 Subcellular localisation and downstream dependencies
- **Localisation:** plasma membrane and secretory pathway (required), plus a **nuclear pool** and **mitotic-spindle-pole** localisation conferred by TACC3 (Singh 2012; Lombardi 2017). TACC3 is a mitotic spindle/centrosome protein, so the fusion carries a mitosis-adjacent function that wild-type FGFR3 does not have.
- **Signalling:** ERK/MAPK is the dominant and required output; SRC is constitutively activated in F3T3-expressing cells and mediates intrinsic resistance (Lima et al., *Int J Mol Sci* 2020; DOI 10.3390/ijms21093214 [A]); STAT3 activation is reported (Li et al., *Front Oncol* 2025; DOI 10.3389/fonc.2025.1560008 [B]); PI3K–AKT engagement is **conditional on co-existing PIK3CA mutation** in cervical models (Ueda et al., *Oncogenesis* 2018; DOI 10.1038/s41389-017-0018-2 [B]).
- **Metabolism (a genuinely fusion-linked dependency):** F3T3 phosphorylates **PIN4 at Y122**, driving peroxisome biogenesis and a ROS signal that activates PGC-1α and oxidative phosphorylation; F3T3 cells become dependent on mitochondrial respiration and sensitive to mitochondrial inhibitors (Frattini et al., *Nature* 2018; DOI 10.1038/nature25171 [A]).
- **Genetic dependence:** CRISPR-Cas13a knockdown of the fusion transcript reduces bladder cancer proliferation in vitro and in vivo (Wang et al. 2024; PMC11664097 [B]) — a useful positive control for any pharmacological claim.

### 2.6 What differs from wild-type FGFR3 — and why that is a therapeutic opening
| Feature | Wild-type FGFR3 | FGFR3–TACC3 | Exploitable? |
|---|---|---|---|
| Activation | FGF ligand + HSPG; autoinhibited | Constitutive coiled-coil dimer; ligand-independent, ligand-amplifiable | Ligand traps/anti-FGF antibodies predicted useless [H]; dimer interface itself is a target |
| C-terminus | Intact | Replaced by TACC3 | Neo-junction peptide is intracellular (MHC-I neoantigen hypothesis only) [H] |
| Kinase output | Physiological, restrained | Promiscuous phosphorylation, ERK-biased | MEK/ERK co-targeting; but MEK inhibitors have limited single-agent CNS activity |
| Chaperone | Normal | HSP90/CDC37-addicted | **Fusion-selective degradation** (HSP90i, degraders) |
| Localisation | Surface | Surface + secretory + nuclear + spindle pole | Mitotic/TACC3 dependencies; taxane combination |
| Metabolism | OXPHOS normal | OXPHOS-addicted, ROS-dependent | Mitochondrial inhibitors (narrow therapeutic index) |
| Extracellular domain | Intact | **Intact** | Antibody/ADC accessible — AMB302/GR1017 (anti-FGFR3–topo-I ADC) produced regression in F3T3 bladder and survival benefit in orthotopic F3T3 GBM PDX (AACR abstract 2634, 2023; DOI 10.1158/1538-7445.AM2023-2634) [C] |

### 2.7 Does variant, lineage, co-alteration or prior therapy change sensitivity?
- **Variant:** yes, biologically. Breakpoint determines activity: transcripts lacking TACC3 exons 13–16 fail to transform, and the shortest exon-14 variant is reported as inactive despite being in-frame (Wang 2023 [A]; Wang thesis, eScholarship 7k12s9z5 [C]). **No clinical study has tested variant-stratified response** — a genuine gap.
- **Lineage:** yes, pharmacologically and clinically. Engineered NIH3T3 vs telomerase-immortalised urothelial cells give different phenotypes for the same fusion (Lombardi 2017 [A]). Clinically, urothelial F3T3 responds to FGFR inhibitors at meaningful rates, whereas GBM responses are rare and short (see §3).
- **Co-alterations:** PIK3CA mutation converts FGFR dependence into FGFR+AKT dependence in cervical F3T3 models (Ueda 2018 [B]); in GBM, F3T3 co-occurs with TERT promoter mutation (~90% in FIGHT-207's F3T3 patients), CDK4 (~19%) and MDM2 (~10%) amplification, and is largely mutually exclusive with EGFR amplification and IDH mutation (Mata 2020 [A]; Gött & Uhl review, *IJMS* 2022; DOI 10.3390/ijms23158675 [B]). PTEN deletion occurred in 30% of RAGNAR high-grade gliomas (CTNI-64 [C]).
- **Prior therapy / line of therapy:** in TARGET, **all three patients progression-free at 6 months were treated at first recurrence**, and they remained progression-free 14–23 months (Picca et al., *Neuro-Oncol Adv* 2024; DOI 10.1093/noajnl/vdae068 [A]). This is the strongest signal in the glioma dataset and argues for early-line testing rather than last-line salvage.

### 2.8 F3T3 vs FGFR3 point mutations vs other FGFR fusions
- **FGFR3 point mutations** (S249C, R248C, Y373C, G370C) are extracellular-domain disulfide/contact mutants that signal from the surface, are the dominant FGFR3 alteration in UC, and are the basis of erdafitinib's UC approval. Fusions are a **minority** of FGFR3-altered UC (~15% in one pooled analysis [C]). Response comparisons are contradictory: one pooled literature analysis finds fusion-enriched responses (Song 2025 [C]), whereas a 32-patient institutional series reported poorer response in fusion patients (Noeparast et al., *Cancer Commun* 2024; DOI 10.1002/cac2.12602 [B]). **Do not assume fusion = better.** The honest statement is: *fusion-specific response estimates in UC rest on denominators of ~4–11 patients and disagree.*
- **Other FGFR fusions** (FGFR2–BICC1 in cholangiocarcinoma, FGFR1–TACC1 in glioma, FGFR3–BAIAP2L1 in bladder): the cholangiocarcinoma experience proved that fusion-defined efficacy is real and that covalent inhibitors extend durability, but it also showed that **response magnitude is fusion- and lineage-specific** (futibatinib ORR 41.7% in FGFR2-fusion iCCA, Goyal et al., *NEJM* 2023; DOI 10.1056/NEJMoa2206834 [A]) — none of that transfers numerically to F3T3. FGFR3–BAIAP2L1 is a coiled-coil-mediated dimer like F3T3 and is grouped with it in UC eligibility criteria, but has far less data.

---

## 3. Evidence table

Two linked tables share the compound column; read them together. "NR" = not reported in accessible sources. Potency values are **not** interchangeable across assays: enzyme IC50 (recombinant kinase, ATP at Km) < cellular GI50 (varies with serum, exposure time, and whether the fusion is endogenous).

### 3A. Mechanism, direct evidence, potency, model relevance

| Compound | Mechanism / selectivity / binding | Direct evidence in F3T3 models or patients | Potency (assay context) | Model relevance |
|---|---|---|---|---|
| **Erdafitinib** (JNJ-42756493; BALVERSA) | Pan-FGFR1–4, reversible ATP-competitive; also lysosomotropic (prolonged PD) (Perera 2017, DOI 10.1158/1535-7163.MCT-16-0589) | GSC line GIC-1123 (endogenous F3T3) growth inhibition and xenograft response at 12 mg/kg (Di Stefano 2015 [A]); 2 GBM patients in the phase 1 dose-escalation (Di Stefano 2015); dedicated F3T3 phase 2 run-in: 1 CR, 1 PR, 2 SD, 1 PD of 5 evaluable (CTNI-61, *Neuro-Oncology* 2025 [C]); RAGNAR HGG n=30 (24 F3T3), ORR 10% IRC (CTNI-64 [C]) | Low-nM against FGFR1–4 (enzyme); **cellular IC50 1.55 nM (GIC-1123) and 3.03 nM (F3T3 mouse astrocytes)** (Di Stefano 2015) | Endogenous human GSC + engineered astrocytes + orthotopic PDX; UC lines RT112/RT4 also endogenous |
| **Pemigatinib** (INCB054828; PEMAZYRE) | FGFR1–3 selective, reversible; FGFR4 30× weaker (Liu et al., *PLoS One* 2020; DOI 10.1371/journal.pone.0231877) | FIGHT-207 CNS subset n=13 (9 F3T3, 10 GBM): 3 responses incl. **1 CR with DOR 15.9 months** (Spanggaard et al., *Oncologist* 2025; DOI 10.1093/oncolo/oyaf272 [A]); FIGHT-209 cohort A GBM n=74: **ORR 8%, PFS6 17%** (Franceschi et al., ASCO 2025 abstr 2003 [C]); GBM case report with PR at 3 months (Liu et al., *Neuro-Oncol Adv* 2024; DOI 10.1093/noajnl/vdae072 — **a correction exists**, DOI 10.1093/noajnl/vdae116) [C] | **Enzyme IC50 FGFR1 0.4 / FGFR2 0.5 / FGFR3 1.0 nM**; FGFR4 30 nM | Endogenous clinical F3T3 GBM (trial + case); no published F3T3-specific cell-line IC50 |
| **Futibatinib** (TAS-120; LYTGOBI) | Pan-FGFR1–4, **covalent** to P-loop cysteine; active against gatekeeper mutants; some SRC cross-reactivity reported for this chemotype (Qu et al., *Commun Chem* 2022; DOI 10.1038/s42004-021-00623-x) | No F3T3-specific cohort; phase 1 dose expansion included CNS tumour responses among mixed FGFR alterations (Meric-Bernstam et al., *Cancer Discov* 2022; DOI 10.1158/2159-8290.CD-21-0697 [A]) | Low-nM enzyme IC50 across FGFR1–4; covalent so IC50 is time-dependent | Extrapolated only. Its value is mechanistic (irreversible arm) and resistance coverage |
| **Fexagratinib** (AZD4547) | FGFR1–3 selective, reversible (Gavine et al., *Cancer Res* 2012; DOI 10.1158/0008-5472.CAN-11-3034) | **TARGET (NCT02824133), n=12 all F3T3 HGG: 1 PR (8%), 5 SD, PFS6 25%, median PFS 1.4 months, 3 patients PFS 14–23 months** (DOI 10.1093/noajnl/vdae068 [A]); preclinical F3T3 GSC sensitivity <10 nM (reviewed in Picca 2023) | Cellular GI50 3–5 nM in FGFR-dependent lines (Gavine 2012; different lineages) | Best-characterised **clinical** F3T3 glioma dataset with a brain-penetrant chemotype |
| **Vepugratinib** (LY3866288; LOXO-435) | **FGFR3-selective, covalent**; FGFR3 0.3 nM, V555M 1.1 nM, FGFR2 19.7 nM, FGFR1 108 nM (Lilly data; [C] vendor) | RT112 (endogenous F3T3, urothelial) cellular IC50 ~15 nM [C]; clinical responses reported in FGFR3-fusion patients within a mixed mutation/fusion mUC population (FORAGER-1; Iyer et al., ASCO 2025 abstr 662 [C]) | See left; **do not equate RT112 GI50 with GBM potency** | Endogenous F3T3 urothelial line; **no GBM model data located** |
| **Dabogratinib** (TYRA-300) | FGFR3-selective, **gatekeeper-agnostic**, oral (Starrett et al., *Mol Cancer Ther* 2026; DOI 10.1158/1535-7163.MCT-25-0783 [B]; Ann Oncol 2022 abstr 462P [C]) | F3T3-specific preclinical data not itemised in accessible text; clinical PR rate 54.5% (n=11, ≥90 mg) in FGFR3-altered mUC [C, press/OncLive] | FGFR3-selective (fold-selectivity vs FGFR1/2/4 claimed, vendor) [C] | Urothelial only; no CNS data |
| **TACC3-directed degrader** (SNIPER(TACC3)-11; KHS-C4 PROTAC) | TACC3 ligand (KHS101-derived) + cIAP (SNIPER) or E3 ligase (PROTAC) → **degradation of the fusion protein**, sparing wild-type FGFR3 | SNIPER(TACC3)-11 reduced F3T3 in RT4 cells, cIAP-dependent, sparing WT FGFR3 (Shibata et al., *Bioorg Med Chem Lett* 2022; DOI 10.1016/j.bmcl.2022.128584 [B]); KHS-C4 degraded F3T3 at low nM, killed fusion-positive but not fusion-negative cells (AACR abstr B120, 2025 [C]); follow-up abstract reports regression and taxane sensitisation (AACR abstr B041, 2026 [C]) | Low-nM degradation (abstract-level) [C] | Endogenous F3T3 urothelial cells; in vivo emerging. **Not commercially available** |
| **HSP90 inhibitors** (ganetespib, onalespib, 17-AAG) | HSP90/CDC37 client depletion → loss of mature F3T3 | Ganetespib depleted F3T3 and regressed F3T3 bladder xenografts (Acquaviva 2014 [A]); onalespib/17-AAG degraded mature F3T3 with unchanged mRNA (Li 2022 [A]) | Cellular potency depends on HSP90 affinity, not FGFR3 | Endogenous and engineered F3T3; **poor clinical tolerability and no CNS success** |

### 3B. Exposure, brain delivery, clinical evidence, resistance, limitations, access

| Compound | Human exposure and unbound fraction | Brain delivery (strength of evidence) | Clinical evidence (tumour, eligibility, responses/denominators) | Resistance | Limitations | Research access |
|---|---|---|---|---|---|---|
| **Erdafitinib** | 8 mg QD: Cmax 1,399 ng/mL, Cmin 936 ng/mL; **fu 0.3%** (99.7% bound, mainly AAG) → **unbound Cmax ≈ 9 nM, Cmin ≈ 6 nM** (derived here from label values; assumes no active transport) | **No Kp,uu published.** GBM compassionate-use case: no objective response, growth deceleration, 5.5 months on drug (Cabezas-Camarero et al., *Neuro-Oncol Adv* 2024; DOI 10.1093/noajnl/vdae139 [C]); RAGNAR ORR 10% in HGG; paediatric CNS case series with mixed outcomes (Stepien et al., *Pediatr Blood Cancer* 2024; DOI 10.1002/pbc.30836 [C]). Evidence for **functional but sub-maximal** CNS activity | UC: BLC2001 ORR 40% (n=99) (Loriot et al., *NEJM* 2019; DOI 10.1056/NEJMoa1817323 [A]); THOR cohort 1 OS 12.1 vs 7.8 months (n=266) (Loriot et al., *NEJM* 2023; DOI 10.1056/NEJMoa2308849 [A]). **Fusion subgroup 4/11 responders (36%)** in BLC2001 [B, secondary source] — contradicted by a small series reporting poor fusion responses [B] | Gatekeeper **V555M**, molecular-brake **N540K**, V553L/M, E587Q; PI3K–mTOR (TSC1/2, PIK3CA, PTEN, NF2) in 52%; EGFR bypass (Facchinetti et al., *Cancer Discov* 2023; DOI 10.1158/2159-8290.CD-23-0727 [A] — UC generally, not F3T3-resolved) | Hyperphosphatemia, stomatitis, nail changes, **central serous retinopathy** (1 DLT in the glioma run-in); very high AAG binding → free fraction may fall in inflammation; 59-h effective half-life | Approved (UC); widely sold as research compound by vendors [C, verify identity/purity] |
| **Pemigatinib** | 13.5 mg QD: Cmax 236 nM, AUC 2,620 nM·h; **fu 9.4%** → **unbound Cmax ≈ 22 nM, average ≈ 10 nM** (derived here) | **No Kp,uu published**, but a **15.9-month CR in GBM** is the strongest single-piece evidence of functional intracranial activity in this field [A]; grade ≥3 TEAEs 77% in the CNS subset | CNS: 3/13 responses (FIGHT-207) [A]; GBM: **ORR 8% (6/74), PFS6 17%, OS12 48%**, futility boundary (>28%) not met, recruitment stopped (FIGHT-209, NCT05267106) [C]; UC: ORR ~24% in FGFR3-altered cohort A (FIGHT-201) [A] | Not F3T3-specific; class mechanisms apply | Two schedules in use (continuous 13.5 mg vs 2-weeks-on/1-off); hyperphosphatemia 84–85%; FGFR1/2 off-target toxicity | Approved (cholangiocarcinoma, FGFR1 myeloid neoplasms); research supply available [C] |
| **Futibatinib** | 20 mg QD: Cmax 144 ng/mL (≈344 nM), AUC 790 ng·h/mL; **fu 5%** → **unbound Cmax ≈ 17 nM, time-averaged ≈ 4 nM**; t½ 2.9 h (derived here) | **No brain PK published**; CNS responses reported in the phase 1 expansion [A, mixed alterations] — hypothesis-level for F3T3 | iCCA ORR 41.7% (FGFR2 fusions) [A]; tumour-agnostic ORR 13.7% [A]; **no F3T3-specific cohort** | Retains activity against gatekeeper mutants in FGFR1/2 systems; acquired FGFR2 kinase-domain mutations still occur | Short half-life with high Cmax/trough fluctuation (covalent PD mitigates); hyperphosphatemia, alopecia, dry mouth | Approved (iCCA); research supply available [C] |
| **Fexagratinib** | 80 mg BID; protein binding and unbound fraction **NR** in accessible sources | Preclinical brain penetration asserted; **no human Kp,uu located**; intracranial PR observed in TARGET [A] | TARGET n=12 F3T3 HGG: PR 1 (8%), SD 5, PFS6 25%, mPFS 1.4 mo, 3 durable 14–23 mo at first recurrence [A] | NR for F3T3 | Modest efficacy; discontinued/limited development path; GI/ocular toxicity class effects | Research supply available [C] |
| **Vepugratinib** | 200 mg BID selected; PK/unbound fraction **NR** in accessible sources | **No CNS data at all** | mUC: ORR 34% at 200 mg BID (dose optimisation), 42% in initial report; **mutation/fusion combined** [C]; phase 3 FORAGER-2 with enfortumab vedotin + pembrolizumab ongoing (NCT05614739) | Designed to retain activity vs acquired FGFR3 kinase-domain mutants [B/C] | No fusion-only efficacy estimate; no GBM data; agents in this class still cause hyperphosphatemia (less than pan-FGFR) | **Company-controlled**; not a catalogue compound |
| **Dabogratinib** | NR | NR | SURF301: PR 54.5% (n=11, ≥90 mg) in FGFR3-altered mUC [C]; NMIBC phase 2 readout 57% CR (press reports, September 2026) [C] | Gatekeeper-agnostic by design [B] | Immature; fusion subgroup small (5/41 in one cut) | **Company-controlled** |
| **TACC3 degrader** | NR | NR | None | Bypass via TACC3-independent mitotic function possible [H] | No PK, no selectivity data in primary literature, no brain data, no clinical supply | Not available |
| **HSP90 inhibitors** | Clinical PK exists for ganetespib/onalespib but not in F3T3-selected patients | Onalespib has CNS programmes; no F3T3 brain PK | No F3T3-specific trial | — | Systemic HSP90 inhibition has narrow therapeutic index and no positive CNS registration | Ganetespib/onalespib research supply limited [C] |
| *(Rejected)* **Infigratinib** | High protein binding; withdrawn product | Phase 0 in recurrent HGG with FGFR1 K656E/FGFR3 K650E/F3T3: **limited tumour penetration and poor target modulation** (ASCO 2023 abstr 2051 [C]; Ivy Brain Tumor Center release, 2 Jun 2023 [C]) | Glioma phase 2 n=26 mixed: ORR 3.8%, mPFS 1.7 mo, PFS6 16%, 4 durable >1 yr incl. 1 F3T3 (Lassman et al., *Clin Cancer Res* 2022; DOI 10.1158/1078-0432.CCR-21-2664 [A]) | Class mechanisms | **FDA approval withdrawn 16 May 2024** (Federal Register 2024-10714); drug no longer available — fatal for a research programme | Not reliably available |

**Reading notes.** (i) The unbound concentrations above are my arithmetic from label total Cmax/Cmin and protein binding; they ignore transporter effects, AAG variability and tissue partitioning, and should be treated as order-of-magnitude anchors. (ii) "Response" in GBM trials means RANO response in pretreated, often multiply-recurrent disease; it is not a survival benefit. (iii) Total brain concentration, CSF concentration and unbound tumour-tissue concentration are three different quantities, and only the last one predicts target engagement; **none of the compounds above has a published unbound tumour measurement in F3T3 GBM.**

---

## 4. Resistance and combinations

### 4.1 Demonstrated specifically in F3T3 models
| Mechanism | Evidence | Grade |
|---|---|---|
| **Constitutive SRC activation → intrinsic resistance** to infigratinib in long-term colony assays; low-dose dasatinib restored sensitivity in endogenous FGFR3-altered UC lines | Lima et al., *IJMS* 2020; DOI 10.3390/ijms21093214 | A (in vitro, synergy formally claimed) |
| **ERBB3/ERBB2 ligand-driven bypass** after chronic FGFR inhibition in RT112 and SW780 (both F3T3); pan-ERBB inhibitor AZD8931 overcame it; pERBB3/pERK reactivation occurred within hours in parental cells | Weickhardt et al., *BMC Cancer* 2022; DOI 10.1186/s12885-022-09478-4 | A (in vitro) |
| **P4HA2/HIF-1α axis** reducing lethal ROS after erdafitinib in F3T3 bladder cells | summarised in Noeparast et al., *Cancer Commun* 2024; DOI 10.1002/cac2.12602 (primary ref. therein) | B (secondary summary) |
| **PIK3CA mutation converts FGFR-only dependence into FGFR+AKT dependence** (cervical F3T3 transfectants); dual FGFR+AKT inhibition superior | Ueda et al., *Oncogenesis* 2018; DOI 10.1038/s41389-017-0018-2 | B (engineered) |

### 4.2 Extrapolated from other FGFR alterations (not established for F3T3)
- **Kinase-domain resistance mutations**: FGFR3 N540K, V553L/M, V555L/M, E587Q in 33% of FGFR-driven UC progressing on selective FGFR inhibitors; PI3K–mTOR alterations in 52% (Facchinetti 2023 [A]). Cohorts were not fusion-stratified, so fusion-specific frequencies are unknown.
- **EGFR reactivation** as bypass (Facchinetti 2023, PDX-level erdafitinib + gefitinib) [A/B].
- **Gatekeeper mutation pharmacology** (futibatinib, dabogratinib, vepugratinib retaining activity) is established in FGFR1/2 and in engineered FGFR3 systems, not in F3T3 patient tumours.

### 4.3 Combinations — graded honestly
| Combination | Rationale | Evidence state | Exposure/toxicity feasibility |
|---|---|---|---|
| FGFRi + **SRC** (dasatinib) | Constitutive SRC in F3T3; intrinsic resistance | **Demonstrated synergy in vitro** (F3T3 UC lines) [A] | Dasatinib achievable at low dose; overlapping GI/fluid toxicity; no in vivo F3T3 data |
| FGFRi + **pan-ERBB** (AZD8931) or EGFR (gefitinib) | Acquired ERBB3/EGFR bypass | **Demonstrated reversal of acquired resistance in vitro**; gefitinib combination in PDX (non-F3T3-resolved) [A/B] | Both reachable; additive mucosal/diarrhoeal toxicity; no clinical data |
| FGFRi + **PI3K/mTOR** (pictilisib) | PIK3CA-mutant bypass | **PDX-level synergy** with erdafitinib in PIK3CA E545K (Facchinetti 2023) [B] | Toxicity stack (hyperglycaemia, rash, hyperphosphatemia) is a real constraint |
| FGFRi + **MEK** | ERK is required for F3T3 transformation (Nelson 2018) | **Additive/speculative**; U0126 sensitivity reported in F3T3 cells (secondary reviews) [B/C] | Both classes cause overlapping skin/GI toxicity; MEK inhibitors have limited CNS single-agent activity |
| **TACC3 degrader + taxane** | TACC3 is a spindle protein; degradation sensitises to microtubule stabilisers | **Preclinical synergy** (AACR B041, 2026) [C] | Myelosuppression and neuropathy; no PK for the degrader |
| **FGFR3i + enfortumab vedotin ± pembrolizumab** | FGFR3 inhibition raises surface nectin-4 | **Clinical, UC-specific** (FORAGER-1/2) [C]; not F3T3-restricted | Best-supported *clinical* combination in this space, but it tests ADC/IO biology more than F3T3 biology |
| HSP90i + FGFRi | Chaperone depletion plus kinase inhibition | Preclinical only; HSP90i toxicity has repeatedly blocked development [B] | Not recommended as a clinical strategy |
| FGFRi → checkpoint inhibitor sequencing | Case report of exceptional atezolizumab response after FGFR inhibition in F3T3 UC (Nassar et al., *JCO PO* 2018; DOI 10.1200/PO.18.00117) [C] | Anecdote | Not a plan; a hypothesis |

---

## 5. Rankings

### 5.1 Criteria and weights
1. **Fusion-specific direct evidence** (endogenous F3T3 model or F3T3-selected patient cohort) — highest weight.
2. **Potency relative to achievable unbound exposure** (ratio of unbound trough to cellular GI50), not isolated-enzyme IC50.
3. **Brain delivery evidence** (GBM only) — unbound tumour > CSF > total brain > none.
4. **Resistance coverage / mechanistic distinctness.**
5. **Tolerability and clinical accessibility.**
6. **Reagent availability** (laboratory only).

### 5.2 Laboratory investigation

**Glioblastoma**
| Rank | Compound | Why | Principal uncertainty |
|---|---|---|---|
| 1 | **Erdafitinib** | Only compound with published endogenous GSC IC50 (1.55 nM) plus orthotopic xenograft and clinical F3T3 data; lysosomotropic PD simplifies washout design | Unbound CNS exposure unknown; may need high concentrations that are not clinically reachable |
| 2 | **Pemigatinib** | Chemically distinct reversible scaffold, different selectivity envelope, and the only 15.9-month GBM CR — useful to test whether the CR was exposure or biology | Continuous vs intermittent schedule confounds cross-trial comparison |
| 3 | **Fexagratinib** | The only F3T3-selected glioma trial with individual durable outliers; a brain-oriented chemotype for intracranial work | Weak average activity; limited supply chain |
| 4 | **Futibatinib** | Irreversible arm: distinguishes "inhibition" from "degradation of signal" and tests gatekeeper coverage | No F3T3 model data; short half-life complicates continuous-exposure experiments |
| 5 | **Vepugratinib** | Tests **isoform dependence** — if an FGFR3-selective agent matches pan-FGFR potency in F3T3 GBM, FGFR1/2/4 activity is irrelevant (and toxicity is avoidable) | No GBM data; not commercially available |

**Extracranial (urothelial / other)**
1. **Erdafitinib** (endogenous RT112/RT4/SW780 data, clinical anchors).
2. **Vepugratinib** (FGFR3-selective; RT112 GI50 ~15 nM; the cleanest test of whether FGFR3 alone suffices).
3. **Futibatinib** (covalent; resistance arm).
4. **Pemigatinib** (distinct scaffold; UC clinical data).
5. **Fexagratinib** (historical reference; useful for reproducing literature).

**Why the lab ranking is not the clinical ranking.** Erdafitinib ranks first in both, but for different reasons: in the lab because it is the best-characterised reagent, clinically because it is the only agent with a dedicated F3T3 glioma trial. Vepugratinib ranks second extracranially on mechanistic grounds only — it has no fusion-only efficacy estimate and no CNS data.

### 5.3 Clinical translation

**Extracranial (urothelial)**
1. **Erdafitinib** — approved, OS benefit in THOR, fusion responses documented albeit on tiny denominators; toxicity is the main constraint.
2. **Vepugratinib** — FGFR3-selective with better tolerated profile; the most credible next-generation option, but current data combine mutations and fusions and the phase 3 is in first line with EV+P.
3. **Dabogratinib** — gatekeeper-agnostic FGFR3 selectivity; early but directionally strong; limited fusion-specific data.
4. **Futibatinib** — reasonable salvage after reversible-inhibitor failure (covalent, gatekeeper coverage), but no F3T3 cohort.
5. **Pemigatinib** — approved pan-FGFR agent with UC activity (~24%); no advantage over erdafitinib in UC.

**Glioblastoma**
1. **Erdafitinib** — the only dedicated F3T3 glioma trial (NCT05859334, RP2D 8 mg, expansion ongoing); the least speculative choice.
2. **Pemigatinib** — a documented durable CR plus a negative dedicated trial: the honest reading is "occasional deep responses, low average benefit".
3. **Fexagratinib** — durable outliers confined to first recurrence; not a monotherapy strategy.
4. **Futibatinib** — hypothesis only (covalent, CNS responses in a mixed basket).
5. **Vepugratinib / dabogratinib** — **not rankable for GBM**; unranked rather than rejected.

### 5.4 Rejected candidates and why
- **Infigratinib**: withdrawn from the US market (16 May 2024, Federal Register 2024-10714); phase 0 showed inadequate tumour exposure and target modulation; phase 2 glioma ORR 3.8%. Good potency, wrong exposure.
- **Debio 1347**: FGFR1–3 inhibitor with a fusion basket, but no F3T3-specific peer-reviewed efficacy dataset located and no brain-exposure data; superseded.
- **Dovitinib, ponatinib, lucitanib**: multi-kinase agents with FGFR activity; off-target toxicity and no F3T3 evidence — unsuitable as probes or candidates.
- **PD173074**: useful tool compound for mechanism, but unsuitable for translation (poor PK/selectivity).
- **H3B-6527 / fisogatinib**: FGFR4-selective; wrong isoform.
- **FGFR3 point-mutation–derived strategies** (e.g., agents optimised for S249C): mechanistically related but not validated for the fusion; do not substitute.

---

## 6. Staged experimental validation plan

**Design principle:** every assay should be able to distinguish "fusion-selective FGFR inhibition" from "cytotoxicity at high concentration". Concentrations should be anchored to *calculated unbound human exposures*, and every pharmacology result should be reproducible with a chemically distinct compound and with genetic ablation.

### Stage 0 — Model qualification (2–4 weeks)
- **Models:** ≥2 endogenous F3T3 GBM GSC lines (e.g., GIC-1123-type), ≥2 endogenous F3T3 UC lines (RT112, RT4, SW780), plus (i) isogenic fusion-knockout sublines (breakpoint-specific sgRNA/Cas13a), (ii) fusion-negative lineage-matched controls, (iii) wild-type FGFR3 and kinase-dead **K508M** F3T3 controls.
- **Qualify:** junction sequence and in-frame status by RT-PCR/Sanger; fusion allele fraction; protein by N-terminal FGFR3 immunoblot (size ~140–145 kDa); constitutive pFGFR/pERK in serum-starved conditions; ligand independence and FGF1 amplifiability.
- **Resolves:** whether the model is genuinely fusion-driven. **Drop** any model where fusion knockdown does not reduce pERK or viability — it is not a dependence model.

### Stage 1 — Dose–response anchored to unbound exposure (1–2 weeks)
- 8-point curves spanning **0.03×–30× the calculated unbound clinical trough** (erdafitinib ≈0.2 nM–200 nM; pemigatinib ≈0.3 nM–300 nM; futibatinib based on unbound Cmax 17 nM), 5–7 days, viability + apoptosis + clonogenicity.
- Compute **selectivity index** = GI50(fusion-negative) / GI50(fusion-positive) within the same lineage.
- **Decision rule (relative, not universal):** advance compounds whose fusion-positive GI50 falls **at or below ~1× unbound trough** *and* whose selectivity index is ≥3–5. Deprioritise compounds requiring >10× unbound Cmax. (These are screening heuristics; the defensible threshold is model- and lineage-specific and should be justified per model.)

### Stage 2 — Target engagement and proximal signalling (parallel)
- pFGFR3, pFRS2, pERK1/2, DUSP6 mRNA, pSTAT3, pSRC; time course 1–24 h and dose–response, with **IC50 for pERK suppression compared to the GI50 for viability**.
- **What it resolves:** whether growth inhibition tracks FGFR3 inhibition. A GI50 >> pERK IC50 indicates a proliferation-independent or off-target effect; a pERK IC50 >> GI50 indicates the drug is killing through something else.

### Stage 3 — Durability and drug withdrawal
- 14–21-day continuous exposure, then washout with re-growth monitoring over 2–4 weeks; colony-formation assays (the assay that revealed intrinsic resistance in F3T3 UC lines [A]).
- **Resolves:** cytostasis vs cytotoxicity, and whether residual cells resume growth — the clinically relevant failure mode.

### Stage 4 — Orthogonal pharmacology
- Repeat Stage 1–2 with a **chemically distinct** inhibitor (reversible ↔ covalent; pan-FGFR ↔ FGFR3-selective) and with genetic knockdown. Include a non-FGFR cytotoxic control at matched fractions of GI50.
- **Resolves:** on-target vs off-target. **Drop** any candidate whose effect is not reproduced by the orthogonal agent or by knockdown.

### Stage 5 — Brain exposure and intracranial activity (GBM only)
- **Required measurement order:** (1) mouse/rat total brain and plasma Kp; (2) **unbound fraction in brain homogenate and plasma** by equilibrium dialysis → **Kp,uu**; (3) efflux ratio in MDCK-MDR1/ABCB1-ABCG2 cells; (4) unbound concentration in **non-enhancing tumour** and peritumour brain in an orthotopic model (the infigratinib phase-0 lesson); (5) pERK/pFGFR suppression *in situ* at Cmax and trough.
- **Decision rule:** proceed to efficacy only if unbound tumour concentration at trough ≥ the Stage-1 fusion-positive GI50, and if in-tumour pERK suppression is demonstrated. Efficacy in an orthotopic model without this measurement is uninterpretable.
- **Resolves:** whether the GBM failures to date are biological or pharmacokinetic — currently the single largest unknown.

### Stage 6 — Resistance profiling and justified combinations
- Generate resistant pools by chronic stepwise exposure (≥8–12 weeks), then WES/RNA-seq; test second-line agents (covalent, FGFR3-selective) and candidate combinations (SRC, ERBB3/EGFR, PI3K/mTOR) with formal synergy analysis (Bliss/Loewe) and **exposure check for both agents**.
- **Resolves:** which bypass is dominant, and whether the combination is achievable at tolerated exposures. **Drop** combinations where one agent cannot reach its own target-engaging exposure in the model.

### Stage 7 — Go/no-go summary
Advance a compound to in vivo/clinical prioritisation only if it satisfies **all** of: fusion-selective killing (Stage 1 + 4), target engagement at ≤ achievable unbound exposure (Stage 2), durable effect after washout (Stage 3), and — for GBM — demonstrated unbound tumour exposure with in-situ pathway suppression (Stage 5). Fail any one → drop or re-scope to extracranial disease.

---

## 7. Most consequential missing data

1. **No unbound brain/tumour Kp,uu for any FGFR inhibitor in an F3T3 GBM model.** This single gap explains why the field cannot distinguish "F3T3 GBM is drug-resistant" from "the drugs never got there".
2. **No individual-patient-level comparison of fusion vs mutation response in UC.** Existing comparisons are study-level, use denominators of 4–11, and contradict each other.
3. **No paired pre/post-FGFR-inhibitor biopsies or ctDNA in F3T3 GBM.** The resistance spectrum in the brain is unknown; the UC spectrum cannot be assumed.
4. **No fusion-variant–stratified efficacy data** (FGFR3 exon 17 vs 18; TACC3 breakpoint), despite clear preclinical evidence that breakpoint determines activity.
5. **No fusion-specific data for the FGFR3-selective agents** beyond RT112 cellular potency — the most promising class is the least characterised in F3T3.
6. **No PK, selectivity or brain data for TACC3 degraders**, and no independent replication of the degradation abstracts.

## 8. Next three actions that reduce uncertainty fastest

1. **A window-of-opportunity / phase 0 study in recurrent F3T3 GBM** measuring unbound erdafitinib (and, separately, pemigatinib) in enhancing and **non-enhancing** tumour with paired pFGFR/pERK immunohistochemistry — the direct analogue of the infigratinib phase 0 that killed that programme. This resolves items 1 and 3 for the clinic and gives laboratory work a real exposure target.
2. **A blinded, single-protocol comparative potency study** across the five shortlist compounds in a credentialed panel of ≥4 endogenous F3T3 models (GBM GSC + UC) with isogenic fusion knockouts, unbound-anchored concentrations, and pERK EC50 alongside GI50. This resolves the "which compound is actually best against the fusion" question, which current literature cannot answer because assays are incompatible.
3. **Paired baseline/progression sampling in the ongoing F3T3 glioma (NCT05859334) and FGFR3-altered UC trials**, with RNA-based fusion confirmation and ctDNA, to define the resistance landscape in fusion-driven disease rather than importing it from mutation-driven disease.

---

### Reference key (primary sources cited above)
Di Stefano 2015 (DOI 10.1158/1078-0432.CCR-14-2199; PMID 25609060) · Singh 2012 (DOI 10.1126/science.1220834) · Williams 2012 (PMC3554204) · Frattini 2018 (DOI 10.1038/nature25171; PMID 29323298) · Wang 2023 (DOI 10.18632/oncotarget.28359; PMID 36780330) · Nelson 2016 (PMC4860128) · Nelson 2018 (PMID 30344944) · Lombardi 2017 (PMC5732698) · Li 2022 HSP90 (DOI 10.1016/j.ymthe.2022.02.009) · Acquaviva 2014 (DOI 10.1158/1541-7786.MCR-13-0609) · Shibata 2022 (DOI 10.1016/j.bmcl.2022.128584) · Mata 2020 (DOI 10.1186/s40478-020-01058-6) · Picca 2023 review (DOI 10.3390/cancers15235555) · Gött & Uhl 2022 (DOI 10.3390/ijms23158675) · Lima 2020 (DOI 10.3390/ijms21093214) · Weickhardt 2022 (DOI 10.1186/s12885-022-09478-4) · Ueda 2018 (DOI 10.1038/s41389-017-0018-2) · Facchinetti 2023 (DOI 10.1158/2159-8290.CD-23-0727) · Perera 2017 (DOI 10.1158/1535-7163.MCT-16-0589) · Liu 2020 pemigatinib (DOI 10.1371/journal.pone.0231877) · Gavine 2012 (DOI 10.1158/0008-5472.CAN-11-3034) · Qu 2022 (DOI 10.1038/s42004-021-00623-x) · Meric-Bernstam 2022 (DOI 10.1158/2159-8290.CD-21-0697) · Goyal 2023 (DOI 10.1056/NEJMoa2206834) · Loriot 2019 (DOI 10.1056/NEJMoa1817323) · Loriot 2023 (DOI 10.1056/NEJMoa2308849) · Lassman 2022 (DOI 10.1158/1078-0432.CCR-21-2664) · Picca 2024 TARGET (DOI 10.1093/noajnl/vdae068) · Spanggaard 2025 FIGHT-207 (DOI 10.1093/oncolo/oyaf272; PMID 41100064) · Cabezas-Camarero 2024 (DOI 10.1093/noajnl/vdae139) · Liu 2024 case report (DOI 10.1093/noajnl/vdae072; correction DOI 10.1093/noajnl/vdae116) · Nassar 2018 (DOI 10.1200/PO.18.00117) · Song 2025 (DOI 10.1016/j.phrs.2025.107968) · Noeparast 2024 (DOI 10.1002/cac2.12602) · Starrett 2026 (DOI 10.1158/1535-7163.MCT-25-0783).
**Trials:** NCT02824133 (TARGET), NCT05859334, NCT05267106 (FIGHT-209, stopped for futility), NCT05544552 (SURF301), NCT05614739 (FORAGER-1), NCT04083976 (RAGNAR), NCT02365597 (BLC2001), NCT04424966 (infigratinib phase 0, terminated: drug unavailable).
**Regulatory:** BALVERSA label (openFDA); PEMAZYRE label; LYTGOBI label; Federal Register 2024-10714 (infigratinib withdrawal, 16 May 2024).
**Conference abstracts (label as such):** CTNI-61 and CTNI-64 (*Neuro-Oncology* 2025/2023); ASCO 2025 abstr 2003 (FIGHT-209), abstr 662 (FORAGER-1), abstr 2051 (infigratinib phase 0); AACR 2025 B120/B067, AACR 2026 B041, AACR 2023 abstr 2634; Ann Oncol 2022 abstr 462P.

*This is research prioritisation, not an individualised treatment recommendation. Doses, exposures and trial statuses must be re-verified against current labels and registries before any experimental or clinical use.*
