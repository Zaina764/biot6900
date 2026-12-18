# Portfolio Deliverable 1 — Multi-Omics Target Discovery in Ovarian Carcinoma

**BIOT 6900 · AI-Powered Biotech Workflows** · Zaina Akhtar · Northeastern University
**Disease:** ovarian carcinoma · **Part I synthesis, Weeks 2–4**

This is the Part I capstone. It assembles my Module 2 (multi-omics integration), Module 3
(protein language model druggability triage) and Module 4 (structure prediction and
pocket detection) results into one argument, ending in a ranked, structurally characterized
shortlist. No new analysis was run for this deliverable: the figures are regenerated from
the Module 2–4 outputs already in this repo.

## Contents

| Path | Description |
|---|---|
| `BIOT6900_PortfolioDeliverable1_Akhtar.pdf` | **The deliverable.** 6 pages, submitted on Canvas |
| `figures/fig1_venn.png` | Cross-layer evidence overlap (transcriptome / proteome / GWAS) |
| `figures/fig2_integration.png` | Multi-omics integration: transcript vs protein effect, and score composition for the top 15 |
| `figures/fig3_structures.png` | AlphaFold models and per-residue pLDDT for FGFR2 and DCLK1 |
| `figures/fig4_prioritization.png` | Final shortlist with all three layers side by side |
| `make_portfolio_figures.py` | Regenerates all four figures |

## Inputs (all already in this repo)

| Layer | Source | File |
|---|---|---|
| Transcriptomics | CPTAC-OV RNAseq, gene level, log2 FPKM, 82 tumors | `../Module 2/Data/HS_CPTAC_OV_rnaseq_fpkm_log2.cct` |
| Proteomics | CPTAC-OV proteome TMT, 83 tumor vs 20 normal | `../Module 2/Data/HS_CPTAC_OV_proteome_gene_{tumor,normal}.cct` |
| Genomics | GWAS Catalog, MONDO_0005140 with child traits | `../Module 2/Data/gwas-association-downloaded_2026-09-24-...tsv` |
| Ranked targets (Week 2) | Module 2 output | `../Module 2/targets_ovarian.csv` |
| Re-ranked targets (Week 3) | Module 3 output | `../Module 3/targets_ovarian_w3.csv` |
| Structure assessment (Week 4) | Module 4 output | `../Module 4/structure_assessment_ovarian.csv` |
| AlphaFold models and PAE | AlphaFold DB | `../Module 4/structures/` |

## Reproducing the figures

Uses the `biot6900` conda environment plus `matplotlib-venn`:

```bash
conda activate biot6900
pip install matplotlib-venn
python make_portfolio_figures.py
```

The script re-runs the Module 2 scoring from the three raw matrices, so it also serves as a
check that the figures agree with `targets_ovarian.csv`. Paths at the top of the script point
at the repo-relative `Module 2/Data` folder and may need adjusting on a different machine.

## Results summary

- **154 genes** survive the three-way join. The GWAS layer is the bottleneck: it contributes
  556 genes, only 180 of which appear in the proteome at all.
- **92 of 154 (59.7%)** are concordant in direction between RNA and protein. Concordance is
  lower than a matched design would give because this cohort has no normal RNA, so the RNA
  effect is deviation from the cohort mean rather than a tumor-vs-normal contrast.
- Known-gene recovery is partial and explainable: TP53 (rank 66), PAX8 (25), MECOM (14),
  CD44 (11) are present; BRCA1/2 are absent because GWAS captures common germline risk, not
  rare high-penetrance mutations.
- Druggability triage (family-split AUROC 0.743, AP 0.548 vs 0.333 chance) separates the list
  sharply. Only **FGFR2 (p_sm 0.865)** and **DCLK1 (p_sm 0.843)** carry a strong small-molecule
  prior; the strongly down-regulated proteomic hits at ranks 2–9 all score below 0.07.
- Structure confirms the split. FGFR2: RMSD 0.76 Å to 1OEC, top pocket 0.864 covering **100%**
  of the crystal inhibitor site. DCLK1: RMSD 1.59 Å to 7KXW, best kept pocket 0.471 that does
  **not** overlap the ligand site (the pocket that does ranks 16th).
- **Final call:** FGFR2 advances as lead on tractability, DCLK1 second with an open pocket
  question. Ranks 3–5 (HSPB7, SYNPO2, CD248) stay on the list as biology with no tractability
  story.

## Note on the FGFR2 germline evidence

FGFR2's rank-1 score is dominated by a single GWAS p-value of 4×10⁻²⁵⁴, which after min-max
scaling pins the genomic layer at exactly 1.00. Tracing it back, the variant is rs1219648 in
intron 2 of *FGFR2*, recorded in the Catalog under the trait "breast cancer or ovarian cancer
(pleiotropy)" from a cross-cancer meta-analysis. The 10q26 *FGFR2* locus is the canonical
breast cancer susceptibility region, and ovarian-specific studies have not found a clear
association for that SNP. 30 of the 154 joined genes take their strongest association from a
pleiotropy study in the same way. FGFR2 is also the only gene in the top eight that is
discordant between RNA and protein. It stays at rank 1 on the strength of its druggability
prior and its pocket, with the germline rationale flagged as borrowed. This is discussed in
Section 5 of the report.

## Known limitations

- The genomic layer pools ovarian-specific, cross-cancer pleiotropy and treatment-response
  traits; min-max scaling then lets one extreme p-value dominate.
- The transcriptomic layer is not a differential comparison (no matched normal RNA in CPTAC-OV).
- No multiple-testing correction was applied to either omics layer.
- Both AlphaFold models are roughly a quarter disordered, and inter-domain PAE is high
  (27.8 Å and 26.7 Å), so no pocket lying between domains is assessable.

## Issues encountered

- fpocket does not run on Windows, so Module 4 was run on the Northeastern Explorer cluster.
- Module 3 leakage guard: one of my 15 targets was present in the 1,201-protein training panel
  and was removed **from training** (leaving 1,200 proteins). All 15 targets remain in the
  scored output.
