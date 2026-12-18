# BIOT 6900 · Portfolio Deliverable 2: Genomics & Precision Medicine Case Study

**Name:** Zaina Akhtar
**Course:** BIOT 6900 · AI-Powered Biotech Workflows · Fall 2026
**Part I disease:** Ovarian carcinoma
**Target carried forward:** FGFR2 (secondary: DCLK1, MECOM)

## What this deliverable is

A 7–8 page precision-medicine case study that integrates Labs 5–8 into one argument
about FGFR2 in ovarian carcinoma: from variant interpretation and pharmacogenomics,
through polygenic risk and a biomedical knowledge graph, to cell-type and spatial
localisation of the target. No new computation was run for this deliverable. All
results come from the module folders listed below.

## Contents

| File | Description |
|---|---|
| `Portfolio2_CaseStudy.pdf` | The submitted case study |
| `Portfolio2_CaseStudy.docx` | Editable source |
| `figures/` | The five figures the case study uses, copied from Modules 6–8 |

## Where each result comes from

| Case study section | Source | Original location |
|---|---|---|
| 2. Variant interpretation and pharmacogenomics | Lab 5: CYP2C9 variant scoring (CADD, REVEL, AlphaMissense) and CPIC drug–gene recommendations | `module5/` — notebook, `pgx_classified_CYP2C9.csv`, report |
| 3. Polygenic risk modelling | Lab 6: PGS000334 on 1000 Genomes, AUC and calibration by ancestry, APOE check | `module6/` — notebook, `figures/`, report |
| 4. Knowledge graph integration | Lab 7: Neo4j graph (29 nodes, 31 relationships), fused PageRank ranking, repurposing path | `module7/` — notebook, `my_knowledge_graph.png`, `nodes.csv`, `edges.csv`, `biomarker_ranking.csv`, report |
| 5. Single-cell and spatial context | Lab 8: Harmony integration, EPCAM by cell type, Visium domains and Moran's I | `module8/` — notebook, figures, report |
| 1, 6, 7 (framing, synthesis, limitations) | Written for this deliverable; draws on Modules 2–4 target ranking | `module2/`, `module3/`, `module4/` |

## Figures

| Figure | File | From |
|---|---|---|
| 1 | `figures/fig1_knowledge_graph.png` | Module 7 |
| 2 | `figures/fig2_epcam_celltypes.png` | Module 8 |
| 3 | `figures/fig3_epcam_spatial.png` | Module 8 |
| 4 | `figures/fig4_auc_by_ancestry.png` | Module 6 |
| 5 | `figures/fig5_calibration.png` | Module 6 |

## Disclosures

- **The labs were not all run on the same disease or target.** Lab 5 analysed CYP2C9,
  not FGFR2. Lab 6 used the course Alzheimer's score PGS000334 because the course
  genotype panel (23 variants) cannot support an ovarian score; this was confirmed
  with the instructor. Lab 8 used breast cancer data with EPCAM as the target. Each
  case study section states what its lab actually measured and how it connects back
  to FGFR2. The cell-type result transfers by analogy from breast to ovarian
  epithelium; it was not measured in ovarian tissue.
- **The Lab 6 phenotype is simulated.** 1000 Genomes carries no disease labels. The
  genotypes and the PRS distribution are real; AUC and calibration are illustrative.
- **FGFR2's GWAS evidence is suspect.** Its p-value (~10⁻²⁵⁴) is implausible for
  ovarian cancer and most likely reflects the FGFR2 intron 2 breast cancer locus
  pooled from related traits. This is discussed as the case study's discordant
  finding in Section 7, not hidden.
- **Submitted after the deadline**, with the instructor contacted in advance.

## Use of AI

Claude was used to adapt the lab starters to my files and to draft this case study
from my own notebook outputs and module reports. Every number comes from my Labs 5–8.
Externally sourced claims (drug approvals, pathway and phenotype terms, literature)
were verified at the source before submission.
