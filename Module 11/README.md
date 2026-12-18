# Module 11 — Multimodal Fusion on TCGA-BRCA (Computational Lab 11)

**BIOT 6900 · AI-Powered Biotech Workflows · Fall 2026**
**Author:** [Your Name]

This folder contains my completed Module 11 assignment. I compare three ways of combining gene expression, histology imaging embeddings and clinical data (late, early and joint fusion) for predicting **5-year survival** in a breast-cancer cohort.

## Files

| File | Description |
|---|---|
| `module11_assignment.ipynb` | Completed notebook (Parts A–D), run top to bottom |
| `Module11_Report.pdf` | 4-page written analysis (Part E), including the scoreboard figure |
| `README.md` | This file |

## How to run

1. Open `module11_assignment.ipynb` in Jupyter or VS Code (Python 3.12).
2. Install dependencies if needed: `pip install numpy pandas scikit-learn matplotlib`
3. Run **Kernel → Restart & Run All**. The whole notebook finishes in about a minute.

If `data/brca_multimodal.npz` exists, the notebook loads it. Otherwise it generates the course's **synthetic stand-in cohort**, which is what these results use. Random seeds are fixed, so the results are reproducible.

## Pipeline

- **Part A — Cohort:** target = 5-year survival. Patients were kept only if they had all three modalities: 616 of 950, with 334 (35.2%) dropped for missing imaging.
- **Part B — Preprocessing:** stratified 70/30 split (431 train / 185 test). Expression (800 genes) and imaging (128 dims) were standardized and reduced to 20 PCs each. The clinical features (6) were standardized only. **All transforms are fit on the training split only** (via `prep()`), so there is no test-set leakage.
- **Part C — Six strategies:** each modality alone, late fusion (average of probabilities), early fusion (concatenated features, one MLP), and joint fusion (end-to-end network).
- **Part D — Evaluation:** subgroup AUC by PAM50 subtype, and a missing-imaging simulation (late fusion drops the imaging vote; early fusion imputes the training mean).

## Results

| Strategy | Test AUC |
|---|---|
| Genomics only | 0.668 |
| Imaging only | 0.590 |
| Clinical only | 0.559 |
| Late fusion | 0.680 |
| **Early fusion** | **0.874** |
| Joint fusion | 0.842 |

- **Fusion helped only when modalities were combined before prediction.** Early and joint fusion can learn the genomics × imaging interaction, but late fusion cannot.
- **Subgroups:** the weakest group was LumA (AUC 0.853, n = 78). Her2 (n = 25) is too small to trust.
- **Missing imaging:** late fusion fell from 0.680 to 0.658, and early fusion fell from 0.874 to 0.757. Early fusion is still better, so it is the one I would deploy, with predictions made without a slide flagged as lower-confidence.

## Limitation

These results come from synthetic data with a built-in interaction, evaluated on a single train/test split with no confidence intervals. See Section 5 of the report.
