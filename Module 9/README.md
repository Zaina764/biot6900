# BIOT 6900 · Module 9 — Clinical NLP on Advanced Ovarian Carcinoma

**Computational Lab 9 · Fall 2026**

## Files
- `BIOT6900_Module9_Notebook3_Graded.ipynb`: completed notebook, run top to bottom (Kernel → Restart & Run All). D1–D4 answers are in the Part D markdown cells.
- `REPORT.md`: one-page summary of the results and interpretation.

## Disease and configuration
**Disease:** Advanced ovarian carcinoma
**Seed:** 2500400 (student ID)

| Role | Concept | Synonyms |
|---|---|---|
| Signal (early cause) | malignant_ascites | malignant ascites, ascites, peritoneal fluid |
| Signal (early cause) | bowel_obstruction | malignant bowel obstruction, small bowel obstruction, SBO, MBO |
| Signal (early cause) | hypoalbuminemia | hypoalbuminemia, low albumin, low serum albumin |
| Consequence (declared leakage) | venting_gtube | venting g-tube, venting gastrostomy, decompressive PEG |
| Consequence (declared leakage) | tpn | TPN, total parenteral nutrition, parenteral nutrition |
| Consequence (declared leakage) | comfort_care | comfort care, CMO, hospice |

**Injected wildcards:** `renal_replacement` → leakage (added to `final_leak`); `lactate_not_clearing` → signal (kept).

## Results
| Model | CV AUROC |
|---|---|
| All features | 0.906 ± 0.038 |
| Declared leakage removed | 0.813 ± 0.065 |
| All leakage removed | 0.752 |

## How to re-run
Open the notebook in the `biot6900` environment (pandas + scikit-learn only) and run Kernel → Restart & Run All. The seed is fixed, so results reproduce exactly. All data are synthetic and generated inside the notebook; nothing to download.

## What did not work / notes
Everything ran without errors. One observation: in this seed `lactate_not_clearing` had low permutation importance (0.005) and did not reach the honest model's top 6. I kept it as signal on clinical grounds (it is a patient state documented at admission, not an intervention); see D2.
