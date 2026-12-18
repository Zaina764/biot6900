# BIOT 6900 · Module 8 Assignment: Single-Cell & Spatial Omics

**Name:** [Your Name]
**Target gene:** EPCAM

## Files
- `BIOT6900_Module8_Assignment_Starter.ipynb`: completed starter notebook, all TODOs filled in and run top to bottom.
- `BIOT6900_Module8_Report.pdf`: 4–5 page report connecting the single-cell and spatial results.

## Notes on what ran
- Everything ran. The notebook was run on Google Colab because `cellxgene-census` (via `tiledbsoma`) does not install on Windows.
- No GPU was assigned in Colab, so scVI trained on CPU for 60 epochs instead of 200 on a GPU. This may have limited scVI's performance in the integration comparison.
- Single-cell data: CZ CELLxGENE Census release 2025-11-08 (10 donors, 18,388 cells after QC). Spatial data: 10x Visium `V1_Breast_Cancer_Block_A_Section_1`.
