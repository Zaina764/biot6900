# Module 12: Computational Analysis of Clinical Trial Data

**Name:** Zaina Akhtar
**Course:** BIOT 6900, Computational Lab 12
**Disease:** Ovarian carcinoma (high-grade serous)

## Files

| File | What it is |
|------|-----------|
| `BIOT6900_Module12_Graded_ClinicalTrials.ipynb` | Graded notebook (Parts A–F, with write-ups) |
| `Module12_Trial_Design.pdf` | 3–4 page trial design document |
| `data/targets_ovarian.csv` | My Module 2 ranked targets (signature genes) |
| `data/cohort.csv` | Cohort built by the notebook (patient ID, PFS time, event, signature) |
| `ctgov_cache.csv` | Cached ClinicalTrials.gov pull, used if the API is unreachable |

## Data (all real, no synthetic data)

- **Signature genes:** my Module 2 top-15 genes, selected from the CPTAC Ovarian Confirmatory Study (LinkedOmics). 14 of 15 were present in TCGA.
- **Expression and survival:** TCGA Ovarian Serous Cystadenocarcinoma (PanCancer Atlas) from cBioPortal (`data_mrna_seq_v2_rsem_zscores_ref_all_samples.txt` and `data_clinical_patient.txt`). Endpoint: progression-free survival.
- **Trial landscape:** ClinicalTrials.gov API v2, query "ovarian cancer".

I did **not** use the provided stand-in signature or the GBSG2 default cohort.

The two large TCGA files are not committed because of their size. Download the study from cbioportal.org/datasets and place those two files in `data/` to rerun the notebook.

## What did not run as planned

- My Module 2 CPTAC samples (IDs like `01OV007`) have no linkable survival data, so I scored my Module 2 genes on the independent TCGA-OV cohort instead. This makes the analysis an external validation of the signature.
- TCGA-OV has no randomized treatment column, so the treatment-by-marker interaction in Part C could not be tested. I argued prognostic vs. predictive from the biology instead.
- The ClinicalTrials.gov fetcher stops at 600 trials, so the landscape is a sample, not a full count.

Everything else runs top to bottom (Kernel → Restart & Run All).
