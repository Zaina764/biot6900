# BIOT 6900 · Module 10 — Medical Imaging AI: Build It, Then Break It

**Author:** Zaina Akhtar · Computational Lab 10 · Fall 2026

## Contents

| File | Description |
|---|---|
| `BIOT6900_Module10_Graded.ipynb` | Graded notebook: clean model (Part A), probing (Part B), scanner-tag confounder (Part C), reliance battery with clean control (Part D) |
| `Module10_Report_Akhtar.pdf` | 4-page report: confounder realism, evidence, verdict, deployment and trust |
| `data/` | Place `pathmnist_tumour_vs_normal_subset.npz` here (not committed; provided by the instructor) |

## Summary

An ImageNet-pretrained DenseNet121 was fine-tuned to classify PathMNIST tiles as **normal colon mucosa vs. colorectal adenocarcinoma epithelium**. A synthetic **scanner barcode tag** (16 × 36 px, top-left corner) was then injected into every tumour tile in training and validation to simulate a site/scanner batch effect, and an identical model was retrained. Grad-CAM, occlusion, a reliance test, and a flip test were run on both models, using the clean model as the control.

**Verdict:** the confounded model learned the shortcut; the clean control ignored it.

## Key results

| Metric | Clean | Confounded |
|---|---|---|
| Validation accuracy | 0.973 | 1.000 |
| Test accuracy (untagged test tiles) | 0.952 | 0.735 |
| Tumour recall WITH tag | 0.960 | 1.000 |
| Tumour recall WITHOUT tag | 0.940 | 0.473 |
| Normal tiles called tumour, WITH tag | 8.7% | 91.7% |
| Occlusion evidence share on tag | 0.4% | 73.7% |

The confounded model scored *higher* validation accuracy but much lower real test accuracy, which shows why accuracy alone is not enough.

## How to reproduce

1. Create the environment (Python 3.11):
   ```bash
   conda create -n biot6900 python=3.11 -y
   conda activate biot6900
   pip install "torch==2.15.0" torchvision "monai==1.6.1" "medmnist>=3.0" scikit-learn matplotlib ipykernel
   python -m ipykernel install --user --name biot6900
   ```
2. Put `pathmnist_tumour_vs_normal_subset.npz` in a `data/` folder next to the notebook.
3. Open the notebook, select the `biot6900` kernel, and run **Kernel → Restart & Run All**.

**Runtime:** about 25 minutes on a laptop CPU (two DenseNet121 models × 3 epochs). The first run downloads the ImageNet DenseNet121 weights (~30 MB). Seed = 0, but small numerical differences across machines are possible.

## Notes

- The scanner tag is **synthetic** and is not present in the real data.
- The from-scratch comparison from Notebook 2 was dropped to save CPU time; the assignment only requires the transfer-learned model.
