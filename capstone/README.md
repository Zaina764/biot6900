
# OvPGx-CDS: Pharmacogenomic Clinical Decision Support for Ovarian Cancer

**BIOT6900 Capstone Project | Fall 2026**

## Project Overview

OvPGx-CDS is a clinical decision support prototype that integrates pharmacogenomic genotypes, tumour biomarkers, clinical guidelines, and knowledge graphs in the context of ovarian cancer.

The project uses 200 samples from the 1000 Genomes Project, equally distributed across five superpopulations (AFR, AMR, EAS, EUR, and SAS). Real germline genotypes are combined with simulated tumour marker profiles.

The primary example is the PGR–tamoxifen–CYP2D6 pathway.

## Workflow

1. Select 200 samples from the 1000 Genomes Project.
2. Extract pharmacogenomic diplotypes and phenotypes using PharmCAT.
3. Integrate simulated tumour biomarkers.
4. Generate recommendations using a rule-based decision support engine.
5. Validate genotype concordance and guideline agreement.
6. Construct and visualize the Neo4j knowledge graph.
7. Develop a Streamlit-based clinical report.

## Repository Structure

| File / Directory | Description |
|---|---|
| `ovpgx.py` | Main pipeline and decision support engine |
| `OvPGx_CDS_Notebook.ipynb` | Analysis, validation, and visualization |
| `data/` | Knowledge base and test cases |
| `reference/` | Reference genotype data and sample information |
| `out/` | Derived patient records and validation results |
| `nodes.csv`, `edges.csv` | Knowledge graph exports |
| PNG / SVG files | Knowledge graph visualizations |

## Data Sources

- [1000 Genomes Project](https://www.internationalgenome.org/): GRCh38 germline genotype data.
- [PharmCAT](https://pharmcat.org/): Pharmacogenomic genotype and phenotype calling (v3.4.0).
- GeT-RM: Reference genotypes for concordance validation.
- [TCGA-OV / cBioPortal](https://www.cbioportal.org/): Aggregate tumour biomarker information for simulation.
- [CPIC](https://cpicpgx.org/), [ClinPGx](https://www.clinpgx.org/), and [DailyMed](https://dailymed.nlm.nih.gov/): Clinical guidelines and pharmacogenomic evidence.

Individual guideline sources are documented in `data/knowledge_base.json`.

## Software Requirements

- Python 3.11
- Conda and JupyterLab
- Docker and Neo4j 5
- PharmCAT 3.4.0
- bcftools and htslib for raw genotype processing

Create the environment:

```bash
conda create -n ovpgx python=3.11 -y
conda activate ovpgx

pip install pandas numpy matplotlib networkx openpyxl neo4j streamlit cyvcf2 pytest jupyterlab ipykernel

conda install -c conda-forge -c bioconda bcftools htslib
```

## Running the Project

Run the internal self-test:

```bash
python ovpgx.py selftest
```

Launch JupyterLab:

```bash
jupyter lab
```

Open `OvPGx_CDS_Notebook.ipynb` and execute the cells in order.

The included patient JSON files support downstream analysis without downloading the complete raw genotype dataset. Full data regeneration requires the original VCF files, matched sample panel, and PharmCAT reports.

Start Neo4j:

```bash
docker run -d --name neo4j \
    -p 127.0.0.1:7474:7474 -p 127.0.0.1:7687:7687 \
    -e NEO4J_AUTH=neo4j/YOUR_LOCAL_PASSWORD neo4j:5
```

Run Section 8 of the notebook to construct and visualize the knowledge graph.

Launch the Streamlit application:

```bash
streamlit run ovpgx.py -- report --patients-dir out/patients
```

## Key Results

| Metric | Result |
|---|---|
| Cohort size | 200 samples |
| Knowledge base | 22 rules, 5 marked as verified |
| R1: Genotype concordance | 89.47% (17/19) |
| R1: Overall matching rate | 60.71% (17/28) |
| R2: Internal guideline tests | 12/12 passed |
| R3: Ancestry coverage spread | 32.5 percentage points in development mode |
| R4: Knowledge graph | 56 nodes, 93 relationships |
| R5: Clinical report | Implemented; final testing pending |
| R6: Failure analysis | No-calls and genotype label mismatches documented |

The R1 concordance target of 95% was not achieved.

## Knowledge Graph

![Full Knowledge Graph](my_knowledge_graph.png)

![Focused Knowledge Graph](ovarian_cancer_knowledge_graph.png)

## Limitations

- Real germline genotypes are combined with simulated tumour markers rather than matched clinical patient data.
- GeT-RM validation is limited to 10 overlapping samples.
- CYP2D6 and CYP2C8 genotype calling remains incomplete.
- Two SLCO1B1 genotype label mismatches require further investigation.
- The CPIC tamoxifen guideline was developed for breast cancer, not ovarian cancer.
- Unverified rules and development-mode recommendations require further review.

## Disclaimer

This project is an academic research prototype for educational purposes only. It is not clinically validated and must not be used for patient treatment decisions.
