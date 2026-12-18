# Runbook

## Setup (once)

```bash
conda create -n ovpgx python=3.11 && conda activate ovpgx
conda install -c bioconda bcftools htslib
pip install -r requirements.txt
docker pull pgkb/pharmcat:latest
docker run -d --name neo4j -p 7474:7474 -p 7687:7687 \
    -e NEO4J_AUTH=neo4j/ovpgx2026 neo4j:5
```

Windows: run everything in WSL. bcftools is not a Windows tool.

## Day one, in this order

1. **ZAI** → send YD `data/mock_patient.json`. Nothing else matters until this is done.
2. **ZAI** → get PharmCAT running on one VCF. If it fails, you have 2 weeks, not 2 days.
3. **YD** → verify three CPIC rules in `data/knowledge_base.json`, set `verified: true`.
4. **Both** → resolve the FGFR2 question (see DATA.md). Set `anchor_target`.

## ZAI's pipeline

```bash
python -m src.f1_cohort --positions reference/pharmcat_positions.vcf \
    --source-vcfs raw/*.vcf.gz --panel reference/*.panel \
    --out-dir work/cohort --n-samples 200

python -m src.f2_pharmcat --cohort-dir work/cohort --out-dir work/pharmcat --limit 3
python -m src.f3_phenotype --inspect work/pharmcat/*/[!c]*.json    # VERIFY FIRST
python -m src.f2_pharmcat --cohort-dir work/cohort --out-dir work/pharmcat

python -m src.f3_phenotype --pharmcat-dir work/pharmcat \
    --manifest work/cohort/cohort_manifest.json --out-dir out/patients

python -m src.f4_tumour_markers --patients-dir out/patients --mode sample
python -m src.f4_tumour_markers --patients-dir out/patients \
    --mode case --patient-id NA12878 --profile fgfr_altered
```

## YD's pipeline

```bash
python -m src.f5_graph --wipe --build --stats
python -m src.f5_graph --anchor-path
python -m src.f6_rules --patient data/mock_patient.json --allow-unverified
streamlit run src/f7_report.py -- --patients-dir out/patients --allow-unverified
```

## Validation (produces the report numbers)

```bash
python -m src.f8_validate --stream 1 --patients-dir out/patients \
    --truth data/getrm_truth.tsv --out results/r1.json
python -m src.f8_validate --stream 2 --cases data/cpic_test_cases.json \
    --out results/r2.json
python -m src.f8_validate --stream 3 --patients-dir out/patients \
    --out results/r3.json
pytest -q
```

## Dec 9 gate

End-to-end on 5 patients. If the halves have not met by then, the last week
becomes integration instead of validation. Everything else can slip.
