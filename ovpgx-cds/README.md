# OvPGx-CDS

A pharmacogenomic clinical decision support prototype for ovarian carcinoma.

**The anchor:** PGR ranked #2 in our own multi-omics integration, and GREB1
(#15) and MAOA (#5) are also oestrogen-regulated — the hormone axis is a
theme our pipeline surfaced rather than one we imposed. PGR status guides
endocrine therapy, tamoxifen is activated by CYP2D6, and CPIC publishes a
Level A guideline for that pair. Target and pharmacogene therefore meet at a
Tier 1 decision.

**Secondary:** BCHE (#13), strongly downregulated in our data, governs
succinylcholine clearance — relevant because these patients have debulking
surgery. PharmCAT cannot call BCHE, which makes it a documented coverage gap
rather than a working arm.

ZAI owns F1–F4, YD owns F5–F8. See RUNBOOK.md to start.

```
F1 cohort ──► F2 PharmCAT ──► F3 phenotypes ──► out/patients/*.json ──► YD
                                                        ▲
                                     F4 tumour markers ─┘
```

## Do this first (day one)

Before touching anything else, hand YD the mock patient file:

```bash
cp data/mock_patient.json ../shared/
```

`data/mock_patient.json` is hand-written, already validates against the
schema, and contains the anchor case — a CYP2D6 `*4/*4` poor metabolizer
whose tumour retains PGR expression. YD can build the entire rules engine and
report against it without waiting for PharmCAT to work.

This is the single most important thing in this repo. Everything else can slip
a day; this cannot.

## Setup

```bash
conda create -n ovpgx python=3.11
conda activate ovpgx
conda install -c bioconda bcftools htslib
pip install -r requirements.txt
docker pull pgkb/pharmcat:latest
```

**Windows:** bcftools and bgzip are Unix tools. Run everything inside WSL.
Budget half a day for this and do it on day one, not day five.

## Run order

```bash
# F1 — build the cohort (~30 min depending on download speed)
python -m src.f1_cohort \
    --positions reference/pharmcat_positions.vcf \
    --source-vcfs raw/ALL.chr*.vcf.gz \
    --panel reference/integrated_call_samples_v3.20130502.ALL.panel \
    --out-dir work/cohort \
    --n-samples 200

# F2 — smoke test on 3 patients FIRST, then the full cohort
python -m src.f2_pharmcat --cohort-dir work/cohort \
    --out-dir work/pharmcat --limit 3
python -m src.f2_pharmcat --cohort-dir work/cohort --out-dir work/pharmcat

# F3 — INSPECT the report structure before parsing (see warning below)
python -m src.f3_phenotype --inspect work/pharmcat/HG00096/*.json
python -m src.f3_phenotype \
    --pharmcat-dir work/pharmcat \
    --manifest work/cohort/cohort_manifest.json \
    --out-dir out/patients

# F4 — attach tumour markers
python -m src.f4_tumour_markers --patients-dir out/patients --mode sample
python -m src.f4_tumour_markers --patients-dir out/patients \
    --mode case --patient-id HG00096 --profile fgfr_altered
```

## ⚠ Verify before trusting

**`extract_gene_calls` in `f3_phenotype.py` has not been tested against a real
PharmCAT report.** The report JSON layout has changed between releases, and I
wrote the parser defensively against three known shapes without being able to
run the tool. Run `--inspect` on your first real report and confirm the key
paths before you generate 200 records. A silently wrong parse produces
confident wrong phenotypes, which is this system's worst failure mode.

If `--inspect` finds no gene blocks, add your release's layout to
`_iter_gene_blocks()`. That function is the only place release variation lives.

**Placeholder data:** the TCGA-OV marker frequencies in `f4_tumour_markers.py`
are made up. Replace them with counts you compute from cBioPortal, and cite
your own numbers in the report.

## Design decisions worth defending in the viva

**Indeterminate is never coerced.** An uncallable gene stays `Indeterminate`
rather than defaulting to Normal Metabolizer. The tests enforce this. Silently
promoting an unknown genotype to normal would make the system recommend a
standard dose for a patient whose metabolism is unknown — the exact error a
CDS exists to prevent.

**Absent genes are explicit.** If PharmCAT never reports a core gene, F3 adds
an explicit Indeterminate record with a warning. Otherwise a missing gene and
a gene with nothing to flag look identical to YD's engine.

**Ancestry travels with every patient.** `super_population` is required for
the R3 coverage analysis, so it is carried from the cohort manifest rather
than looked up later.

**Sampling is stratified and seeded.** Equal draws per super-population make
the ancestry comparison cleaner than the panel's natural proportions. The seed
(`20261203`) is fixed — quote it in the methods.

**HRD is conditioned on BRCA.** Drawing them independently would produce
biologically impossible patients (BRCA-altered but HRD-negative). The tests
check this.

**BCHE is deliberately absent from the callable panel.** It sits in the
knowledge base as the secondary anchor, but PharmCAT cannot call it. Putting
it in `CORE_PGX_GENES` would emit an Indeterminate row for every patient and
disguise a coverage gap as a failed call. A test enforces the exclusion.

**A negative recommendation is still a recommendation.** PGR-negative
patients — the majority in our data — get an explicit statement that
endocrine therapy is unlikely to help, not silence.

**Patients are composites, and say so.** TCGA germline data is
controlled-access, so tumour profiles and germline genotypes come from
different sources. Every record carries `tumour_markers_synthetic: true`.
State this plainly in the report rather than implying one person.

## Tests

```bash
pytest -q
```

29 checks covering schema validation, phenotype normalisation, absent-gene
handling, report-layout parsing, and the BRCA/HRD correlation.

## Repo layout

```
src/schema.py              the contract — freeze this early
src/f1_cohort.py           1000 Genomes → per-patient VCFs
src/f2_pharmcat.py         PharmCAT preprocessor + pipeline
src/f3_phenotype.py        reports → patient JSON
src/f4_tumour_markers.py   TCGA-OV marker profiles
data/mock_patient.json     hand-written, give to YD on day one
tests/test_schema.py       contract tests
```
