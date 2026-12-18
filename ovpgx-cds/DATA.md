# What to download, and in what order

Everything here is free and open-access. No applications, no institutional
sign-off. Total download is roughly 15–30 GB depending on how many
chromosomes you take.

Do the three **day-one** items first. They are the ones that block other work.

---

## Day one

### 1. PharmCAT release — ZAI

https://github.com/PharmGKB/PharmCAT/releases

Download the latest release assets. You need two things:

| File | Why |
|---|---|
| `pharmcat_positions.vcf` | The list of positions to trim your VCFs to. F1 cannot run without it |
| `pharmcat-pipeline-X.Y.Z.tar.gz` or the Docker image | The caller itself |

Docker is easier — no Java setup:

```bash
docker pull pgkb/pharmcat:latest
docker run --rm pgkb/pharmcat:latest /pharmcat/pharmcat_pipeline --version
```

**Record the version number.** It goes in your methods section, and gene
coverage differs between releases.

### 2. 1000 Genomes sample panel — ZAI

Small file, ~100 KB. Maps each sample to its population and super-population.

Search the 1000 Genomes FTP for
`integrated_call_samples_v3.20130502.ALL.panel`. Your R3 ancestry analysis
depends entirely on this file.

### 3. ClinPGx API check — YD

No download. Just confirm the API answers:

```bash
curl "https://api.clinpgx.org/v1/data/gene?symbol=CYP2C9"
```

Rate limit is 2 requests per second — add a `time.sleep(0.5)` in any loop.

---

## Week one

### 4. 1000 Genomes VCFs (GRCh38) — ZAI

The big download. Available from the 1000 Genomes FTP and from the
IGSR site (`internationalgenome.org`).

**Take only the chromosomes you need.** Your genes sit on:

| Chromosome | Genes |
|---|---|
| chr1 | DPYD |
| chr7 | CYP3A4, CYP3A5 |
| chr10 | CYP2C8, CYP2C9, CYP2C19 |
| chr12 | SLCO1B1 |
| chr16 | VKORC1 |
| chr22 | CYP2D6, UGT1A1 |

Six files instead of twenty-two. Still 10–20 GB, so start it before you go
to bed.

> **Check the build.** PharmCAT needs GRCh38. If you download a GRCh37 /
> hg19 release, every position will be wrong and PharmCAT will silently
> find nothing. The filename usually says. If unsure, check the `##contig`
> lines in the header for sequence lengths.

### 5. GeT-RM reference genotypes — ZAI

This is the ground truth for R1, and it needs transcribing rather than
downloading.

Search for the CDC GeT-RM pharmacogenetic reference material papers
(Pratt et al.). They publish consensus genotype tables for Coriell samples.
Many GeT-RM samples are also in 1000 Genomes, which is what makes this work.

Build `data/getrm_truth.tsv` by hand:

```
sample	gene	diplotype
NA12878	CYP2C9	*1/*1
NA12878	CYP2C19	*1/*17
...
```

Transcribe only the genes and samples you actually use. Twenty rows is
plenty. **Cross-check every row against the paper** — a transcription error
here becomes a false discordance in your headline result.

### 6. CPIC guideline tables — YD

https://cpicpgx.org/guidelines/

For each gene–drug pair in `data/knowledge_base.json`, open the guideline,
find the phenotype-to-recommendation table, and:

1. Replace the `action` text with the guideline's own wording
2. Confirm the `source` URL resolves
3. Set `verified: true`
4. Add a test case to `data/cpic_test_cases.json` for every phenotype the
   guideline covers

The engine withholds unverified rules, so nothing works properly until this
is done. Budget a full day; it is the most important day of YD's build.

### 7. FDA pharmacogenomic biomarker table — YD

Search for "FDA Table of Pharmacogenomic Biomarkers in Drug Labeling". It
is a single downloadable table.

Use it for erdafitinib, where no CPIC guideline exists. For the actual label
text, go to DailyMed (dailymed.nlm.nih.gov) and read **Section 12.5,
Pharmacogenomics**.

### 8. TCGA-OV — ZAI

Use **cBioPortal**, not the GDC Portal. cBioPortal gives you a clean TSV in
three clicks; the GDC gives you a manifest and a client to install.

1. cbioportal.org → search "Ovarian Serous Cystadenocarcinoma (TCGA)"
2. Select the PanCancer Atlas study
3. Query BRCA1, BRCA2, RAD51C, RAD51D, PALB2, FGFR2
4. Download the mutation and CNA tables

**Compute your own frequencies** from this and replace the placeholders in
`f4_tumour_markers.py`. Cite your own numbers, not mine.

---

## Optional

| Source | For | Needed? |
|---|---|---|
| gnomAD | Allele frequencies by population | Only if you want population-specific frequency context beyond 1000 Genomes |
| ClinVar VCF | BRCA1/2 classification | Yes if you score real variants; skip if using composite profiles |
| PharmVar | Star allele definitions | PharmCAT bundles these. Download only to inspect definitions |
| CIViC | Somatic evidence | Nice to have, not load-bearing |

---

## Disk and time

| Item | Size | Time |
|---|---|---|
| PharmCAT + positions | ~500 MB | 10 min |
| 1000 Genomes, 6 chromosomes | 10–20 GB | 2–6 hrs |
| After F1 trimming | ~50 MB | — |
| cBioPortal tables | ~10 MB | 5 min |
| Everything else | <100 MB | 30 min |

The trimming step in F1 is what makes the rest fast. Run it once and the
10 GB becomes 50 MB.

---

## Before you build anything

**The anchor is settled: PGR, with BCHE secondary.** FGFR2 did not appear in
the top fifteen and is no longer load-bearing. It stays in the knowledge base
as a demoted third arm, which is useful — it shows the system generalises
beyond the gene it was built around.

Two things still to check for the report:

1. **FGFR2's actual rank**, for one honest sentence in the methods. If it
   sits outside the top fifty, say so and move on. If the GWAS signal came
   from a breast or combined breast/ovarian study — likely, given FGFR2 is a
   well-known breast locus and your download included child traits — that is
   worth a sentence about how combined-phenotype associations propagate
   through a multi-evidence score.
2. **GREB1's discordance.** It is the only `FALSE` in your concordance
   column: RNA down 2.6, protein up 0.90. Your coursework asked you to
   interpret a discordant gene, and this one is in the hormone pathway
   alongside your anchor. It belongs in the report.
