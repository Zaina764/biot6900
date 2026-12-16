#!/usr/bin/env python3
"""
OvPGx-CDS - a pharmacogenomic clinical decision support prototype
for ovarian carcinoma.  Single-file edition.

THE ANCHOR
    PGR ranked #2 in our own multi-omics integration, and GREB1 (#15) and
    MAOA (#5) are also oestrogen-regulated, so the hormone axis is a theme
    the pipeline surfaced rather than one we imposed.  PGR status guides
    endocrine therapy, tamoxifen is activated by CYP2D6, and CPIC publishes
    a Level A guideline for that pair.  Target and pharmacogene therefore
    meet at a Tier 1 decision.

    Secondary arm: BCHE (#13), strongly downregulated in our data, governs
    succinylcholine clearance, which matters because these patients have
    debulking surgery.  PharmCAT cannot call BCHE, so it is a documented
    coverage gap rather than a working arm.

EIGHT FEATURES
    F1  patient cohort        1000 Genomes GRCh38 -> per-patient VCFs
    F2  star-allele calling   PharmCAT preprocessor + named allele matcher
    F3  phenotype assignment  reports -> the patient JSON contract
    F4  tumour markers        PGR, BCHE, GREB1, BRCA1/2, HRD, FGFR2
    F5  knowledge graph       Neo4j; genes, drugs, guidelines, evidence
    F6  rules engine          phenotype x drug -> graded recommendations
    F7  clinician report      Streamlit, one page per patient
    F8  validation            GeT-RM concordance + CPIC guideline cases

USAGE
    python ovpgx.py init                 # write the data files, then edit them
    python ovpgx.py rules --patient data/mock_patient.json --allow-unverified
    python ovpgx.py cohort   --help
    python ovpgx.py pharmcat --help
    python ovpgx.py phenotype --help
    python ovpgx.py markers  --help
    python ovpgx.py graph    --build --stats --anchor-path
    python ovpgx.py validate --stream 2 --cases data/cpic_test_cases.json
    python ovpgx.py selftest             # no external data needed

    streamlit run ovpgx.py -- report --patients-dir out/patients

REQUIREMENTS
    pip install pandas cyvcf2 neo4j streamlit pytest
    conda install -c bioconda bcftools htslib     # NOT pip packages
    docker pull pgkb/pharmcat:latest

SAFETY NOTE
    Every rule in the knowledge base starts with "verified": false and the
    engine withholds it.  Open each rule's source, confirm the wording
    against the guideline, then set the flag.  --allow-unverified exists for
    development only and stamps the output as such.

    Synthetic data only.  Not for clinical use.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import random
import re
import shutil
import subprocess
import sys
from collections import defaultdict
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

try:
    from neo4j import GraphDatabase
except ImportError:
    GraphDatabase = None

HERE = Path(__file__).resolve().parent
KB_PATH = HERE / "data" / "knowledge_base.json"
CASES_PATH = HERE / "data" / "cpic_test_cases.json"
MOCK_PATH = HERE / "data" / "mock_patient.json"


# ==========================================================================
# EMBEDDED DATA - written to disk by `python ovpgx.py init`
# ==========================================================================
#
# Kept inline so this file is self-contained.  `init` writes them out as
# editable JSON; everything afterwards reads the files on disk, so your
# verified rules are never overwritten.

DEFAULT_KNOWLEDGE_BASE = json.loads(r"""
{
  "_README": [
    "Every rule starts verified:false. YD must open the source, confirm the",
    "recommendation text against the actual guideline, replace the action",
    "text with the guideline's own wording, and set verified:true.",
    "The engine withholds unverified rules unless --allow-unverified.",
    "",
    "No specific doses are written here on purpose, with one exception",
    "(tamoxifen 40 mg/day) which is quoted directly from the CPIC table and",
    "still needs verifying at the source before use."
  ],
  "schema_version": "1.1.0",
  "anchor_target": "PGR",
  "secondary_target": "BCHE",
  "_anchor_note": [
    "PGR ranked #2 in our own multi-omics integration. GREB1 (#15) and MAOA",
    "(#5) are also oestrogen-regulated, so the hormone axis is a theme the",
    "pipeline surfaced rather than one we imposed. PGR status guides",
    "endocrine therapy; tamoxifen is activated by CYP2D6; CPIC has a Level A",
    "guideline for that pair. Target and pharmacogene therefore meet at a",
    "Tier 1 decision.",
    "",
    "BCHE (#13) is the secondary arm. Low butyrylcholinesterase prolongs",
    "paralysis after succinylcholine, and these patients have debulking",
    "surgery. Our data shows BCHE strongly down (log2fc -8.3).",
    "",
    "FGFR2 is retained only as a demoted third arm: it did not appear in our",
    "top 15, so it is no longer load-bearing."
  ],
  "tiers": {
    "1": "CPIC Level A - published clinical guideline",
    "2": "FDA label - pharmacogenomic statement, no CPIC guideline",
    "3": "Research only - literature evidence, not actionable"
  },
  "indications": [
    {
      "id": "IND-PGR-POS-TAM",
      "marker": "PGR",
      "state": "Positive",
      "drug": "tamoxifen",
      "drug_class": "selective oestrogen receptor modulator",
      "action": "Hormone receptor expression retained. Endocrine therapy may be considered.",
      "tier": 1,
      "source": "https://cpicpgx.org/guidelines/cpic-guideline-for-tamoxifen-based-on-cyp2d6-genotype/",
      "caveat": "The CPIC tamoxifen guideline was developed for breast cancer. Applying it to ovarian carcinoma is an extension beyond its stated scope. State this explicitly in the report.",
      "verified": false
    },
    {
      "id": "IND-PGR-NEG-NOTE",
      "marker": "PGR",
      "state": "Negative",
      "drug": "aromatase inhibitor",
      "drug_class": "aromatase inhibitor",
      "action": "Hormone receptor expression lost or reduced. Benefit from endocrine therapy is less likely. If endocrine therapy is pursued, an aromatase inhibitor avoids the CYP2D6 activation step entirely.",
      "tier": 3,
      "source": "https://www.clinpgx.org/",
      "caveat": "Our cohort shows PGR strongly downregulated, so this is the branch most patients will take. A recommendation against a therapy is still a recommendation; do not treat it as a null result.",
      "verified": false
    },
    {
      "id": "IND-BCHE-LOW-SUX",
      "marker": "BCHE",
      "state": "Positive",
      "drug": "succinylcholine",
      "drug_class": "depolarising neuromuscular blocker",
      "action": "Reduced butyrylcholinesterase activity. Prolonged neuromuscular blockade is possible if succinylcholine is used for induction. Flag to anaesthesia before debulking surgery.",
      "tier": 2,
      "source": "https://www.clinpgx.org/",
      "caveat": "Our evidence is tumour expression, not germline genotype, and PharmCAT does not call BCHE. Expression and genotype are different claims. Do not conflate them.",
      "verified": false
    },
    {
      "id": "IND-BRCA1-PARP",
      "marker": "BRCA1",
      "state": "Positive",
      "drug": "olaparib",
      "drug_class": "PARP inhibitor",
      "action": "BRCA1 alteration present. PARP inhibitor therapy is indicated per label and guidelines.",
      "tier": 1,
      "source": "https://www.accessdata.fda.gov/scripts/cder/daf/",
      "verified": false
    },
    {
      "id": "IND-BRCA2-PARP",
      "marker": "BRCA2",
      "state": "Positive",
      "drug": "olaparib",
      "drug_class": "PARP inhibitor",
      "action": "BRCA2 alteration present. PARP inhibitor therapy is indicated per label and guidelines.",
      "tier": 1,
      "source": "https://www.accessdata.fda.gov/scripts/cder/daf/",
      "verified": false
    },
    {
      "id": "IND-HRD-PARP",
      "marker": "HRD",
      "state": "Positive",
      "drug": "niraparib",
      "drug_class": "PARP inhibitor",
      "action": "Homologous recombination deficiency present. PARP inhibitor maintenance may be considered.",
      "tier": 1,
      "source": "https://www.accessdata.fda.gov/scripts/cder/daf/",
      "verified": false
    },
    {
      "id": "IND-BRCA-RUCA",
      "marker": "BRCA1",
      "state": "Positive",
      "drug": "rucaparib",
      "drug_class": "PARP inhibitor",
      "action": "BRCA alteration present. Rucaparib is an alternative PARP inhibitor option.",
      "tier": 1,
      "source": "https://www.accessdata.fda.gov/scripts/cder/daf/",
      "note": "Kept deliberately as the negative-control arm. See PGX-CYP2D6-RUCA.",
      "verified": false
    },
    {
      "id": "IND-FGFR2-ERDA",
      "marker": "FGFR2",
      "state": "Positive",
      "drug": "erdafitinib",
      "drug_class": "FGFR inhibitor",
      "action": "FGFR alteration present. FGFR inhibitor therapy may be considered.",
      "tier": 2,
      "source": "https://dailymed.nlm.nih.gov/",
      "caveat": "Demoted arm. FGFR2 did not appear in our top 15, and erdafitinib is approved for urothelial carcinoma, not ovarian. Retained to show the system generalises beyond its anchor.",
      "verified": false
    }
  ],
  "supportive_drugs": [
    {
      "drug": "warfarin",
      "reason": "Venous thromboembolism is common in ovarian carcinoma. Our own data shows PROS1 (Protein S, an endogenous anticoagulant) downregulated at rank 6, which is consistent with a prothrombotic state.",
      "always_consider": true
    },
    {
      "drug": "ondansetron",
      "reason": "Antiemetic given routinely with platinum-taxane chemotherapy.",
      "always_consider": true
    },
    {
      "drug": "paclitaxel",
      "reason": "First-line chemotherapy backbone.",
      "always_consider": true
    },
    {
      "drug": "succinylcholine",
      "reason": "Used for induction at debulking surgery.",
      "always_consider": true
    },
    {
      "drug": "simvastatin",
      "reason": "Common comorbidity medication in this age group.",
      "always_consider": false
    },
    {
      "drug": "irinotecan",
      "reason": "Used in some later-line regimens.",
      "always_consider": false
    }
  ],
  "pgx_rules": [
    {
      "id": "PGX-CYP2D6-TAM-PM",
      "gene": "CYP2D6",
      "phenotypes": [
        "Poor Metabolizer"
      ],
      "drug": "tamoxifen",
      "severity": "caution",
      "action": "Lower endoxifen concentrations than normal metabolizers, and a higher risk of breast cancer recurrence. CPIC recommends an alternative hormonal therapy: an aromatase inhibitor for postmenopausal women, or an aromatase inhibitor with ovarian function suppression in premenopausal women. Tamoxifen at 40 mg/day raises endoxifen but does not normalise it, and may be considered only if aromatase inhibitors are contraindicated.",
      "tier": 1,
      "source": "https://cpicpgx.org/guidelines/cpic-guideline-for-tamoxifen-based-on-cyp2d6-genotype/",
      "citation": "Goetz MP, Sangkuhl K, Guchelaar HJ, Schwab M, et al. CPIC Guideline for CYP2D6 and Tamoxifen Therapy. Clin Pharmacol Ther. 2018;103(5):770-777. PMID 29385237.",
      "evidence_note": "ANCHOR RULE. Text drawn from CPIC Table 3, activity score 0 row. Note the guideline's scope is breast cancer, not ovarian.",
      "verified": false,
      "activity_score": "0",
      "classification": "Strong",
      "source_text_from": "CPIC Table 3 (Goetz 2018), via NCBI Bookshelf NBK247013"
    },
    {
      "id": "PGX-CYP2D6-TAM-IM",
      "gene": "CYP2D6",
      "phenotypes": [
        "Intermediate Metabolizer"
      ],
      "drug": "tamoxifen",
      "severity": "note",
      "action": "Lower endoxifen concentrations than normal metabolizers, and a higher risk of recurrence. CPIC advises considering an aromatase inhibitor for postmenopausal women, or an aromatase inhibitor with ovarian function suppression in premenopausal women. If aromatase inhibitors are contraindicated, a higher FDA-approved tamoxifen dose of 40 mg/day may be considered. Avoid CYP2D6 inhibitors, strong through weak.",
      "tier": 1,
      "source": "https://cpicpgx.org/guidelines/cpic-guideline-for-tamoxifen-based-on-cyp2d6-genotype/",
      "evidence_note": "CPIC Table 3, activity score 0.5 row. Weaker than the poor metabolizer recommendation: 'consider', not 'recommend'.",
      "verified": false,
      "activity_score": "0.5",
      "classification": "Moderate",
      "citation": "Goetz MP, Sangkuhl K, Guchelaar HJ, Schwab M, et al. CPIC Guideline for CYP2D6 and Tamoxifen Therapy. Clin Pharmacol Ther. 2018;103(5):770-777. PMID 29385237.",
      "source_text_from": "CPIC Table 3 (Goetz 2018), via NCBI Bookshelf NBK247013"
    },
    {
      "id": "PGX-CYP2D6-TAM-UM",
      "gene": "CYP2D6",
      "phenotypes": [
        "Ultrarapid Metabolizer"
      ],
      "drug": "tamoxifen",
      "severity": "none",
      "action": "Endoxifen concentrations are expected to be therapeutic. Use standard of care dosing, tamoxifen 20 mg/day. Avoid moderate and strong CYP2D6 inhibitors.",
      "tier": 1,
      "source": "https://cpicpgx.org/guidelines/cpic-guideline-for-tamoxifen-based-on-cyp2d6-genotype/",
      "verified": false,
      "activity_score": ">2.0",
      "classification": "Strong",
      "evidence_note": "CPIC Table 3, activity score >2.0 row. Identical advice to normal metabolizers - worth noting in the report that an ultrarapid result changes nothing here, unlike for ondansetron.",
      "citation": "Goetz MP, Sangkuhl K, Guchelaar HJ, Schwab M, et al. CPIC Guideline for CYP2D6 and Tamoxifen Therapy. Clin Pharmacol Ther. 2018;103(5):770-777. PMID 29385237.",
      "source_text_from": "CPIC Table 3 (Goetz 2018), via NCBI Bookshelf NBK247013"
    },
    {
      "id": "PGX-CYP2D6-TAM-NM",
      "gene": "CYP2D6",
      "phenotypes": [
        "Normal Metabolizer"
      ],
      "drug": "tamoxifen",
      "severity": "none",
      "action": "Endoxifen concentrations are expected to be therapeutic. Use standard of care dosing, tamoxifen 20 mg/day. Avoid moderate and strong CYP2D6 inhibitors.",
      "tier": 1,
      "source": "https://cpicpgx.org/guidelines/cpic-guideline-for-tamoxifen-based-on-cyp2d6-genotype/",
      "verified": false,
      "activity_score": "1.5-2.0",
      "classification": "Strong",
      "evidence_note": "CPIC Table 3, activity score 1.5-2.0 row.",
      "citation": "Goetz MP, Sangkuhl K, Guchelaar HJ, Schwab M, et al. CPIC Guideline for CYP2D6 and Tamoxifen Therapy. Clin Pharmacol Ther. 2018;103(5):770-777. PMID 29385237.",
      "source_text_from": "CPIC Table 3 (Goetz 2018), via NCBI Bookshelf NBK247013"
    },
    {
      "id": "PGX-BCHE-SUX",
      "gene": "BCHE",
      "phenotypes": [
        "Poor Metabolizer",
        "Intermediate Metabolizer"
      ],
      "drug": "succinylcholine",
      "severity": "caution",
      "action": "Reduced butyrylcholinesterase activity prolongs succinylcholine effect. Anaesthesia should be informed before induction.",
      "tier": 2,
      "source": "https://www.clinpgx.org/",
      "evidence_note": "SECONDARY ANCHOR, AND A KNOWN GAP. PharmCAT does not call BCHE, so this rule will never fire from our pipeline. We keep it to show the architecture supports the gene and to make the coverage gap explicit. Report it as a limitation, not a feature.",
      "verified": false
    },
    {
      "id": "PGX-CYP2C9-VKORC1-WARF",
      "gene": "CYP2C9",
      "companion_gene": "VKORC1",
      "phenotypes": [
        "Poor Metabolizer",
        "Intermediate Metabolizer"
      ],
      "drug": "warfarin",
      "severity": "caution",
      "action": "Reduced warfarin clearance. A lower starting dose is indicated. Use the CPIC dosing algorithm for the specific dose.",
      "tier": 1,
      "source": "https://cpicpgx.org/guidelines/guideline-for-warfarin-and-cyp2c9-and-vkorc1/",
      "verified": false
    },
    {
      "id": "PGX-VKORC1-WARF-SENS",
      "gene": "VKORC1",
      "phenotypes": [
        "Increased Sensitivity"
      ],
      "drug": "warfarin",
      "severity": "caution",
      "action": "Increased warfarin sensitivity. Combine with CYP2C9 status in the CPIC dosing algorithm.",
      "tier": 1,
      "source": "https://cpicpgx.org/guidelines/guideline-for-warfarin-and-cyp2c9-and-vkorc1/",
      "verified": false
    },
    {
      "id": "PGX-CYP2D6-ONDAN-UM",
      "gene": "CYP2D6",
      "phenotypes": [
        "Ultrarapid Metabolizer"
      ],
      "drug": "ondansetron",
      "severity": "caution",
      "action": "Ultrarapid metabolism reduces ondansetron efficacy. Select an alternative antiemetic not metabolized by CYP2D6.",
      "tier": 1,
      "source": "https://cpicpgx.org/guidelines/cpic-guideline-for-ondansetron-and-tropisetron-based-on-cyp2d6-genotype/",
      "evidence_note": "Note the interaction with the tamoxifen rules: one CYP2D6 result drives two different drug decisions in opposite directions. Good demo material.",
      "verified": false
    },
    {
      "id": "PGX-UGT1A1-IRINO",
      "gene": "UGT1A1",
      "phenotypes": [
        "Poor Metabolizer"
      ],
      "drug": "irinotecan",
      "severity": "caution",
      "action": "Reduced UGT1A1 activity increases the risk of severe neutropenia. A reduced starting dose is indicated.",
      "tier": 1,
      "source": "https://cpicpgx.org/guidelines/",
      "verified": false
    },
    {
      "id": "PGX-SLCO1B1-SIMVA",
      "gene": "SLCO1B1",
      "phenotypes": [
        "Poor Metabolizer",
        "Intermediate Metabolizer",
        "Decreased Sensitivity"
      ],
      "drug": "simvastatin",
      "severity": "caution",
      "action": "Decreased transporter function increases myopathy risk. Consider an alternative statin or a lower dose.",
      "tier": 1,
      "source": "https://cpicpgx.org/guidelines/cpic-guideline-for-statins/",
      "verified": false
    },
    {
      "id": "PGX-CYP2D6-RUCA",
      "gene": "CYP2D6",
      "phenotypes": [
        "Poor Metabolizer",
        "Intermediate Metabolizer",
        "Ultrarapid Metabolizer"
      ],
      "drug": "rucaparib",
      "severity": "none",
      "action": "No dose adjustment. Although the label names CYP2D6 as the principal metabolizing enzyme, population pharmacokinetic analysis found comparable clearance across CYP2D6 phenotypes.",
      "tier": 3,
      "source": "https://pmc.ncbi.nlm.nih.gov/articles/PMC6585632",
      "evidence_note": "NEGATIVE CONTROL. Pairs directly against the tamoxifen rules: same gene, same phenotype, opposite conclusion. This is the sharpest single point the project can make.",
      "verified": false
    },
    {
      "id": "PGX-CYP2C9-ERDA-PM",
      "gene": "CYP2C9",
      "phenotypes": [
        "Poor Metabolizer"
      ],
      "drug": "erdafitinib",
      "severity": "caution",
      "action": "Reduced CYP2C9 function. Increased erdafitinib exposure is predicted. Monitor closely for adverse reactions.",
      "tier": 2,
      "source": "https://dailymed.nlm.nih.gov/",
      "evidence_note": "Based on PBPK simulation. The label states no clinical data exist for this genotype.",
      "verified": false
    },
    {
      "id": "PGX-CYP2C8-PACLI",
      "gene": "CYP2C8",
      "phenotypes": [
        "Poor Metabolizer",
        "Intermediate Metabolizer"
      ],
      "drug": "paclitaxel",
      "severity": "none",
      "action": "Research-level association only. No guideline exists and no action is indicated.",
      "tier": 3,
      "source": "https://www.clinpgx.org/",
      "verified": false
    },
    {
      "id": "PGX-CYP2D6-TAM-AS1",
      "gene": "CYP2D6",
      "phenotypes": [
        "Normal Metabolizer",
        "Intermediate Metabolizer"
      ],
      "activity_score": "1.0",
      "drug": "tamoxifen",
      "severity": "note",
      "action": "Activity score 1.0. CPIC notes that classification as normal or intermediate metabolizer remains contested at this score, and the recommendation depends on which alleles produced it. Endoxifen is lower than in normal metabolizers. Consider an aromatase inhibitor, or tamoxifen 40 mg/day if aromatase inhibitors are contraindicated.",
      "tier": 1,
      "classification": "Moderate where a *10 allele is present; Optional otherwise",
      "source": "https://cpicpgx.org/guidelines/cpic-guideline-for-tamoxifen-based-on-cyp2d6-genotype/",
      "citation": "Goetz MP, Sangkuhl K, Guchelaar HJ, Schwab M, et al. CPIC Guideline for CYP2D6 and Tamoxifen Therapy. Clin Pharmacol Ther. 2018;103(5):770-777. PMID 29385237.",
      "source_text_from": "CPIC Table 3 (Goetz 2018), activity score 1.0 rows",
      "evidence_note": "CPIC gives two different strength ratings for the same score depending on the *10 allele, because the non-*10 recommendation is extrapolated. Our schema carries phenotype, not activity score, so this rule CANNOT fire correctly as written. Decide whether to add activity_score to the patient contract or drop this rule, and say which in the report. A genuine limitation, not an oversight.",
      "verified": false
    }
  ]
}
""")

DEFAULT_TEST_CASES = json.loads(r"""
{
  "_README": "One case per phenotype each guideline covers. Build these by reading the guideline tables, not from memory. forbid_rules catches over-firing: a rule that fires when it should not is as wrong as one that fails to fire.",
  "cases": [
    {
      "id": "TC-ANCHOR-PGR-POS-CYP2D6-PM",
      "description": "THE ANCHOR CASE. Hormone receptor retained plus CYP2D6 poor metabolizer. Both halves of the system must fire, and the recommendation is to use a different endocrine agent.",
      "gene_calls": [
        {
          "gene": "CYP2D6",
          "diplotype": "*4/*4",
          "call_type": "metabolizer",
          "phenotype": "Poor Metabolizer"
        }
      ],
      "tumour_markers": [
        {
          "marker": "PGR",
          "state": "Positive"
        }
      ],
      "expect_rules": [
        "PGX-CYP2D6-TAM-PM"
      ],
      "forbid_rules": [
        "PGX-CYP2D6-TAM-NM",
        "PGX-CYP2D6-TAM-UM"
      ]
    },
    {
      "id": "TC-PGR-NEG-NO-TAM-RULE",
      "description": "Hormone receptor lost. Tamoxifen is not indicated, so no CYP2D6 tamoxifen modifier should appear even in a poor metabolizer.",
      "gene_calls": [
        {
          "gene": "CYP2D6",
          "diplotype": "*4/*4",
          "call_type": "metabolizer",
          "phenotype": "Poor Metabolizer"
        }
      ],
      "tumour_markers": [
        {
          "marker": "PGR",
          "state": "Negative"
        }
      ],
      "expect_rules": [],
      "forbid_rules": [
        "PGX-CYP2D6-TAM-PM"
      ]
    },
    {
      "id": "TC-TAM-NM",
      "description": "CYP2D6 normal metabolizer on tamoxifen: standard dosing, no caution",
      "gene_calls": [
        {
          "gene": "CYP2D6",
          "diplotype": "*1/*1",
          "call_type": "metabolizer",
          "phenotype": "Normal Metabolizer"
        }
      ],
      "tumour_markers": [
        {
          "marker": "PGR",
          "state": "Positive"
        }
      ],
      "expect_rules": [
        "PGX-CYP2D6-TAM-NM"
      ],
      "forbid_rules": [
        "PGX-CYP2D6-TAM-PM"
      ]
    },
    {
      "id": "TC-TAM-IM-CONTESTED",
      "description": "CYP2D6 intermediate metabolizer. CPIC flags this phenotype as contested; the system must represent the uncertainty rather than resolving it.",
      "gene_calls": [
        {
          "gene": "CYP2D6",
          "diplotype": "*1/*4",
          "call_type": "metabolizer",
          "phenotype": "Intermediate Metabolizer"
        }
      ],
      "tumour_markers": [
        {
          "marker": "PGR",
          "state": "Positive"
        }
      ],
      "expect_rules": [
        "PGX-CYP2D6-TAM-IM"
      ],
      "forbid_rules": [
        "PGX-CYP2D6-TAM-PM"
      ]
    },
    {
      "id": "TC-TAM-UM",
      "description": "CYP2D6 ultrarapid on tamoxifen: standard dose per CPIC",
      "gene_calls": [
        {
          "gene": "CYP2D6",
          "diplotype": "*1/*1xN",
          "call_type": "metabolizer",
          "phenotype": "Ultrarapid Metabolizer"
        }
      ],
      "tumour_markers": [
        {
          "marker": "PGR",
          "state": "Positive"
        }
      ],
      "expect_rules": [
        "PGX-CYP2D6-TAM-UM"
      ],
      "forbid_rules": [
        "PGX-CYP2D6-TAM-PM"
      ]
    },
    {
      "id": "TC-ONE-GENE-TWO-DIRECTIONS",
      "description": "KEY CASE. A single CYP2D6 ultrarapid result pushes tamoxifen toward standard dosing and ondansetron toward an alternative agent. One genotype, two drugs, opposite conclusions.",
      "gene_calls": [
        {
          "gene": "CYP2D6",
          "diplotype": "*1/*1xN",
          "call_type": "metabolizer",
          "phenotype": "Ultrarapid Metabolizer"
        }
      ],
      "tumour_markers": [
        {
          "marker": "PGR",
          "state": "Positive"
        }
      ],
      "expect_rules": [
        "PGX-CYP2D6-TAM-UM",
        "PGX-CYP2D6-ONDAN-UM"
      ],
      "forbid_rules": []
    },
    {
      "id": "TC-TAM-INDETERMINATE",
      "description": "An uncallable CYP2D6 must fire no tamoxifen rule at all",
      "gene_calls": [
        {
          "gene": "CYP2D6",
          "diplotype": "Unknown/Unknown",
          "call_type": "metabolizer",
          "phenotype": "Indeterminate"
        }
      ],
      "tumour_markers": [
        {
          "marker": "PGR",
          "state": "Positive"
        }
      ],
      "expect_rules": [],
      "forbid_rules": [
        "PGX-CYP2D6-TAM-PM",
        "PGX-CYP2D6-TAM-NM",
        "PGX-CYP2D6-TAM-IM",
        "PGX-CYP2D6-TAM-UM"
      ]
    },
    {
      "id": "TC-RUCA-NEGATIVE-CONTROL",
      "description": "Same gene and same phenotype as the anchor, opposite conclusion. CYP2D6 poor metabolizer changes tamoxifen but not rucaparib.",
      "gene_calls": [
        {
          "gene": "CYP2D6",
          "diplotype": "*4/*4",
          "call_type": "metabolizer",
          "phenotype": "Poor Metabolizer"
        }
      ],
      "tumour_markers": [
        {
          "marker": "BRCA1",
          "state": "Positive"
        }
      ],
      "expect_rules": [
        "PGX-CYP2D6-RUCA"
      ],
      "forbid_rules": [
        "PGX-CYP2D6-TAM-PM"
      ]
    },
    {
      "id": "TC-BCHE-COVERAGE-GAP",
      "description": "DOCUMENTS A KNOWN GAP. BCHE is in the knowledge base but PharmCAT cannot call it, so no gene_call exists and the rule can never fire from our pipeline. This case asserts current behaviour so the gap stays visible.",
      "gene_calls": [],
      "tumour_markers": [
        {
          "marker": "BCHE",
          "state": "Positive"
        }
      ],
      "expect_rules": [],
      "forbid_rules": [
        "PGX-BCHE-SUX"
      ]
    },
    {
      "id": "TC-WARF-PM",
      "description": "CYP2C9 poor metabolizer on warfarin triggers a lower starting dose",
      "gene_calls": [
        {
          "gene": "CYP2C9",
          "diplotype": "*3/*3",
          "call_type": "metabolizer",
          "phenotype": "Poor Metabolizer"
        }
      ],
      "expect_rules": [
        "PGX-CYP2C9-VKORC1-WARF"
      ],
      "forbid_rules": []
    },
    {
      "id": "TC-WARF-NM",
      "description": "CYP2C9 normal metabolizer must not trigger the warfarin rule",
      "gene_calls": [
        {
          "gene": "CYP2C9",
          "diplotype": "*1/*1",
          "call_type": "metabolizer",
          "phenotype": "Normal Metabolizer"
        }
      ],
      "expect_rules": [],
      "forbid_rules": [
        "PGX-CYP2C9-VKORC1-WARF"
      ]
    },
    {
      "id": "TC-VKORC1-SENS",
      "description": "VKORC1 increased sensitivity fires on warfarin",
      "gene_calls": [
        {
          "gene": "VKORC1",
          "diplotype": "rs9923231 A/A",
          "call_type": "consequence",
          "phenotype": "Increased Sensitivity"
        }
      ],
      "expect_rules": [
        "PGX-VKORC1-WARF-SENS"
      ],
      "forbid_rules": []
    }
  ]
}
""")

DEFAULT_MOCK_PATIENT = json.loads(r"""
{
  "patient_id": "MOCK001",
  "schema_version": "1.0.0",
  "super_population": "EUR",
  "population": "GBR",
  "synthetic_genotype": true,
  "gene_calls": [
    {
      "gene": "CYP2D6",
      "diplotype": "*4/*4",
      "call_type": "metabolizer",
      "phenotype": "Poor Metabolizer",
      "activity_score": 0.0,
      "missing_positions": [],
      "warnings": [
        "constructed genotype for the anchor case"
      ],
      "source": "pharmcat"
    },
    {
      "gene": "CYP2C9",
      "diplotype": "*1/*3",
      "call_type": "metabolizer",
      "phenotype": "Intermediate Metabolizer",
      "activity_score": 1.5,
      "missing_positions": [],
      "warnings": [],
      "source": "pharmcat"
    },
    {
      "gene": "VKORC1",
      "diplotype": "rs9923231 A/A",
      "call_type": "consequence",
      "phenotype": "Increased Sensitivity",
      "activity_score": null,
      "missing_positions": [],
      "warnings": [],
      "source": "pharmcat"
    },
    {
      "gene": "CYP2C19",
      "diplotype": "*1/*2",
      "call_type": "metabolizer",
      "phenotype": "Intermediate Metabolizer",
      "activity_score": 1.0,
      "missing_positions": [],
      "warnings": [],
      "source": "pharmcat"
    },
    {
      "gene": "UGT1A1",
      "diplotype": "*1/*1",
      "call_type": "metabolizer",
      "phenotype": "Normal Metabolizer",
      "activity_score": null,
      "missing_positions": [],
      "warnings": [],
      "source": "pharmcat"
    },
    {
      "gene": "SLCO1B1",
      "diplotype": "*1/*1",
      "call_type": "consequence",
      "phenotype": "Normal Sensitivity",
      "activity_score": null,
      "missing_positions": [],
      "warnings": [],
      "source": "pharmcat"
    },
    {
      "gene": "CYP2C8",
      "diplotype": "Unknown/Unknown",
      "call_type": "metabolizer",
      "phenotype": "Indeterminate",
      "activity_score": null,
      "missing_positions": [],
      "warnings": [
        "positions absent from input VCF"
      ],
      "source": "pharmcat"
    }
  ],
  "tumour_markers": [
    {
      "marker": "PGR",
      "state": "Positive",
      "variant": "expression retained",
      "clinvar_significance": null,
      "cadd_phred": null,
      "revel": null,
      "alphamissense": null,
      "notes": "ANCHOR. Endocrine therapy on the table; CYP2D6 then decides which agent.",
      "source": "tcga-ov+clinvar"
    },
    {
      "marker": "GREB1",
      "state": "Positive",
      "variant": null,
      "clinvar_significance": null,
      "cadd_phred": null,
      "revel": null,
      "alphamissense": null,
      "notes": "Oestrogen-regulated; corroborates the hormone axis. RNA/protein discordant in our data.",
      "source": "tcga-ov+clinvar"
    },
    {
      "marker": "BCHE",
      "state": "Negative",
      "variant": null,
      "clinvar_significance": null,
      "cadd_phred": null,
      "revel": null,
      "alphamissense": null,
      "notes": null,
      "source": "tcga-ov+clinvar"
    },
    {
      "marker": "BRCA1",
      "state": "Negative",
      "variant": null,
      "clinvar_significance": null,
      "cadd_phred": null,
      "revel": null,
      "alphamissense": null,
      "notes": null,
      "source": "tcga-ov+clinvar"
    },
    {
      "marker": "BRCA2",
      "state": "Negative",
      "variant": null,
      "clinvar_significance": null,
      "cadd_phred": null,
      "revel": null,
      "alphamissense": null,
      "notes": null,
      "source": "tcga-ov+clinvar"
    },
    {
      "marker": "HRD",
      "state": "Negative",
      "variant": null,
      "clinvar_significance": null,
      "cadd_phred": null,
      "revel": null,
      "alphamissense": null,
      "notes": "Composite signature, not a single variant.",
      "source": "tcga-ov+clinvar"
    },
    {
      "marker": "FGFR2",
      "state": "Negative",
      "variant": null,
      "clinvar_significance": null,
      "cadd_phred": null,
      "revel": null,
      "alphamissense": null,
      "notes": null,
      "source": "tcga-ov+clinvar"
    }
  ],
  "provenance": {
    "genotype_source": "hand-written mock, not a real sample",
    "caller": "none",
    "purpose": "unblocks YD before PharmCAT is running",
    "anchor": "PGR positive + CYP2D6 poor metabolizer -> tamoxifen decision",
    "tumour_markers_synthetic": true
  }
}
""")


def cmd_init(force: bool = False) -> None:
    """Write the three data files to disk beside this script."""
    targets = [
        (KB_PATH, DEFAULT_KNOWLEDGE_BASE, "knowledge base"),
        (CASES_PATH, DEFAULT_TEST_CASES, "CPIC test cases"),
        (MOCK_PATH, DEFAULT_MOCK_PATIENT, "mock patient"),
    ]
    (HERE / "data").mkdir(parents=True, exist_ok=True)

    for path, content, label in targets:
        if path.exists() and not force:
            print(f"  skipped {label}: {path.name} already exists "
                  f"(--force to overwrite)")
            continue
        path.write_text(json.dumps(content, indent=2))
        print(f"  wrote {label}: {path}")

    print()
    print("Next: open data/knowledge_base.json and verify the rules.")
    print("Start with PGX-CYP2D6-TAM-PM, the anchor.")


# ==========================================================================
# THE PATIENT CONTRACT
# ==========================================================================
#
# OvPGx-CDS :: the patient JSON contract.
#
# This is the single interface between ZAI's half (F1-F4) and YD's half (F5-F8).
# ZAI produces files that satisfy `validate_patient`. YD consumes them and never
# needs to know how they were made.
#
# Freeze this early. Changing it mid-build costs both of you a day.
SCHEMA_VERSION = "1.0.0"

# --------------------------------------------------------------------------
# Controlled vocabularies.
# YD's rules engine keys on these exact strings, so they must not drift.
# --------------------------------------------------------------------------

#: Metabolizer phenotypes. "Indeterminate" is a real, common answer and must
#: never be silently coerced to "Normal Metabolizer" - that is the single
#: most dangerous bug this system could have.
PHENOTYPES = {
    "Ultrarapid Metabolizer",
    "Rapid Metabolizer",
    "Normal Metabolizer",
    "Intermediate Metabolizer",
    "Poor Metabolizer",
    "Indeterminate",
}

#: VKORC1 and other non-enzyme genes report a consequence, not a metabolizer
#: class. Kept separate so YD can branch on `call_type`.
CONSEQUENCES = {
    "Increased Sensitivity",
    "Normal Sensitivity",
    "Decreased Sensitivity",
    "Indeterminate",
}

CALL_TYPES = {"metabolizer", "consequence"}

#: Tumour marker states. "Unknown" means not assayed; "Negative" means assayed
#: and absent. YD must be able to tell those apart.
MARKER_STATES = {"Positive", "Negative", "Unknown"}

#: Genes ZAI is responsible for calling. Confirm against the PharmCAT release
#: you install - coverage changes between versions.
CORE_PGX_GENES = [
    "CYP2D6",    # anchor: tamoxifen (CPIC Level A); also ondansetron
    "CYP2C9",    # warfarin
    "VKORC1",    # warfarin
    "CYP2C19",   # PPIs, voriconazole
    "UGT1A1",    # irinotecan
    "SLCO1B1",   # statins
    "CYP2C8",    # paclitaxel (Tier 3)
]

#: BCHE is in the knowledge base as the secondary anchor but PharmCAT does
#: not call it, so it is deliberately NOT in CORE_PGX_GENES. Adding it would
#: generate an Indeterminate row for every patient and hide the real point,
#: which is that the panel cannot reach this gene at all. Report it as a
#: coverage gap in the limitations, not as a failed call.
UNCALLABLE_GENES = ["BCHE"]

#: Tumour markers ZAI is responsible for scoring.
CORE_TUMOUR_MARKERS = [
    "PGR",     # anchor target, rank 2 in our integration
    "BCHE",    # secondary target, rank 13
    "GREB1",   # oestrogen-regulated, rank 15, RNA/protein discordant
    "BRCA1",
    "BRCA2",
    "HRD",
    "FGFR2",   # demoted: not in our top 15
]


# --------------------------------------------------------------------------
# Dataclasses
# --------------------------------------------------------------------------


@dataclass
class GeneCall:
    """One pharmacogene result for one patient."""

    gene: str
    diplotype: str  # e.g. "*1/*3", or "Unknown/Unknown"
    call_type: str  # "metabolizer" | "consequence"
    phenotype: str  # from PHENOTYPES or CONSEQUENCES
    activity_score: float | None = None  # None where the gene has no AS model
    #: Positions PharmCAT wanted but could not find in the input VCF. A long
    #: list here is why a call came back Indeterminate.
    missing_positions: list[str] = field(default_factory=list)
    #: Free-text warnings straight from PharmCAT (e.g. structural variant
    #: detected for CYP2D6). Passed through, never interpreted here.
    warnings: list[str] = field(default_factory=list)
    source: str = "pharmcat"


@dataclass
class TumourMarker:
    """One tumour marker result for one patient."""

    marker: str
    state: str  # from MARKER_STATES
    #: HGVS or rsID of the driving variant, where there is one.
    variant: str | None = None
    #: Pathogenicity evidence. Present for gene markers, absent for HRD.
    clinvar_significance: str | None = None
    cadd_phred: float | None = None
    revel: float | None = None
    alphamissense: float | None = None
    notes: str | None = None
    source: str = "tcga-ov+clinvar"


@dataclass
class Patient:
    """The complete unit of exchange between the two halves of the system."""

    patient_id: str
    schema_version: str = SCHEMA_VERSION
    #: 1000 Genomes super-population code (AFR, AMR, EAS, EUR, SAS) or None.
    #: Required for the ancestry-coverage analysis.
    super_population: str | None = None
    population: str | None = None
    #: True when this patient's genotype was constructed rather than observed.
    #: CYP2C9 *3/*3 is rarer than 1%, so our worked cases are constructed and
    #: the report must say so.
    synthetic_genotype: bool = False
    gene_calls: list[GeneCall] = field(default_factory=list)
    tumour_markers: list[TumourMarker] = field(default_factory=list)
    provenance: dict[str, Any] = field(default_factory=dict)

    # -- convenience accessors, used by YD -------------------------------

    def gene(self, name: str) -> GeneCall | None:
        return next((g for g in self.gene_calls if g.gene == name), None)

    def marker(self, name: str) -> TumourMarker | None:
        return next((m for m in self.tumour_markers if m.marker == name), None)

    def to_json(self, indent: int = 2) -> str:
        return json.dumps(asdict(self), indent=indent)

    def write(self, path: str) -> None:
        with open(path, "w") as fh:
            fh.write(self.to_json())


# --------------------------------------------------------------------------
# Loading and validation
# --------------------------------------------------------------------------


class SchemaError(ValueError):
    """Raised when a patient record does not satisfy the contract."""


def validate_patient(raw: dict[str, Any]) -> None:
    """Raise SchemaError if `raw` is not a valid patient record.

    Deliberately strict. A malformed record that reaches YD's rules engine
    will produce a confident wrong answer, which is worse than a crash.
    """
    if not isinstance(raw, dict):
        raise SchemaError("patient record must be an object")

    if "patient_id" not in raw or not raw["patient_id"]:
        raise SchemaError("patient_id is required and must be non-empty")

    version = raw.get("schema_version")
    if version != SCHEMA_VERSION:
        raise SchemaError(
            f"schema_version {version!r} does not match {SCHEMA_VERSION!r}"
        )

    sp = raw.get("super_population")
    if sp is not None and sp not in {"AFR", "AMR", "EAS", "EUR", "SAS"}:
        raise SchemaError(f"unknown super_population {sp!r}")

    seen_genes = set()
    for call in raw.get("gene_calls", []):
        for key in ("gene", "diplotype", "call_type", "phenotype"):
            if key not in call:
                raise SchemaError(f"gene_call missing {key!r}: {call}")

        gene = call["gene"]
        if gene in seen_genes:
            raise SchemaError(f"duplicate gene_call for {gene}")
        seen_genes.add(gene)

        if call["call_type"] not in CALL_TYPES:
            raise SchemaError(f"{gene}: bad call_type {call['call_type']!r}")

        allowed = (
            PHENOTYPES if call["call_type"] == "metabolizer" else CONSEQUENCES
        )
        if call["phenotype"] not in allowed:
            raise SchemaError(
                f"{gene}: phenotype {call['phenotype']!r} not valid for "
                f"call_type {call['call_type']!r}"
            )

    seen_markers = set()
    for marker in raw.get("tumour_markers", []):
        for key in ("marker", "state"):
            if key not in marker:
                raise SchemaError(f"tumour_marker missing {key!r}: {marker}")
        if marker["marker"] in seen_markers:
            raise SchemaError(f"duplicate tumour_marker {marker['marker']}")
        seen_markers.add(marker["marker"])
        if marker["state"] not in MARKER_STATES:
            raise SchemaError(
                f"{marker['marker']}: bad state {marker['state']!r}"
            )


def load_patient(path: str) -> Patient:
    """Read, validate and return a Patient from a JSON file."""
    with open(path) as fh:
        raw = json.load(fh)
    validate_patient(raw)
    return Patient(
        patient_id=raw["patient_id"],
        schema_version=raw["schema_version"],
        super_population=raw.get("super_population"),
        population=raw.get("population"),
        synthetic_genotype=raw.get("synthetic_genotype", False),
        gene_calls=[GeneCall(**g) for g in raw.get("gene_calls", [])],
        tumour_markers=[
            TumourMarker(**m) for m in raw.get("tumour_markers", [])
        ],
        provenance=raw.get("provenance", {}),
    )



# ==========================================================================
# F1 - BUILD THE PATIENT COHORT
# ==========================================================================
#
# F1 :: build the patient cohort.
#
# Takes 1000 Genomes Phase 3 (GRCh38) VCFs, trims them to the positions PharmCAT
# cares about, and splits them into one VCF per patient.
#
# Why trim first: the full chromosome VCFs are tens of gigabytes. The positions
# PharmCAT needs number in the low thousands. Trimming before splitting turns an
# overnight job into a coffee-break job.
#
# Requires bcftools and bgzip on PATH. On Windows, run this under WSL.
#
# Usage
# -----
#     python -m src.f1_cohort \\
#         --positions reference/pharmcat_positions.vcf \\
#         --source-vcfs raw/ALL.chr*.vcf.gz \\
#         --panel reference/integrated_call_samples_v3.20130502.ALL.panel \\
#         --out-dir work/cohort \\
#         --n-samples 200
SUPER_POPULATIONS = ["AFR", "AMR", "EAS", "EUR", "SAS"]


# --------------------------------------------------------------------------
# Environment
# --------------------------------------------------------------------------


def require_tools(*tools: str) -> None:
    """Fail early and clearly if a command line tool is missing.

    This is the first thing that goes wrong for most people, so it gets an
    explicit check rather than a confusing error 200 lines later.
    """
    missing = [t for t in tools if shutil.which(t) is None]
    if missing:
        sys.exit(
            f"Missing required tool(s): {', '.join(missing)}\n"
            "Install with:  conda install -c bioconda bcftools htslib\n"
            "On Windows, run this inside WSL."
        )


def run(cmd: list[str]) -> None:
    """Run a command, echoing it, and stop the script if it fails."""
    print("  $", " ".join(str(c) for c in cmd))
    subprocess.run(cmd, check=True)


# --------------------------------------------------------------------------
# Position handling
# --------------------------------------------------------------------------


def positions_to_bed(positions_vcf: Path, bed_out: Path) -> int:
    """Convert PharmCAT's positions VCF into a BED file for bcftools.

    BED is half-open and 0-based; VCF is 1-based. Hence `start - 1`.
    Off-by-one here silently drops variants, so it is worth being explicit.
    """
    n = 0
    with open(positions_vcf) as fh, open(bed_out, "w") as out:
        for line in fh:
            if line.startswith("#"):
                continue
            chrom, pos, *_ = line.split("\t")
            start = int(pos) - 1
            out.write(f"{chrom}\t{start}\t{start + 1}\n")
            n += 1
    print(f"  wrote {n} positions to {bed_out}")
    return n


def harmonise_contigs(bed: Path, use_chr_prefix: bool) -> Path:
    """Match contig naming between the positions file and the source VCFs.

    PharmCAT uses GRCh38 with 'chr' prefixes. Some 1000 Genomes releases do
    not. A mismatch yields zero variants with no error, which is a miserable
    afternoon, so handle it explicitly.
    """
    out = bed.with_suffix(".harmonised.bed")
    with open(bed) as fh, open(out, "w") as fout:
        for line in fh:
            chrom, rest = line.split("\t", 1)
            if use_chr_prefix and not chrom.startswith("chr"):
                chrom = "chr" + chrom
            elif not use_chr_prefix and chrom.startswith("chr"):
                chrom = chrom[3:]
            fout.write(f"{chrom}\t{rest}")
    return out


def detect_chr_prefix(vcf: Path) -> bool:
    """Return True if the VCF's contigs are named chr1, chr2, ..."""
    result = subprocess.run(
        ["bcftools", "view", "-h", str(vcf)],
        capture_output=True,
        text=True,
        check=True,
    )
    for line in result.stdout.splitlines():
        if line.startswith("##contig="):
            return "ID=chr" in line
    return False


# --------------------------------------------------------------------------
# Sample selection
# --------------------------------------------------------------------------


def load_panel(panel_path: Path) -> list[dict[str, str]]:
    """Read the 1000 Genomes sample panel (sample / pop / super_pop / gender)."""
    with open(panel_path) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        return [row for row in reader if row.get("sample")]


def stratified_sample(
    panel: list[dict[str, str]], n_total: int, seed: int = 20261203
) -> list[dict[str, str]]:
    """Draw roughly equal numbers from each super-population.

    Equal sampling is deliberate. The point of R3 is to compare recommendation
    coverage across ancestry groups, and that comparison is cleaner with
    balanced group sizes than with the panel's natural proportions.

    The seed is fixed so the cohort is reproducible. Report it in the methods.
    """
    rng = random.Random(seed)
    per_group = n_total // len(SUPER_POPULATIONS)
    chosen: list[dict[str, str]] = []

    for sp in SUPER_POPULATIONS:
        members = [r for r in panel if r.get("super_pop") == sp]
        if not members:
            print(f"  warning: no samples for {sp}")
            continue
        take = min(per_group, len(members))
        chosen.extend(rng.sample(members, take))
        print(f"  {sp}: {take} samples")

    rng.shuffle(chosen)
    return chosen


# --------------------------------------------------------------------------
# Extraction
# --------------------------------------------------------------------------


def extract_region(
    source_vcf: Path, bed: Path, samples: list[str], out_vcf: Path
) -> None:
    """Subset one source VCF to the target positions and samples."""
    sample_arg = ",".join(samples)
    run(
        [
            "bcftools",
            "view",
            "--regions-file",
            str(bed),
            "--samples",
            sample_arg,
            "--force-samples",
            "-Oz",
            "-o",
            str(out_vcf),
            str(source_vcf),
        ]
    )
    run(["bcftools", "index", "--tbi", str(out_vcf)])


def concat_and_split(
    part_vcfs: list[Path], out_dir: Path, samples: list[str]
) -> list[Path]:
    """Merge per-chromosome subsets, then emit one VCF per sample.

    PharmCAT's preprocessor can split multi-sample VCFs itself, but doing it
    here keeps the per-patient files under our own naming scheme, which makes
    the downstream provenance tracking much simpler.
    """
    merged = out_dir / "cohort.merged.vcf.gz"
    run(
        ["bcftools", "concat", "-a", "-Oz", "-o", str(merged)]
        + [str(p) for p in part_vcfs]
    )
    run(["bcftools", "index", "--tbi", str(merged)])

    per_patient_dir = out_dir / "patients"
    per_patient_dir.mkdir(parents=True, exist_ok=True)

    written: list[Path] = []
    for sample in samples:
        out = per_patient_dir / f"{sample}.vcf.gz"
        run(
            [
                "bcftools",
                "view",
                "--samples",
                sample,
                # Keep homozygous-reference sites. PharmCAT needs to see that
                # a position was assayed and found reference, which is not the
                # same as the position being absent.
                "-Oz",
                "-o",
                str(out),
                str(merged),
            ]
        )
        run(["bcftools", "index", "--tbi", str(out)])
        written.append(out)

    return written


# --------------------------------------------------------------------------
# Main
# --------------------------------------------------------------------------


def main_cohort() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--positions", type=Path, required=True,
                    help="pharmcat_positions.vcf from the PharmCAT release")
    ap.add_argument("--source-vcfs", type=Path, nargs="+", required=True,
                    help="1000 Genomes per-chromosome VCFs")
    ap.add_argument("--panel", type=Path, required=True,
                    help="1000 Genomes sample panel file")
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--n-samples", type=int, default=200)
    ap.add_argument("--seed", type=int, default=20261203)
    args = ap.parse_args()

    require_tools("bcftools")

    args.out_dir.mkdir(parents=True, exist_ok=True)
    work = args.out_dir / "work"
    work.mkdir(exist_ok=True)

    print("[1/4] converting positions to BED")
    bed = work / "pgx_positions.bed"
    positions_to_bed(args.positions, bed)

    use_chr = detect_chr_prefix(args.source_vcfs[0])
    print(f"      source VCFs use 'chr' prefix: {use_chr}")
    bed = harmonise_contigs(bed, use_chr)

    print("[2/4] selecting samples")
    panel = load_panel(args.panel)
    chosen = stratified_sample(panel, args.n_samples, args.seed)
    sample_ids = [r["sample"] for r in chosen]

    print(f"[3/4] extracting from {len(args.source_vcfs)} source VCFs")
    parts: list[Path] = []
    for i, src in enumerate(args.source_vcfs, 1):
        out = work / f"part_{i:02d}.vcf.gz"
        print(f"      {src.name}")
        extract_region(src, bed, sample_ids, out)
        parts.append(out)

    print("[4/4] merging and splitting per patient")
    written = concat_and_split(parts, args.out_dir, sample_ids)

    # Ancestry metadata travels with the cohort. F3 reads this back to
    # populate super_population on each patient record.
    manifest = {
        "n_patients": len(written),
        "seed": args.seed,
        "samples": {
            r["sample"]: {
                "population": r.get("pop"),
                "super_population": r.get("super_pop"),
            }
            for r in chosen
        },
    }
    manifest_path = args.out_dir / "cohort_manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2))

    print(f"\nDone. {len(written)} patient VCFs in {args.out_dir / 'patients'}")
    print(f"Manifest: {manifest_path}")



# ==========================================================================
# F2 - STAR-ALLELE CALLING
# ==========================================================================
#
# F2 :: star-allele calling with PharmCAT.
#
# Runs the VCF Preprocessor and then the PharmCAT pipeline over every patient
# VCF produced by F1, and collects the JSON reports.
#
# The preprocessor matters more than it looks. It normalises variant
# representation against pharmcat_positions.vcf, and it reports which positions
# were absent from the input. That missing-positions report is result R6 - do
# not discard it.
#
# Two ways to run PharmCAT:
#
#   Docker (recommended, no Java setup)
#       docker pull pgkb/pharmcat:latest
#       python -m src.f2_pharmcat --runner docker ...
#
#   Local JAR (needs Java 17+)
#       python -m src.f2_pharmcat --runner jar \\
#           --pharmcat-jar tools/pharmcat.jar ...
#
# Usage
# -----
#     python -m src.f2_pharmcat \\
#         --cohort-dir work/cohort \\
#         --out-dir work/pharmcat \\
#         --runner docker
class PharmCATError(RuntimeError):
    pass


# --------------------------------------------------------------------------
# Runners
# --------------------------------------------------------------------------


def _docker_cmd(in_dir: Path, out_dir: Path, vcf_name: str) -> list[str]:
    """Build a docker invocation of the full PharmCAT pipeline.

    The container sees /pharmcat/data; we mount the host directory there.
    """
    return [
        "docker", "run", "--rm",
        "-v", f"{in_dir.resolve()}:/pharmcat/data/in",
        "-v", f"{out_dir.resolve()}:/pharmcat/data/out",
        "pgkb/pharmcat:latest",
        "/pharmcat/pharmcat_pipeline",
        f"/pharmcat/data/in/{vcf_name}",
        "-o", "/pharmcat/data/out",
        "-reporterJson",
        "--matcher-save-html", "false",
    ]


def _jar_cmd(jar: Path, vcf: Path, out_dir: Path) -> list[str]:
    return [
        "java", "-jar", str(jar),
        "-vcf", str(vcf),
        "-o", str(out_dir),
        "-reporterJson",
    ]


def run_one(
    vcf: Path, out_dir: Path, runner: str, jar: Path | None
) -> Path | None:
    """Run PharmCAT on a single patient VCF. Returns the report path or None.

    A failure on one patient should not abort the cohort. Pharmacogenomic
    inputs are messy and some samples will fail; we record which and move on.
    """
    out_dir.mkdir(parents=True, exist_ok=True)

    if runner == "docker":
        cmd = _docker_cmd(vcf.parent, out_dir, vcf.name)
    elif runner == "jar":
        if jar is None:
            raise PharmCATError("--pharmcat-jar required when --runner jar")
        cmd = _jar_cmd(jar, vcf, out_dir)
    else:
        raise PharmCATError(f"unknown runner {runner!r}")

    try:
        subprocess.run(cmd, check=True, capture_output=True, text=True)
    except subprocess.CalledProcessError as exc:
        print(f"    FAILED {vcf.name}")
        print(f"      {exc.stderr.strip()[:400]}")
        return None

    # PharmCAT names its output after the input stem. Glob rather than
    # construct the name, because the suffix has changed between releases.
    stem = vcf.name.replace(".vcf.gz", "").replace(".vcf", "")
    candidates = sorted(out_dir.glob(f"{stem}*report.json"))
    if not candidates:
        candidates = sorted(out_dir.glob(f"{stem}*.json"))
    if not candidates:
        print(f"    no JSON report found for {vcf.name}")
        return None
    return candidates[0]


# --------------------------------------------------------------------------
# Missing positions
# --------------------------------------------------------------------------


def collect_missing_positions(out_dir: Path) -> dict[str, list[str]]:
    """Gather the preprocessor's missing-position reports across the cohort.

    Feeds R6 and the F8 'degraded input' experiment. If a gene is routinely
    Indeterminate, the explanation is almost always here.
    """
    missing: dict[str, list[str]] = {}
    for report in out_dir.rglob("*missing_pgx_var.vcf"):
        sample = report.name.split(".")[0]
        entries: list[str] = []
        with open(report) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                parts = line.split("\t")
                if len(parts) >= 2:
                    entries.append(f"{parts[0]}:{parts[1]}")
        missing[sample] = entries
    return missing


# --------------------------------------------------------------------------
# Main
# --------------------------------------------------------------------------


def main_pharmcat() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cohort-dir", type=Path, required=True,
                    help="output directory from F1")
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--runner", choices=["docker", "jar"], default="docker")
    ap.add_argument("--pharmcat-jar", type=Path, default=None)
    ap.add_argument("--limit", type=int, default=None,
                    help="process only the first N patients (for smoke tests)")
    args = ap.parse_args()

    if args.runner == "docker" and shutil.which("docker") is None:
        sys.exit("docker not found on PATH. Install Docker or use --runner jar.")

    patients_dir = args.cohort_dir / "patients"
    vcfs = sorted(patients_dir.glob("*.vcf.gz"))
    if not vcfs:
        sys.exit(f"No patient VCFs found in {patients_dir}. Run F1 first.")

    if args.limit:
        vcfs = vcfs[: args.limit]

    print(f"Running PharmCAT over {len(vcfs)} patients via {args.runner}")

    args.out_dir.mkdir(parents=True, exist_ok=True)
    succeeded: list[str] = []
    failed: list[str] = []

    for i, vcf in enumerate(vcfs, 1):
        sample = vcf.name.replace(".vcf.gz", "")
        print(f"  [{i}/{len(vcfs)}] {sample}")
        per_patient_out = args.out_dir / sample
        report = run_one(vcf, per_patient_out, args.runner, args.pharmcat_jar)
        (succeeded if report else failed).append(sample)

    missing = collect_missing_positions(args.out_dir)

    summary = {
        "n_attempted": len(vcfs),
        "n_succeeded": len(succeeded),
        "n_failed": len(failed),
        "failed_samples": failed,
        "missing_positions_per_sample": {
            k: len(v) for k, v in missing.items()
        },
    }
    summary_path = args.out_dir / "pharmcat_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2))

    print(f"\n{len(succeeded)} succeeded, {len(failed)} failed")
    print(f"Summary: {summary_path}")
    if failed:
        print("Investigate failures before running F3 - do not just drop them.")



# ==========================================================================
# F3 - PHENOTYPE ASSIGNMENT
# ==========================================================================
#
# F3 :: phenotype assignment and patient record assembly.
#
# Parses PharmCAT's JSON reports into the patient contract defined in schema.py.
# This is the file YD depends on, so it is the one to keep stable.
#
# IMPORTANT - VERIFY BEFORE TRUSTING
# ----------------------------------
# PharmCAT's report JSON layout has changed between releases. `extract_gene_calls`
# below is written defensively against several known shapes, but you MUST check
# it against a real report from the version you install:
#
#     python -m src.f3_phenotype --inspect work/pharmcat/HG00096/*.json
#
# That prints the top-level structure so you can confirm the key paths. Do this
# on day one. A silently wrong parse here produces confident wrong phenotypes,
# which is the worst failure mode this system has.
#
# Usage
# -----
#     python -m src.f3_phenotype \\
#         --pharmcat-dir work/pharmcat \\
#         --manifest work/cohort/cohort_manifest.json \\
#         --out-dir out/patients
#: Genes that report a consequence rather than a metabolizer class.
CONSEQUENCE_GENES = {"VKORC1", "SLCO1B1", "DPYD", "IFNL3", "HLA-A", "HLA-B"}


# --------------------------------------------------------------------------
# Normalisation
# --------------------------------------------------------------------------


def normalise_phenotype(raw: str | None, gene: str) -> str:
    """Map PharmCAT's phenotype text onto our controlled vocabulary.

    Anything unrecognised becomes 'Indeterminate'. That is deliberate: an
    unmapped string must not be silently treated as normal function.
    """
    if not raw:
        return "Indeterminate"

    text = raw.strip()
    allowed = CONSEQUENCES if gene in CONSEQUENCE_GENES else PHENOTYPES
    if text in allowed:
        return text

    lowered = text.lower()

    if gene in CONSEQUENCE_GENES:
        if "increased" in lowered:
            return "Increased Sensitivity"
        if "decreased" in lowered:
            return "Decreased Sensitivity"
        if "normal" in lowered:
            return "Normal Sensitivity"
        return "Indeterminate"

    # Order matters: check 'ultrarapid' before 'rapid', and 'poor' before
    # anything else, since 'poor metabolizer' contains no other keyword.
    if "ultrarapid" in lowered or "ultra-rapid" in lowered:
        return "Ultrarapid Metabolizer"
    if "rapid" in lowered:
        return "Rapid Metabolizer"
    if "intermediate" in lowered:
        return "Intermediate Metabolizer"
    if "poor" in lowered:
        return "Poor Metabolizer"
    if "normal" in lowered or "extensive" in lowered:
        return "Normal Metabolizer"
    return "Indeterminate"


def normalise_diplotype(raw: Any) -> str:
    """PharmCAT reports diplotypes in several shapes depending on version."""
    if raw is None:
        return "Unknown/Unknown"
    if isinstance(raw, str):
        return raw.strip() or "Unknown/Unknown"
    if isinstance(raw, dict):
        for key in ("name", "label", "diplotype"):
            if key in raw and isinstance(raw[key], str):
                return raw[key]
    if isinstance(raw, list) and raw:
        return normalise_diplotype(raw[0])
    return "Unknown/Unknown"


def _as_float(value: Any) -> float | None:
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


# --------------------------------------------------------------------------
# Report parsing
# --------------------------------------------------------------------------


def _iter_gene_blocks(report: dict[str, Any]):
    """Yield (gene_name, block) pairs from several known report layouts.

    Release variation lives here and nowhere else. If the parse breaks after
    a PharmCAT upgrade, this is the function to fix.
    """
    # Layout A: {"genes": {"CPIC": {"CYP2C9": {...}}}}
    genes = report.get("genes")
    if isinstance(genes, dict):
        for source_block in genes.values():
            if isinstance(source_block, dict):
                for gene, block in source_block.items():
                    if isinstance(block, dict):
                        yield gene, block
        # Layout B: {"genes": {"CYP2C9": {...}}}
        for gene, block in genes.items():
            if isinstance(block, dict) and "geneSymbol" in block:
                yield gene, block

    # Layout C: {"geneReports": [{"gene": "CYP2C9", ...}]}
    for block in report.get("geneReports", []) or []:
        if isinstance(block, dict):
            gene = block.get("gene") or block.get("geneSymbol")
            if gene:
                yield gene, block


def extract_gene_calls(report: dict[str, Any]) -> list[GeneCall]:
    """Pull gene calls out of a PharmCAT report."""
    calls: list[GeneCall] = []
    seen: set[str] = set()

    for gene, block in _iter_gene_blocks(report):
        if gene in seen:
            continue
        seen.add(gene)

        source_diplotypes = (
            block.get("recommendationDiplotypes")
            or block.get("sourceDiplotypes")
            or block.get("diplotypes")
            or []
        )
        first = source_diplotypes[0] if source_diplotypes else {}

        diplotype = normalise_diplotype(
            first.get("label") or first.get("name") or block.get("diplotype")
        )

        raw_phenotype = None
        if isinstance(first, dict):
            phenos = first.get("phenotypes") or first.get("phenotype")
            if isinstance(phenos, list) and phenos:
                raw_phenotype = phenos[0]
            elif isinstance(phenos, str):
                raw_phenotype = phenos
        if raw_phenotype is None:
            raw_phenotype = block.get("phenotype")

        call_type = (
            "consequence" if gene in CONSEQUENCE_GENES else "metabolizer"
        )

        warnings: list[str] = []
        for key in ("messages", "warnings", "highlightedVariants"):
            for item in block.get(key, []) or []:
                if isinstance(item, str):
                    warnings.append(item)
                elif isinstance(item, dict) and item.get("message"):
                    warnings.append(item["message"])

        calls.append(
            GeneCall(
                gene=gene,
                diplotype=diplotype,
                call_type=call_type,
                phenotype=normalise_phenotype(raw_phenotype, gene),
                activity_score=_as_float(
                    first.get("activityScore") if isinstance(first, dict)
                    else None
                ),
                missing_positions=[],
                warnings=warnings[:10],
            )
        )

    return calls


def fill_absent_genes(calls: list[GeneCall]) -> list[GeneCall]:
    """Add explicit Indeterminate entries for core genes PharmCAT did not call.

    An absent gene and an uncallable gene look identical to YD's engine unless
    we say which it was. Being explicit prevents a missing gene from quietly
    becoming 'no recommendation needed'.
    """
    present = {c.gene for c in calls}
    for gene in CORE_PGX_GENES:
        if gene not in present:
            calls.append(
                GeneCall(
                    gene=gene,
                    diplotype="Unknown/Unknown",
                    call_type=(
                        "consequence" if gene in CONSEQUENCE_GENES
                        else "metabolizer"
                    ),
                    phenotype="Indeterminate",
                    warnings=["gene not present in PharmCAT report"],
                )
            )
    return calls


# --------------------------------------------------------------------------
# Assembly
# --------------------------------------------------------------------------


def build_patient(
    sample_id: str,
    report: dict[str, Any],
    manifest: dict[str, Any],
    missing_positions: list[str] | None = None,
) -> Patient:
    """Assemble one complete patient record."""
    calls = fill_absent_genes(extract_gene_calls(report))

    if missing_positions:
        for call in calls:
            call.missing_positions = missing_positions[:50]

    meta = manifest.get("samples", {}).get(sample_id, {})

    return Patient(
        patient_id=sample_id,
        super_population=meta.get("super_population"),
        population=meta.get("population"),
        synthetic_genotype=False,
        gene_calls=calls,
        tumour_markers=[],  # F4 fills these in
        provenance={
            "genotype_source": "1000 Genomes Phase 3 (GRCh38)",
            "caller": "PharmCAT",
            "cohort_seed": manifest.get("seed"),
        },
    )


def inspect_report(path: Path) -> None:
    """Print a report's structure, to confirm the parser's key paths."""
    with open(path) as fh:
        report = json.load(fh)

    print(f"Top-level keys: {list(report.keys())}\n")
    found = list(_iter_gene_blocks(report))
    print(f"Gene blocks found by the parser: {len(found)}")
    for gene, block in found[:3]:
        print(f"\n--- {gene} ---")
        print(f"keys: {list(block.keys())[:15]}")
        print(json.dumps(block, indent=2)[:900])

    if not found:
        print("\nNo gene blocks matched. Add this report's layout to")
        print("_iter_gene_blocks() in f3_phenotype.py.")


# --------------------------------------------------------------------------
# Main
# --------------------------------------------------------------------------


def main_phenotype() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--inspect", type=Path, default=None,
                    help="print one report's structure and exit")
    ap.add_argument("--pharmcat-dir", type=Path, default=None)
    ap.add_argument("--manifest", type=Path, default=None)
    ap.add_argument("--out-dir", type=Path, default=None)
    args = ap.parse_args()

    if args.inspect:
        inspect_report(args.inspect)
        return

    if not (args.pharmcat_dir and args.manifest and args.out_dir):
        ap.error("--pharmcat-dir, --manifest and --out-dir are required")

    manifest = json.loads(args.manifest.read_text())
    summary_path = args.pharmcat_dir / "pharmcat_summary.json"
    missing_counts = {}
    if summary_path.exists():
        missing_counts = json.loads(summary_path.read_text()).get(
            "missing_positions_per_sample", {}
        )

    args.out_dir.mkdir(parents=True, exist_ok=True)

    written = 0
    indeterminate_tally: dict[str, int] = {}

    for sample_dir in sorted(args.pharmcat_dir.iterdir()):
        if not sample_dir.is_dir():
            continue
        reports = sorted(sample_dir.glob("*report.json")) or sorted(
            sample_dir.glob("*.json")
        )
        if not reports:
            continue

        report = json.loads(reports[0].read_text())
        patient = build_patient(sample_dir.name, report, manifest)

        raw = json.loads(patient.to_json())
        validate_patient(raw)  # fail loudly rather than ship a bad record

        patient.write(str(args.out_dir / f"{sample_dir.name}.json"))
        written += 1

        for call in patient.gene_calls:
            if call.phenotype == "Indeterminate":
                indeterminate_tally[call.gene] = (
                    indeterminate_tally.get(call.gene, 0) + 1
                )

    print(f"Wrote {written} patient records to {args.out_dir}")
    if indeterminate_tally:
        print("\nIndeterminate calls by gene (expect CYP2D6 to be high):")
        for gene, n in sorted(
            indeterminate_tally.items(), key=lambda kv: -kv[1]
        ):
            print(f"  {gene}: {n}/{written}")
        print("\nThese counts are a result, not a problem to hide. "
              "They belong in R6.")



# ==========================================================================
# F4 - TUMOUR MARKERS
# ==========================================================================
#
# F4 :: tumour marker assignment.
#
# Attaches BRCA1, BRCA2, HRD and FGFR2 status to each patient record.
#
# Design note - why these are composites
# --------------------------------------
# TCGA germline variants are controlled-access (dbGaP), so we cannot pair a real
# tumour with its real germline genotype. Instead we draw tumour marker profiles
# at realistic TCGA-OV frequencies and attach them to 1000 Genomes germline
# genotypes. Each patient is therefore a composite, and `synthetic_tumour` marks
# it as such. Say so plainly in the report; do not imply one person.
#
# The frequencies below are placeholders. Replace them with counts you compute
# yourself from the TCGA-OV cBioPortal study, and cite your own numbers.
#
# Usage
# -----
#     # realistic composite profiles
#     python -m src.f4_tumour_markers --patients-dir out/patients --mode sample
#
#     # from a real cBioPortal mutation export
#     python -m src.f4_tumour_markers --patients-dir out/patients \\
#         --mode table --mutations data/tcga_ov_mutations.tsv
#
#     # the worked FGFR case for the demo
#     python -m src.f4_tumour_markers --patients-dir out/patients \\
#         --mode case --patient-id HG00096 --profile fgfr_altered
# --------------------------------------------------------------------------
# PLACEHOLDER frequencies - replace with your own TCGA-OV counts.
# Roughly: BRCA1/2 altered in a minority, HRD in about half, FGFR2
# alterations uncommon because TCGA-OV is almost entirely high-grade serous.
# --------------------------------------------------------------------------
PLACEHOLDER_FREQUENCIES = {
    "BRCA1": 0.10,
    "BRCA2": 0.07,
    "HRD": 0.50,
    "FGFR2": 0.03,
    # PGR and BCHE come from OUR expression data, not TCGA mutation calls.
    # Both were strongly DOWNregulated in our integration (PGR log2fc -4.2,
    # BCHE -8.3), so "Positive" here means retained expression, which is the
    # minority case. Do not flip these to suit a nicer demo.
    "PGR": 0.30,
    "BCHE": 0.25,
    "GREB1": 0.35,
}

#: Fixed profiles for the worked cases that go in the presentation.
CASE_PROFILES = {
    # THE ANCHOR CASE. PGR retained, so endocrine therapy is on the table,
    # and the CYP2D6 genotype then decides whether tamoxifen is the right
    # endocrine agent. Pair this with a CYP2D6 poor metabolizer.
    "pgr_positive": {
        "PGR": "Positive",
        "BCHE": "Negative",
        "GREB1": "Positive",
        "FGFR2": "Negative",
        "BRCA1": "Negative",
        "BRCA2": "Negative",
        "HRD": "Negative",
    },
    # The common case in our own data: hormone receptor lost. The system
    # should say endocrine therapy is unlikely to help, which is still a
    # recommendation.
    "pgr_negative": {
        "PGR": "Negative",
        "BCHE": "Positive",
        "GREB1": "Negative",
        "FGFR2": "Negative",
        "BRCA1": "Negative",
        "BRCA2": "Negative",
        "HRD": "Negative",
    },
    # Secondary anchor: low BCHE before debulking surgery.
    "bche_low": {
        "BCHE": "Positive",
        "PGR": "Negative",
        "GREB1": "Negative",
        "FGFR2": "Negative",
        "BRCA1": "Negative",
        "BRCA2": "Negative",
        "HRD": "Negative",
    },
    "fgfr_altered": {
        "FGFR2": "Positive",
        "PGR": "Negative",
        "BCHE": "Negative",
        "GREB1": "Negative",
        "BRCA1": "Negative",
        "BRCA2": "Negative",
        "HRD": "Negative",
    },
    "brca_altered": {
        "FGFR2": "Negative",
        "BRCA1": "Positive",
        "BRCA2": "Negative",
        "HRD": "Positive",
    },
    "wild_type": {
        "FGFR2": "Negative",
        "PGR": "Negative",
        "BCHE": "Negative",
        "GREB1": "Negative",
        "BRCA1": "Negative",
        "BRCA2": "Negative",
        "HRD": "Negative",
    },
}


# --------------------------------------------------------------------------
# Marker construction
# --------------------------------------------------------------------------


def make_marker(
    name: str,
    state: str,
    variant: str | None = None,
    clinvar: str | None = None,
    cadd: float | None = None,
    revel: float | None = None,
    alphamissense: float | None = None,
) -> TumourMarker:
    note = None
    if name == "HRD":
        note = (
            "Composite signature, not a single variant. Derived from LOH, "
            "telomeric imbalance and large-scale transitions."
        )
    return TumourMarker(
        marker=name,
        state=state,
        variant=variant,
        clinvar_significance=clinvar,
        cadd_phred=cadd,
        revel=revel,
        alphamissense=alphamissense,
        notes=note,
        source="tcga-ov composite profile",
    )


def sample_profile(rng: random.Random) -> dict[str, str]:
    """Draw one marker profile at TCGA-OV-like frequencies.

    BRCA status and HRD are correlated in reality: a BRCA-altered tumour is
    almost always HRD-positive. Modelling them independently would produce
    biologically impossible patients, so HRD is conditioned on BRCA.
    """
    profile: dict[str, str] = {}
    brca_hit = False

    for gene in ("BRCA1", "BRCA2"):
        positive = rng.random() < PLACEHOLDER_FREQUENCIES[gene]
        profile[gene] = "Positive" if positive else "Negative"
        brca_hit = brca_hit or positive

    if brca_hit:
        profile["HRD"] = "Positive"
    else:
        # HRD also arises without a BRCA hit, just less often.
        profile["HRD"] = (
            "Positive" if rng.random() < 0.45 else "Negative"
        )

    for gene in ("FGFR2", "PGR", "BCHE", "GREB1"):
        profile[gene] = (
            "Positive"
            if rng.random() < PLACEHOLDER_FREQUENCIES[gene]
            else "Negative"
        )
    return profile


def profile_to_markers(profile: dict[str, str]) -> list[TumourMarker]:
    """Turn a state dict into full marker records with evidence fields."""
    markers: list[TumourMarker] = []
    for name, state in profile.items():
        if state == "Positive" and name in ("BRCA1", "BRCA2"):
            markers.append(
                make_marker(
                    name,
                    state,
                    variant="placeholder - substitute a real TCGA variant",
                    clinvar="Pathogenic",
                    cadd=32.0,
                    revel=0.85,
                    alphamissense=0.90,
                )
            )
        elif state == "Positive" and name in ("PGR", "GREB1"):
            markers.append(
                make_marker(
                    name,
                    state,
                    variant="expression retained",
                    clinvar=None,
                )
            )
        elif state == "Positive" and name == "BCHE":
            markers.append(
                make_marker(
                    name,
                    state,
                    variant="reduced expression",
                    clinvar=None,
                )
            )
        elif state == "Positive" and name == "FGFR2":
            markers.append(
                make_marker(
                    name,
                    state,
                    variant="amplification / activating alteration",
                    clinvar=None,
                )
            )
        else:
            markers.append(make_marker(name, state))
    return markers


# --------------------------------------------------------------------------
# Real mutation table
# --------------------------------------------------------------------------


def load_mutation_table(path: Path) -> dict[str, dict[str, str]]:
    """Read a cBioPortal mutation export into {sample: {gene: state}}.

    Expects at least the columns Hugo_Symbol and Tumor_Sample_Barcode, which
    is what the cBioPortal and GDC MAF exports provide.
    """
    per_sample: dict[str, dict[str, str]] = {}
    with open(path) as fh:
        reader = csv.DictReader(
            (line for line in fh if not line.startswith("#")), delimiter="\t"
        )
        for row in reader:
            gene = row.get("Hugo_Symbol")
            sample = row.get("Tumor_Sample_Barcode")
            if not gene or not sample:
                continue
            per_sample.setdefault(sample, {})[gene] = "Positive"
    return per_sample


# --------------------------------------------------------------------------
# Application
# --------------------------------------------------------------------------


def apply_markers(
    patient_path: Path, markers: list[TumourMarker], synthetic: bool
) -> None:
    """Write markers into an existing patient record, validating as we go."""
    patient = load_patient(str(patient_path))
    patient.tumour_markers = markers
    patient.provenance["tumour_marker_source"] = (
        "composite TCGA-OV profile" if synthetic else "TCGA-OV mutation table"
    )
    patient.provenance["tumour_markers_synthetic"] = synthetic

    raw = json.loads(patient.to_json())
    validate_patient(raw)
    patient.write(str(patient_path))


def main_markers() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--patients-dir", type=Path, required=True)
    ap.add_argument(
        "--mode", choices=["sample", "table", "case"], default="sample"
    )
    ap.add_argument("--mutations", type=Path, default=None)
    ap.add_argument("--patient-id", default=None)
    ap.add_argument(
        "--profile", choices=sorted(CASE_PROFILES), default="pgr_positive"
    )
    ap.add_argument("--seed", type=int, default=20261203)
    args = ap.parse_args()

    files = sorted(args.patients_dir.glob("*.json"))
    if not files:
        raise SystemExit(f"No patient records in {args.patients_dir}. Run F3.")

    if args.mode == "case":
        if not args.patient_id:
            ap.error("--patient-id required in case mode")
        target = args.patients_dir / f"{args.patient_id}.json"
        if not target.exists():
            raise SystemExit(f"{target} not found")
        markers = profile_to_markers(CASE_PROFILES[args.profile])
        apply_markers(target, markers, synthetic=True)
        print(f"Applied '{args.profile}' profile to {args.patient_id}")
        return

    if args.mode == "table":
        if not args.mutations:
            ap.error("--mutations required in table mode")
        table = load_mutation_table(args.mutations)
        print(f"Loaded mutations for {len(table)} TCGA samples")
        print("NOTE: pairing TCGA tumours to 1000 Genomes patients is "
              "arbitrary. Document the pairing rule you use.")
        # Left deliberately unimplemented: the pairing rule is a scientific
        # decision for you to make and defend, not something to default.
        raise SystemExit("Implement your pairing rule before running table mode.")

    rng = random.Random(args.seed)
    tally: dict[str, int] = {}

    for path in files:
        profile = sample_profile(rng)
        apply_markers(path, profile_to_markers(profile), synthetic=True)
        for gene, state in profile.items():
            if state == "Positive":
                tally[gene] = tally.get(gene, 0) + 1

    print(f"Applied composite profiles to {len(files)} patients (seed {args.seed})")
    print("\nMarker positivity:")
    for gene in ("PGR", "BCHE", "GREB1", "BRCA1", "BRCA2", "HRD", "FGFR2"):
        n = tally.get(gene, 0)
        print(f"  {gene}: {n}/{len(files)} ({100 * n / len(files):.1f}%)")

    if tally.get("PGR", 0) == 0:
        print("\nNo PGR-positive patients drawn. Use --mode case "
              "--profile pgr_positive to build the anchor patient.")



# ==========================================================================
# F5 - KNOWLEDGE GRAPH
# ==========================================================================
#
# F5 :: the knowledge graph.
#
# Loads genes, drugs, guidelines and evidence tiers into Neo4j, and provides the
# query that demonstrates the anchor path.
#
# Why a graph rather than a table
# -------------------------------
# A lookup table would need one row per (marker, gene, drug) combination. The
# graph stores each edge once and lets you walk paths that were never explicitly
# written down. The anchor path is the demonstration:
#
#     (Gene FGFR2)-[:TARGET_OF]->(Drug erdafitinib)-[:METABOLIZED_BY]->(Gene CYP2C9)
#
# Nobody encoded "FGFR2 relates to CYP2C9". The system finds it by traversal.
# Add a drug and new connections appear for free.
#
# Usage
# -----
#     # start Neo4j first:
#     #   docker run -d --name neo4j -p 7474:7474 -p 7687:7687 \
#     #       -e NEO4J_AUTH=neo4j/ovpgx2026 neo4j:5
#
#     python -m src.f5_graph --build
#     python -m src.f5_graph --anchor-path
#     python -m src.f5_graph --stats
try:
    from neo4j import GraphDatabase
except ImportError:  # pragma: no cover
    GraphDatabase = None

# KB_PATH is defined once at the top of this file. The original modules
# each computed their own; the single-file build uses the shared one.

URI = os.environ.get("NEO4J_URI", "bolt://localhost:7687")
USER = os.environ.get("NEO4J_USER", "neo4j")
PASSWORD = os.environ.get("NEO4J_PASSWORD", "ovpgx2026")


# --------------------------------------------------------------------------
# Schema
# --------------------------------------------------------------------------

CONSTRAINTS = [
    "CREATE CONSTRAINT gene_symbol IF NOT EXISTS "
    "FOR (g:Gene) REQUIRE g.symbol IS UNIQUE",
    "CREATE CONSTRAINT drug_name IF NOT EXISTS "
    "FOR (d:Drug) REQUIRE d.name IS UNIQUE",
    "CREATE CONSTRAINT guideline_id IF NOT EXISTS "
    "FOR (g:Guideline) REQUIRE g.rule_id IS UNIQUE",
    "CREATE CONSTRAINT marker_name IF NOT EXISTS "
    "FOR (m:Marker) REQUIRE m.name IS UNIQUE",
]


class GraphBuilder:
    def __init__(self, uri: str = URI, auth: tuple[str, str] | None = None):
        if GraphDatabase is None:
            raise RuntimeError(
                "neo4j driver not installed. pip install neo4j"
            )
        self.driver = GraphDatabase.driver(
            uri, auth=auth or (USER, PASSWORD)
        )

    def close(self) -> None:
        self.driver.close()

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()

    # -- building -------------------------------------------------------

    def wipe(self) -> None:
        """Clear the graph. Build is idempotent; this makes it repeatable."""
        with self.driver.session() as s:
            s.run("MATCH (n) DETACH DELETE n")

    def apply_constraints(self) -> None:
        with self.driver.session() as s:
            for stmt in CONSTRAINTS:
                s.run(stmt)

    def load_kb(self, kb: dict[str, Any]) -> dict[str, int]:
        """Load the knowledge base into the graph. Returns node counts."""
        with self.driver.session() as s:
            # Tier nodes first, so everything can point at them.
            for tier, label in kb.get("tiers", {}).items():
                s.run(
                    "MERGE (t:EvidenceLevel {tier: $tier}) "
                    "SET t.description = $label",
                    tier=int(tier),
                    label=label,
                )

            # Indications: Marker -[:INDICATES]-> Drug, and the
            # Gene -[:TARGET_OF]-> Drug edge that the anchor path needs.
            for rule in kb.get("indications", []):
                s.run(
                    """
                    MERGE (m:Marker {name: $marker})
                    MERGE (d:Drug {name: $drug})
                      SET d.drug_class = $drug_class
                    MERGE (g:Gene {symbol: $marker})
                      SET g.is_target = true
                    MERGE (t:EvidenceLevel {tier: $tier})
                    MERGE (gl:Guideline {rule_id: $rule_id})
                      SET gl.action = $action,
                          gl.source = $source,
                          gl.verified = $verified
                    MERGE (m)-[r:INDICATES {state: $state}]->(d)
                      SET r.rule_id = $rule_id
                    MERGE (g)-[:TARGET_OF]->(d)
                    MERGE (gl)-[:HAS_EVIDENCE]->(t)
                    MERGE (gl)-[:APPLIES_TO]->(d)
                    """,
                    marker=rule["marker"],
                    drug=rule["drug"],
                    drug_class=rule.get("drug_class"),
                    state=rule["state"],
                    tier=rule["tier"],
                    rule_id=rule["id"],
                    action=rule["action"],
                    source=rule["source"],
                    verified=bool(rule.get("verified")),
                )

            # PGx rules: Drug -[:METABOLIZED_BY]-> Gene, plus the
            # phenotype-specific guideline edge.
            for rule in kb.get("pgx_rules", []):
                s.run(
                    """
                    MERGE (d:Drug {name: $drug})
                    MERGE (g:Gene {symbol: $gene})
                      SET g.is_pharmacogene = true
                    MERGE (t:EvidenceLevel {tier: $tier})
                    MERGE (gl:Guideline {rule_id: $rule_id})
                      SET gl.action = $action,
                          gl.source = $source,
                          gl.severity = $severity,
                          gl.phenotypes = $phenotypes,
                          gl.verified = $verified
                    MERGE (d)-[:METABOLIZED_BY]->(g)
                    MERGE (gl)-[:HAS_EVIDENCE]->(t)
                    MERGE (gl)-[:APPLIES_TO]->(d)
                    MERGE (gl)-[:DEPENDS_ON]->(g)
                    """,
                    drug=rule["drug"],
                    gene=rule["gene"],
                    tier=rule["tier"],
                    rule_id=rule["id"],
                    action=rule["action"],
                    source=rule["source"],
                    severity=rule.get("severity", "note"),
                    phenotypes=rule["phenotypes"],
                    verified=bool(rule.get("verified")),
                )

        return self.stats()

    # -- querying -------------------------------------------------------

    def stats(self) -> dict[str, int]:
        """Node and edge counts. This is deliverable R4."""
        out: dict[str, int] = {}
        with self.driver.session() as s:
            for label in ["Gene", "Drug", "Guideline", "Marker",
                          "EvidenceLevel"]:
                rec = s.run(
                    f"MATCH (n:{label}) RETURN count(n) AS c"
                ).single()
                out[label] = rec["c"] if rec else 0
            rec = s.run(
                "MATCH ()-[r]->() RETURN count(r) AS c"
            ).single()
            out["relationships"] = rec["c"] if rec else 0
        return out

    def anchor_path(self, target: str = "FGFR2") -> list[dict[str, Any]]:
        """The query the whole project exists to demonstrate.

        Walks target gene -> drug -> pharmacogene. Nothing in the data says
        these two genes are connected; the path is discovered.
        """
        query = """
        MATCH (target:Gene {symbol: $target})-[:TARGET_OF]->(d:Drug)
              -[:METABOLIZED_BY]->(pgx:Gene)
        OPTIONAL MATCH (gl:Guideline)-[:APPLIES_TO]->(d)
        WHERE (gl)-[:DEPENDS_ON]->(pgx)
        OPTIONAL MATCH (gl)-[:HAS_EVIDENCE]->(t:EvidenceLevel)
        RETURN target.symbol AS target,
               d.name        AS drug,
               pgx.symbol    AS pharmacogene,
               gl.action     AS action,
               t.tier        AS tier,
               gl.verified   AS verified
        ORDER BY tier, drug
        """
        with self.driver.session() as s:
            return [dict(r) for r in s.run(query, target=target)]

    def drugs_for_gene(self, gene: str) -> list[dict[str, Any]]:
        """Every drug touched by one gene, either as target or as metaboliser.

        Useful for the demo: it shows one germline gene reaching several
        drugs, which is the argument for genotyping once rather than per-drug.
        """
        query = """
        MATCH (g:Gene {symbol: $gene})
        OPTIONAL MATCH (g)-[:TARGET_OF]->(targeted:Drug)
        OPTIONAL MATCH (metabolised:Drug)-[:METABOLIZED_BY]->(g)
        RETURN collect(DISTINCT targeted.name)    AS as_target,
               collect(DISTINCT metabolised.name) AS as_pharmacogene
        """
        with self.driver.session() as s:
            return [dict(r) for r in s.run(query, gene=gene)]


# --------------------------------------------------------------------------
# CLI
# --------------------------------------------------------------------------


def main_graph() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--kb", type=Path, default=KB_PATH)
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--wipe", action="store_true",
                    help="clear the graph before building")
    ap.add_argument("--stats", action="store_true")
    ap.add_argument("--anchor-path", action="store_true")
    ap.add_argument("--gene", default=None,
                    help="show every drug touched by this gene")
    ap.add_argument("--target", default=None,
                    help="override the anchor target (default from the KB)")
    args = ap.parse_args()

    kb = json.loads(args.kb.read_text())
    target = args.target or kb.get("anchor_target", "FGFR2")

    with GraphBuilder() as gb:
        if args.wipe:
            gb.wipe()
            print("graph cleared")

        if args.build:
            gb.apply_constraints()
            counts = gb.load_kb(kb)
            print("built:")
            for k, v in counts.items():
                print(f"  {k:<16}{v}")

        if args.stats:
            print(json.dumps(gb.stats(), indent=2))

        if args.anchor_path:
            rows = gb.anchor_path(target)
            if not rows:
                print(f"No path found from {target}.")
                print("Either the KB has no indication for this target, or")
                print("no drug for it has a METABOLIZED_BY edge.")
            for r in rows:
                flag = "" if r.get("verified") else "  [UNVERIFIED]"
                print(f"{r['target']} -> {r['drug']} -> {r['pharmacogene']}"
                      f"  (tier {r['tier']}){flag}")
                if r.get("action"):
                    print(f"    {r['action']}")

        if args.gene:
            for r in gb.drugs_for_gene(args.gene):
                print(f"{args.gene} as target of: {r['as_target']}")
                print(f"{args.gene} metabolises:   {r['as_pharmacogene']}")



# ==========================================================================
# F6 - RECOMMENDATION ENGINE
# ==========================================================================
#
# F6 :: the recommendation engine.
#
# Takes a patient record (ZAI's output) plus the knowledge base, and produces a
# list of drug recommendations, each carrying an evidence tier and a source.
#
# Two kinds of rule, combined:
#
#   indication rules   tumour marker state  -> a drug is a candidate
#   pgx rules          (gene, phenotype)    -> that drug needs a modifier
#
# A drug can appear from an indication, from a supportive-care list, or both.
# A pgx modifier only attaches to a drug that is already on the list - we do not
# warn about drugs the patient will never receive.
#
# Safety design
# -------------
# Rules with verified:false are withheld. The whole point of this system is that
# recommendations are traceable, so emitting text nobody has checked against the
# source would defeat it. Pass --allow-unverified during development only; the
# output is stamped so the state is visible.
#
# Usage
# -----
#     python -m src.f6_rules --patient out/patients/MOCK001.json
#     python -m src.f6_rules --patients-dir out/patients --summary
# KB_PATH is defined once at the top of this file. The original modules
# each computed their own; the single-file build uses the shared one.

#: Ordering for display. Caution first - a clinician reading one page should
#: hit the things that change management before the reassurances.
SEVERITY_ORDER = {"caution": 0, "note": 1, "none": 2}


# --------------------------------------------------------------------------
# Output types
# --------------------------------------------------------------------------


@dataclass
class Modifier:
    """One pharmacogenomic consideration attached to one drug."""

    rule_id: str
    gene: str
    diplotype: str
    phenotype: str
    severity: str  # caution | note | none
    action: str
    tier: int
    source: str
    evidence_note: str | None = None


@dataclass
class Recommendation:
    """One drug, why it is on the list, and what modifies its use."""

    drug: str
    origin: str  # "indication" | "supportive"
    reason: str
    tier: int
    source: str
    modifiers: list[Modifier] = field(default_factory=list)
    caveat: str | None = None

    @property
    def severity(self) -> str:
        if not self.modifiers:
            return "none"
        return min(
            (m.severity for m in self.modifiers),
            key=lambda s: SEVERITY_ORDER.get(s, 9),
        )


@dataclass
class PatientReport:
    patient_id: str
    super_population: str | None
    synthetic: bool
    recommendations: list[Recommendation] = field(default_factory=list)
    #: Genes that could not be called. Listed explicitly so the clinician can
    #: see what the system did NOT know, which is as important as what it did.
    indeterminate_genes: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)

    def to_json(self, indent: int = 2) -> str:
        return json.dumps(asdict(self), indent=indent, default=str)


# --------------------------------------------------------------------------
# Engine
# --------------------------------------------------------------------------


class RulesEngine:
    def __init__(self, kb: dict[str, Any], allow_unverified: bool = False):
        self.kb = kb
        self.allow_unverified = allow_unverified
        self._withheld: list[str] = []

    @classmethod
    def from_file(cls, path: Path | str = KB_PATH, **kw) -> "RulesEngine":
        with open(path) as fh:
            return cls(json.load(fh), **kw)

    # -- gating ---------------------------------------------------------

    def _usable(self, rule: dict[str, Any]) -> bool:
        """A rule is usable if it has been verified, or we are in dev mode."""
        if rule.get("verified"):
            return True
        if self.allow_unverified:
            self._withheld.append(rule.get("id", "?"))
            return True
        self._withheld.append(rule.get("id", "?"))
        return False

    # -- the two rule passes --------------------------------------------

    def _indications(self, patient: Patient) -> list[Recommendation]:
        """Pass 1: which drugs does this patient's tumour point at?"""
        out: list[Recommendation] = []
        seen: set[str] = set()

        for rule in self.kb.get("indications", []):
            marker = patient.marker(rule["marker"])
            if marker is None:
                continue
            if marker.state != rule["state"]:
                continue
            if not self._usable(rule):
                continue
            # One entry per drug. BRCA1 and BRCA2 both point at olaparib;
            # the clinician should see olaparib once, not twice.
            if rule["drug"] in seen:
                continue
            seen.add(rule["drug"])

            out.append(
                Recommendation(
                    drug=rule["drug"],
                    origin="indication",
                    reason=rule["action"],
                    tier=rule["tier"],
                    source=rule["source"],
                    caveat=rule.get("caveat"),
                )
            )
        return out

    def _supportive(self, existing: set[str]) -> list[Recommendation]:
        """Pass 2: drugs this patient will receive regardless of the tumour."""
        out: list[Recommendation] = []
        for entry in self.kb.get("supportive_drugs", []):
            if not entry.get("always_consider"):
                continue
            if entry["drug"] in existing:
                continue
            out.append(
                Recommendation(
                    drug=entry["drug"],
                    origin="supportive",
                    reason=entry["reason"],
                    tier=1,
                    source="standard of care",
                )
            )
        return out

    def _attach_modifiers(
        self, patient: Patient, recs: list[Recommendation]
    ) -> None:
        """Pass 3: attach pgx modifiers to drugs already on the list."""
        by_drug = {r.drug: r for r in recs}

        for rule in self.kb.get("pgx_rules", []):
            rec = by_drug.get(rule["drug"])
            if rec is None:
                continue  # patient is not getting this drug

            call = patient.gene(rule["gene"])
            if call is None:
                continue
            if call.phenotype not in rule["phenotypes"]:
                continue
            if not self._usable(rule):
                continue

            rec.modifiers.append(
                Modifier(
                    rule_id=rule["id"],
                    gene=rule["gene"],
                    diplotype=call.diplotype,
                    phenotype=call.phenotype,
                    severity=rule.get("severity", "note"),
                    action=rule["action"],
                    tier=rule["tier"],
                    source=rule["source"],
                    evidence_note=rule.get("evidence_note"),
                )
            )

    # -- public ---------------------------------------------------------

    def evaluate(self, patient: Patient) -> PatientReport:
        self._withheld = []

        recs = self._indications(patient)
        recs += self._supportive({r.drug for r in recs})
        self._attach_modifiers(patient, recs)

        recs.sort(
            key=lambda r: (SEVERITY_ORDER.get(r.severity, 9), r.drug)
        )

        # Indeterminate genes are reported whether or not a rule fired. A
        # clinician needs to know the system was blind to CYP2D6, not just
        # that it had nothing to say about ondansetron.
        indeterminate = [
            c.gene for c in patient.gene_calls if c.phenotype == "Indeterminate"
        ]

        warnings: list[str] = []
        if indeterminate:
            warnings.append(
                f"{len(indeterminate)} gene(s) could not be called: "
                f"{', '.join(sorted(indeterminate))}. Absence of a "
                "recommendation does not mean absence of risk."
            )
        if patient.synthetic_genotype:
            warnings.append(
                "This genotype was constructed, not observed."
            )
        if self._withheld and not self.allow_unverified:
            warnings.append(
                f"{len(set(self._withheld))} rule(s) withheld pending "
                "verification against their source."
            )
        if self.allow_unverified:
            warnings.append(
                "DEVELOPMENT MODE: unverified rules were applied. "
                "Not for any real use."
            )

        return PatientReport(
            patient_id=patient.patient_id,
            super_population=patient.super_population,
            synthetic=patient.synthetic_genotype,
            recommendations=recs,
            indeterminate_genes=sorted(indeterminate),
            warnings=warnings,
        )


# --------------------------------------------------------------------------
# CLI
# --------------------------------------------------------------------------


def render_text(report: PatientReport) -> str:
    """Plain-text rendering, for the CLI and for log output."""
    lines = [f"Patient {report.patient_id}"]
    if report.super_population:
        lines.append(f"Population: {report.super_population}")
    lines.append("")

    for w in report.warnings:
        lines.append(f"  ! {w}")
    if report.warnings:
        lines.append("")

    if not report.recommendations:
        lines.append("  No recommendations.")

    symbol = {"caution": "[!]", "note": "[.]", "none": "[ ]"}
    for rec in report.recommendations:
        lines.append(f"{symbol[rec.severity]} {rec.drug.upper()}")
        lines.append(f"      {rec.reason}")
        lines.append(f"      Tier {rec.tier} · {rec.source}")
        if rec.caveat:
            lines.append(f"      CAVEAT: {rec.caveat}")
        for m in rec.modifiers:
            lines.append(
                f"      -> {m.gene} {m.diplotype} ({m.phenotype})"
            )
            lines.append(f"         {m.action}")
            lines.append(f"         Tier {m.tier} · {m.source}")
            if m.evidence_note:
                lines.append(f"         NOTE: {m.evidence_note}")
        lines.append("")

    return "\n".join(lines)


def main_rules() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--patient", type=Path, default=None)
    ap.add_argument("--patients-dir", type=Path, default=None)
    ap.add_argument("--kb", type=Path, default=KB_PATH)
    ap.add_argument("--allow-unverified", action="store_true",
                    help="development only; applies unverified rules")
    ap.add_argument("--summary", action="store_true",
                    help="cohort counts instead of per-patient output")
    ap.add_argument("--json", action="store_true")
    args = ap.parse_args()

    engine = RulesEngine.from_file(
        args.kb, allow_unverified=args.allow_unverified
    )

    if args.patient:
        report = engine.evaluate(load_patient(str(args.patient)))
        print(report.to_json() if args.json else render_text(report))
        return

    if not args.patients_dir:
        ap.error("pass --patient or --patients-dir")

    files = sorted(args.patients_dir.glob("*.json"))
    reports = [engine.evaluate(load_patient(str(f))) for f in files]

    if not args.summary:
        for r in reports:
            print(render_text(r))
            print("-" * 60)
        return

    # Cohort summary - this is result R3.
    by_pop: dict[str, dict[str, int]] = {}
    for r in reports:
        pop = r.super_population or "unknown"
        bucket = by_pop.setdefault(pop, {"n": 0, "actionable": 0, "indet": 0})
        bucket["n"] += 1
        if any(rec.severity == "caution" for rec in r.recommendations):
            bucket["actionable"] += 1
        if r.indeterminate_genes:
            bucket["indet"] += 1

    print(f"{len(reports)} patients\n")
    print(f"{'pop':<10}{'n':>6}{'actionable':>13}{'any indet':>12}")
    for pop in sorted(by_pop):
        b = by_pop[pop]
        pct = 100 * b["actionable"] / b["n"] if b["n"] else 0
        ipct = 100 * b["indet"] / b["n"] if b["n"] else 0
        print(f"{pop:<10}{b['n']:>6}{pct:>12.1f}%{ipct:>11.1f}%")

    print("\nA gap between populations here is result R3. Report it.")



# ==========================================================================
# F8 - VALIDATION HARNESS
# ==========================================================================
#
# F8 :: the validation harness.
#
# Two independent streams, so a failure tells you which half is at fault.
#
#   Stream 1 (ZAI)  genotype accuracy  -> R1, concordance against GeT-RM
#   Stream 2 (YD)   rule correctness   -> R2, agreement with CPIC test cases
#   Stream 3 (both) cohort coverage    -> R3, by super-population
#
# Usage
# -----
#     python -m src.f8_validate --stream 1 \\
#         --patients-dir out/patients --truth data/getrm_truth.tsv
#     python -m src.f8_validate --stream 2 --cases data/cpic_test_cases.json
#     python -m src.f8_validate --stream 3 --patients-dir out/patients
# --------------------------------------------------------------------------
# Stream 1 :: genotype concordance (R1)
# --------------------------------------------------------------------------


def normalise_diplotype(dip: str) -> str:
    """Make diplotypes comparable.

    *1/*3 and *3/*1 are the same call. Sorting the alleles makes string
    comparison safe. Without this you will report spurious discordance.
    """
    dip = dip.strip().replace(" ", "")
    if "/" not in dip:
        return dip
    alleles = sorted(dip.split("/"))
    return "/".join(alleles)


def load_truth(path: Path) -> dict[tuple[str, str], str]:
    """Read GeT-RM consensus genotypes.

    Expects TSV with columns: sample, gene, diplotype.
    Build this yourself from the published GeT-RM tables - transcribe only
    the genes and samples you actually use.
    """
    truth: dict[tuple[str, str], str] = {}
    with open(path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            truth[(row["sample"], row["gene"])] = row["diplotype"]
    return truth


def stream1(patients_dir: Path, truth_path: Path) -> dict:
    truth = load_truth(truth_path)

    per_gene: dict[str, dict[str, int]] = defaultdict(
        lambda: {"n": 0, "match": 0}
    )
    discordant: list[dict] = []

    for path in sorted(patients_dir.glob("*.json")):
        patient = load_patient(str(path))
        for call in patient.gene_calls:
            key = (patient.patient_id, call.gene)
            if key not in truth:
                continue  # no ground truth for this sample/gene

            expected = normalise_diplotype(truth[key])
            observed = normalise_diplotype(call.diplotype)

            per_gene[call.gene]["n"] += 1
            if expected == observed:
                per_gene[call.gene]["match"] += 1
            else:
                discordant.append({
                    "sample": patient.patient_id,
                    "gene": call.gene,
                    "expected": expected,
                    "observed": observed,
                    "phenotype": call.phenotype,
                    "n_missing_positions": len(call.missing_positions),
                    "warnings": call.warnings,
                })

    total_n = sum(v["n"] for v in per_gene.values())
    total_match = sum(v["match"] for v in per_gene.values())

    return {
        "stream": 1,
        "metric": "R1 genotype concordance",
        "target": 0.95,
        "n_compared": total_n,
        "concordance": (total_match / total_n) if total_n else None,
        "per_gene": {
            g: {
                "n": v["n"],
                "concordance": v["match"] / v["n"] if v["n"] else None,
            }
            for g, v in sorted(per_gene.items())
        },
        "discordant": discordant,
    }


# --------------------------------------------------------------------------
# Stream 2 :: rule correctness (R2)
# --------------------------------------------------------------------------


def stream2(cases_path: Path, kb_path: Path) -> dict:
    """Assert the engine returns each guideline's own recommendation.

    A test case is a minimal synthetic patient plus the rule_id that should
    fire. Build these from the CPIC guideline tables: for every phenotype a
    guideline covers, one case.

    Target is 100%. Anything less is a bug in the rules, not a finding.
    """

    cases = json.loads(cases_path.read_text())
    engine = RulesEngine.from_file(kb_path, allow_unverified=True)

    passed, failed = 0, []

    for case in cases["cases"]:
        patient = Patient(
            patient_id=case["id"],
            gene_calls=[GeneCall(**g) for g in case.get("gene_calls", [])],
            tumour_markers=[
                TumourMarker(**m) for m in case.get("tumour_markers", [])
            ],
        )
        report = engine.evaluate(patient)

        fired = {
            m.rule_id
            for rec in report.recommendations
            for m in rec.modifiers
        }
        expected = set(case.get("expect_rules", []))
        forbidden = set(case.get("forbid_rules", []))

        missing = expected - fired
        wrongly_fired = forbidden & fired

        if not missing and not wrongly_fired:
            passed += 1
        else:
            failed.append({
                "case": case["id"],
                "description": case.get("description"),
                "missing": sorted(missing),
                "wrongly_fired": sorted(wrongly_fired),
                "actually_fired": sorted(fired),
            })

    total = len(cases["cases"])
    return {
        "stream": 2,
        "metric": "R2 guideline agreement",
        "target": 1.0,
        "n_cases": total,
        "n_passed": passed,
        "agreement": passed / total if total else None,
        "failures": failed,
    }


# --------------------------------------------------------------------------
# Stream 3 :: cohort coverage by ancestry (R3)
# --------------------------------------------------------------------------


def stream3(patients_dir: Path, kb_path: Path) -> dict:
    """Does the system serve every population equally?

    The expected finding is that it does not. Guideline evidence and allele
    definitions were built mainly on European cohorts, so coverage is usually
    worse elsewhere. That gap is a result worth reporting, not a bug to fix.
    """
    engine = RulesEngine.from_file(kb_path, allow_unverified=True)

    by_pop: dict[str, dict] = defaultdict(
        lambda: {"n": 0, "actionable": 0, "any_indeterminate": 0,
                 "indeterminate_genes": defaultdict(int)}
    )

    for path in sorted(patients_dir.glob("*.json")):
        patient = load_patient(str(path))
        report = engine.evaluate(patient)
        pop = patient.super_population or "unknown"

        b = by_pop[pop]
        b["n"] += 1
        if any(r.severity == "caution" for r in report.recommendations):
            b["actionable"] += 1
        if report.indeterminate_genes:
            b["any_indeterminate"] += 1
        for gene in report.indeterminate_genes:
            b["indeterminate_genes"][gene] += 1

    out = {}
    for pop, b in sorted(by_pop.items()):
        out[pop] = {
            "n": b["n"],
            "pct_actionable": round(100 * b["actionable"] / b["n"], 1),
            "pct_any_indeterminate": round(
                100 * b["any_indeterminate"] / b["n"], 1
            ),
            "indeterminate_by_gene": dict(b["indeterminate_genes"]),
        }

    rates = [v["pct_actionable"] for v in out.values()]
    return {
        "stream": 3,
        "metric": "R3 coverage by super-population",
        "by_population": out,
        "spread_percentage_points": (
            round(max(rates) - min(rates), 1) if rates else None
        ),
        "interpretation": (
            "A large spread means the system serves some ancestry groups "
            "better than others. Report the number and explain why."
        ),
    }


# --------------------------------------------------------------------------
# CLI
# --------------------------------------------------------------------------


def main_validate() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--stream", type=int, choices=[1, 2, 3], required=True)
    ap.add_argument("--patients-dir", type=Path, default=Path("out/patients"))
    ap.add_argument("--truth", type=Path, default=None)
    ap.add_argument("--cases", type=Path, default=None)
    ap.add_argument("--kb", type=Path, default=KB_PATH)
    ap.add_argument("--out", type=Path, default=None)
    args = ap.parse_args()

    if args.stream == 1:
        if not args.truth:
            ap.error("--truth required for stream 1")
        result = stream1(args.patients_dir, args.truth)
    elif args.stream == 2:
        if not args.cases:
            ap.error("--cases required for stream 2")
        result = stream2(args.cases, args.kb)
    else:
        result = stream3(args.patients_dir, args.kb)

    text = json.dumps(result, indent=2)
    print(text)
    if args.out:
        args.out.write_text(text)
        print(f"\nwritten to {args.out}", flush=True)



# ==========================================================================
# F7 - CLINICIAN REPORT (Streamlit)
# ==========================================================================
#
# F7 :: the clinician-facing report.
#
#     streamlit run src/f7_report.py -- --patients-dir out/patients
#
# Design rules, in priority order:
#
#   1. Anything that changes management appears first.
#   2. Every line carries a source. No source, no line.
#   3. What the system could NOT determine is shown, not hidden. A clinician
#      who does not know CYP2D6 was uncallable may read silence as safety.
#   4. Evidence tiers are visually distinct. A simulation-based prediction must
#      not look like a published guideline.
#
# Keep this page simple. It is the piece most likely to expand and eat the
# final week. One page, no styling pass, no interactivity beyond patient
# selection.
TIER_LABEL = {
    1: "Tier 1 · CPIC guideline",
    2: "Tier 2 · FDA label",
    3: "Tier 3 · research only",
}

SEVERITY_STYLE = {
    "caution": ("🔴", "Action may be needed"),
    "note": ("🟡", "Worth noting"),
    "none": ("⚪", "No action indicated"),
}


def parse_args() -> argparse.Namespace:
    ap = argparse.ArgumentParser()
    ap.add_argument("--patients-dir", type=Path,
                    default=Path("out/patients"))
    ap.add_argument("--kb", type=Path, default=KB_PATH)
    ap.add_argument("--allow-unverified", action="store_true")
    known, _ = ap.parse_known_args()
    return known


def render_recommendation(rec) -> None:
    icon, label = SEVERITY_STYLE.get(rec.severity, ("⚪", ""))

    with st.container(border=True):
        st.markdown(f"### {icon} {rec.drug.title()}")
        st.caption(label)
        st.write(rec.reason)

        if rec.caveat:
            st.warning(f"**Caveat:** {rec.caveat}")

        st.caption(f"{TIER_LABEL.get(rec.tier, rec.tier)} · {rec.source}")

        for m in rec.modifiers:
            st.divider()
            st.markdown(
                f"**{m.gene}** `{m.diplotype}` — {m.phenotype}"
            )
            st.write(m.action)
            if m.evidence_note:
                st.info(m.evidence_note)
            st.caption(f"{TIER_LABEL.get(m.tier, m.tier)} · {m.source}")


def render(report: PatientReport) -> None:
    st.title(f"Patient {report.patient_id}")

    cols = st.columns(3)
    cols[0].metric("Recommendations", len(report.recommendations))
    cols[1].metric(
        "Needs attention",
        sum(1 for r in report.recommendations if r.severity == "caution"),
    )
    cols[2].metric("Genes not called", len(report.indeterminate_genes))

    for w in report.warnings:
        st.warning(w)

    if report.synthetic:
        st.error(
            "Synthetic patient. This genotype was constructed for "
            "demonstration and does not describe a real person."
        )

    st.divider()

    if not report.recommendations:
        st.info("No recommendations generated for this patient.")
        return

    for rec in report.recommendations:
        render_recommendation(rec)

    # Point 3: what the system did not know.
    if report.indeterminate_genes:
        st.divider()
        st.subheader("Could not be determined")
        st.write(
            "These genes could not be called from the available data. "
            "No recommendation was generated for them, which is not the "
            "same as no risk."
        )
        for gene in report.indeterminate_genes:
            st.markdown(f"- **{gene}** — genotype unknown")


def main_report() -> None:
    args = parse_args()
    st.set_page_config(page_title="OvPGx-CDS", layout="centered")

    files = sorted(args.patients_dir.glob("*.json"))
    if not files:
        st.error(f"No patient records in {args.patients_dir}.")
        st.stop()

    with st.sidebar:
        st.header("Patient")
        choice = st.selectbox(
            "Select", files, format_func=lambda p: p.stem
        )
        st.caption(f"{len(files)} records loaded")
        st.divider()
        st.caption(
            "Prototype for an academic project. Synthetic data only. "
            "Not for clinical use."
        )

    engine = RulesEngine.from_file(
        args.kb, allow_unverified=args.allow_unverified
    )
    render(engine.evaluate(load_patient(str(choice))))


# ==========================================================================
# SELF TEST - runs with no external data
# ==========================================================================


def cmd_selftest() -> int:
    """Check the contract and the engine without touching the filesystem.

    Useful as a first command on a new machine: if this passes, the Python
    half of the project works and any later failure is data or environment.
    """
    failures: list[str] = []

    def check(name: str, condition: bool) -> None:
        print(f"  {'PASS' if condition else 'FAIL'}  {name}")
        if not condition:
            failures.append(name)

    kb = DEFAULT_KNOWLEDGE_BASE
    engine = RulesEngine(kb, allow_unverified=True)
    strict = RulesEngine(kb, allow_unverified=False)

    def patient(genes=None, markers=None):
        return Patient(
            patient_id="SELFTEST",
            gene_calls=[GeneCall(**g) for g in (genes or [])],
            tumour_markers=[TumourMarker(**m) for m in (markers or [])],
        )

    PM = {"gene": "CYP2D6", "diplotype": "*4/*4",
          "call_type": "metabolizer", "phenotype": "Poor Metabolizer"}
    UM = {"gene": "CYP2D6", "diplotype": "*1/*1xN",
          "call_type": "metabolizer", "phenotype": "Ultrarapid Metabolizer"}
    PGR_POS = [{"marker": "PGR", "state": "Positive"}]

    print("\nschema and contract")
    raw = DEFAULT_MOCK_PATIENT
    try:
        validate_patient(raw)
        check("mock patient validates", True)
    except SchemaError as exc:
        check(f"mock patient validates ({exc})", False)

    bad = json.loads(json.dumps(raw))
    bad["gene_calls"][0]["phenotype"] = "Sort Of Slow"
    try:
        validate_patient(bad)
        check("rejects an unknown phenotype", False)
    except SchemaError:
        check("rejects an unknown phenotype", True)

    check("Indeterminate is never coerced",
          normalise_phenotype(None, "CYP2D6") == "Indeterminate"
          and normalise_phenotype("nonsense", "CYP2D6") == "Indeterminate")
    check("ultrarapid is not matched as rapid",
          normalise_phenotype("Ultrarapid Metabolizer", "CYP2D6")
          == "Ultrarapid Metabolizer")
    check("VKORC1 uses the sensitivity vocabulary",
          normalise_phenotype("Poor Metabolizer", "VKORC1") == "Indeterminate")
    check("BCHE stays out of the callable panel",
          "BCHE" not in CORE_PGX_GENES and "BCHE" in UNCALLABLE_GENES)

    print("\nverification gate")
    report = strict.evaluate(patient([PM], PGR_POS))
    check("unverified rules are withheld",
          all(r.modifiers == [] for r in report.recommendations))
    check("withholding is announced",
          any("withheld" in w for w in report.warnings))
    check("dev mode is stamped",
          any("DEVELOPMENT MODE" in w
              for w in engine.evaluate(patient([PM])).warnings))

    print("\nthe anchor: PGR positive + CYP2D6 poor metabolizer")
    report = engine.evaluate(patient([PM], PGR_POS))
    tam = [r for r in report.recommendations if r.drug == "tamoxifen"]
    check("tamoxifen is recommended", len(tam) == 1)
    if tam:
        check("CYP2D6 modifier attached",
              any(m.gene == "CYP2D6" for m in tam[0].modifiers))
        check("Tier 1, not Tier 2", tam[0].tier == 1)
        check("flagged as needing attention", tam[0].severity == "caution")
        check("carries the breast-cancer scope caveat", bool(tam[0].caveat))

    print("\nscope and safety")
    neg = engine.evaluate(patient([PM], [{"marker": "PGR",
                                          "state": "Negative"}]))
    check("no tamoxifen when PGR is negative",
          not any(r.drug == "tamoxifen" for r in neg.recommendations))
    check("an alternative is still offered",
          any(r.drug == "aromatase inhibitor" for r in neg.recommendations))

    indet = engine.evaluate(patient([{
        "gene": "CYP2D6", "diplotype": "Unknown/Unknown",
        "call_type": "metabolizer", "phenotype": "Indeterminate"}], PGR_POS))
    check("an uncallable gene fires no rule",
          all(r.modifiers == [] for r in indet.recommendations))
    check("and is surfaced, not hidden",
          "CYP2D6" in indet.indeterminate_genes)

    print("\none gene, two drugs, opposite directions")
    both = engine.evaluate(patient([UM], PGR_POS))
    fired = {m.rule_id for r in both.recommendations for m in r.modifiers}
    check("tamoxifen says standard dose",
          "PGX-CYP2D6-TAM-UM" in fired)
    check("ondansetron says use something else",
          "PGX-CYP2D6-ONDAN-UM" in fired)

    print("\nthe negative control")
    ruca = engine.evaluate(patient([PM], [{"marker": "BRCA1",
                                           "state": "Positive"}]))
    mods = [m for r in ruca.recommendations if r.drug == "rucaparib"
            for m in r.modifiers if m.gene == "CYP2D6"]
    check("same gene and phenotype, no dose change",
          len(mods) == 1 and mods[0].severity == "none" and mods[0].tier == 3)

    print("\nprovenance")
    full = engine.evaluate(patient([PM], PGR_POS))
    check("every recommendation has a source",
          all(r.source for r in full.recommendations))
    check("every modifier has a source and a tier",
          all(m.source and m.tier in (1, 2, 3)
              for r in full.recommendations for m in r.modifiers))
    severities = [r.severity for r in full.recommendations]
    check("caution sorts first",
          severities == sorted(
              severities,
              key=lambda s: {"caution": 0, "note": 1, "none": 2}[s]))

    print("\nknowledge base integrity")
    ids = [r["id"] for r in kb["indications"] + kb["pgx_rules"]]
    check("rule ids are unique", len(ids) == len(set(ids)))
    check("every rule has a tier and a source",
          all(r.get("tier") in (1, 2, 3) and r.get("source")
              for r in kb["indications"] + kb["pgx_rules"]))
    check("every rule ships unverified",
          all(not r.get("verified")
              for r in kb["indications"] + kb["pgx_rules"]))
    check("the anchor is PGR with BCHE secondary",
          kb["anchor_target"] == "PGR"
          and kb["secondary_target"] == "BCHE")

    print("\nguideline test cases")
    passed = 0
    for case in DEFAULT_TEST_CASES["cases"]:
        p = Patient(
            patient_id=case["id"],
            gene_calls=[GeneCall(**g) for g in case.get("gene_calls", [])],
            tumour_markers=[TumourMarker(**m)
                            for m in case.get("tumour_markers", [])],
        )
        rep = engine.evaluate(p)
        got = {m.rule_id for r in rep.recommendations for m in r.modifiers}
        if not (set(case.get("expect_rules", [])) - got) and \
           not (set(case.get("forbid_rules", [])) & got):
            passed += 1
        else:
            print(f"    failed: {case['id']}")
    total = len(DEFAULT_TEST_CASES["cases"])
    check(f"all {total} CPIC cases agree", passed == total)

    print()
    if failures:
        print(f"{len(failures)} FAILED: {', '.join(failures)}")
        return 1
    print("All checks passed. The Python half works; "
          "anything that fails later is data or environment.")
    return 0


# ==========================================================================
# DISPATCHER
# ==========================================================================

COMMANDS = {
    "init": "write the data files to disk, then edit them",
    "cohort": "F1 - build the patient cohort from 1000 Genomes VCFs",
    "pharmcat": "F2 - run PharmCAT over the cohort",
    "phenotype": "F3 - turn PharmCAT reports into patient records",
    "markers": "F4 - attach tumour markers",
    "graph": "F5 - build and query the Neo4j knowledge graph",
    "rules": "F6 - generate recommendations for a patient",
    "report": "F7 - the Streamlit report (use: streamlit run ovpgx.py -- report)",
    "validate": "F8 - run a validation stream",
    "selftest": "check the contract and engine with no external data",
}


def usage() -> None:
    print(__doc__.split("USAGE")[0].strip())
    print("\nCommands:\n")
    for name, desc in COMMANDS.items():
        print(f"  {name:<11}{desc}")
    print("\nEach command takes --help of its own, e.g.")
    print("  python ovpgx.py cohort --help")


def main() -> int:
    if len(sys.argv) < 2 or sys.argv[1] in ("-h", "--help", "help"):
        usage()
        return 0

    command = sys.argv[1]
    if command not in COMMANDS:
        print(f"Unknown command: {command}\n")
        usage()
        return 2

    # Each sub-main parses sys.argv[1:] with its own argparse, so drop the
    # command word and leave the rest untouched.
    sys.argv = [f"{sys.argv[0]} {command}"] + sys.argv[2:]

    if command == "init":
        cmd_init(force="--force" in sys.argv)
        return 0
    if command == "selftest":
        return cmd_selftest()
    if command == "cohort":
        main_cohort()
    elif command == "pharmcat":
        main_pharmcat()
    elif command == "phenotype":
        main_phenotype()
    elif command == "markers":
        main_markers()
    elif command == "graph":
        main_graph()
    elif command == "rules":
        main_rules()
    elif command == "validate":
        main_validate()
    elif command == "report":
        main_report()
    return 0


# Streamlit imports this file rather than running it as __main__, so the
# report command needs its own entry point.
if "streamlit" in sys.modules and len(sys.argv) > 1 and sys.argv[1] == "report":
    sys.argv = [sys.argv[0]] + sys.argv[2:]
    main_report()
elif __name__ == "__main__":
    sys.exit(main())
