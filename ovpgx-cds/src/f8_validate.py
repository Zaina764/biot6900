"""
F8 :: the validation harness.

Two independent streams, so a failure tells you which half is at fault.

  Stream 1 (ZAI)  genotype accuracy  -> R1, concordance against GeT-RM
  Stream 2 (YD)   rule correctness   -> R2, agreement with CPIC test cases
  Stream 3 (both) cohort coverage    -> R3, by super-population

Usage
-----
    python -m src.f8_validate --stream 1 \\
        --patients-dir out/patients --truth data/getrm_truth.tsv
    python -m src.f8_validate --stream 2 --cases data/cpic_test_cases.json
    python -m src.f8_validate --stream 3 --patients-dir out/patients
"""

from __future__ import annotations

import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path

from .f6_rules import DEFAULT_KB, RulesEngine
from .schema import load_patient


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
    from .schema import GeneCall, Patient, TumourMarker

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


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--stream", type=int, choices=[1, 2, 3], required=True)
    ap.add_argument("--patients-dir", type=Path, default=Path("out/patients"))
    ap.add_argument("--truth", type=Path, default=None)
    ap.add_argument("--cases", type=Path, default=None)
    ap.add_argument("--kb", type=Path, default=DEFAULT_KB)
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


if __name__ == "__main__":
    main()
