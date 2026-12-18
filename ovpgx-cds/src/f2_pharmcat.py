"""
F2 :: star-allele calling with PharmCAT.

Runs the VCF Preprocessor and then the PharmCAT pipeline over every patient
VCF produced by F1, and collects the JSON reports.

The preprocessor matters more than it looks. It normalises variant
representation against pharmcat_positions.vcf, and it reports which positions
were absent from the input. That missing-positions report is result R6 - do
not discard it.

Two ways to run PharmCAT:

  Docker (recommended, no Java setup)
      docker pull pgkb/pharmcat:latest
      python -m src.f2_pharmcat --runner docker ...

  Local JAR (needs Java 17+)
      python -m src.f2_pharmcat --runner jar \\
          --pharmcat-jar tools/pharmcat.jar ...

Usage
-----
    python -m src.f2_pharmcat \\
        --cohort-dir work/cohort \\
        --out-dir work/pharmcat \\
        --runner docker
"""

from __future__ import annotations

import argparse
import json
import shutil
import subprocess
import sys
from pathlib import Path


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


def main() -> None:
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


if __name__ == "__main__":
    main()
