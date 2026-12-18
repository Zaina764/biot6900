"""
F1 :: build the patient cohort.

Takes 1000 Genomes Phase 3 (GRCh38) VCFs, trims them to the positions PharmCAT
cares about, and splits them into one VCF per patient.

Why trim first: the full chromosome VCFs are tens of gigabytes. The positions
PharmCAT needs number in the low thousands. Trimming before splitting turns an
overnight job into a coffee-break job.

Requires bcftools and bgzip on PATH. On Windows, run this under WSL.

Usage
-----
    python -m src.f1_cohort \\
        --positions reference/pharmcat_positions.vcf \\
        --source-vcfs raw/ALL.chr*.vcf.gz \\
        --panel reference/integrated_call_samples_v3.20130502.ALL.panel \\
        --out-dir work/cohort \\
        --n-samples 200
"""

from __future__ import annotations

import argparse
import csv
import json
import random
import shutil
import subprocess
import sys
from pathlib import Path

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


def main() -> None:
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


if __name__ == "__main__":
    main()
