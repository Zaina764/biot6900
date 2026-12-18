"""
F4 :: tumour marker assignment.

Attaches BRCA1, BRCA2, HRD and FGFR2 status to each patient record.

Design note - why these are composites
--------------------------------------
TCGA germline variants are controlled-access (dbGaP), so we cannot pair a real
tumour with its real germline genotype. Instead we draw tumour marker profiles
at realistic TCGA-OV frequencies and attach them to 1000 Genomes germline
genotypes. Each patient is therefore a composite, and `synthetic_tumour` marks
it as such. Say so plainly in the report; do not imply one person.

The frequencies below are placeholders. Replace them with counts you compute
yourself from the TCGA-OV cBioPortal study, and cite your own numbers.

Usage
-----
    # realistic composite profiles
    python -m src.f4_tumour_markers --patients-dir out/patients --mode sample

    # from a real cBioPortal mutation export
    python -m src.f4_tumour_markers --patients-dir out/patients \\
        --mode table --mutations data/tcga_ov_mutations.tsv

    # the worked FGFR case for the demo
    python -m src.f4_tumour_markers --patients-dir out/patients \\
        --mode case --patient-id HG00096 --profile fgfr_altered
"""

from __future__ import annotations

import argparse
import csv
import json
import random
from pathlib import Path

from .schema import TumourMarker, load_patient, validate_patient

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


def main() -> None:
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


if __name__ == "__main__":
    main()
