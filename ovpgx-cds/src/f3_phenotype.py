"""
F3 :: phenotype assignment and patient record assembly.

Parses PharmCAT's JSON reports into the patient contract defined in schema.py.
This is the file YD depends on, so it is the one to keep stable.

IMPORTANT - VERIFY BEFORE TRUSTING
----------------------------------
PharmCAT's report JSON layout has changed between releases. `extract_gene_calls`
below is written defensively against several known shapes, but you MUST check
it against a real report from the version you install:

    python -m src.f3_phenotype --inspect work/pharmcat/HG00096/*.json

That prints the top-level structure so you can confirm the key paths. Do this
on day one. A silently wrong parse here produces confident wrong phenotypes,
which is the worst failure mode this system has.

Usage
-----
    python -m src.f3_phenotype \\
        --pharmcat-dir work/pharmcat \\
        --manifest work/cohort/cohort_manifest.json \\
        --out-dir out/patients
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

from .schema import (
    CONSEQUENCES,
    CORE_PGX_GENES,
    PHENOTYPES,
    GeneCall,
    Patient,
    validate_patient,
)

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


def main() -> None:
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


if __name__ == "__main__":
    main()
