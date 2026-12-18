"""
OvPGx-CDS :: the patient JSON contract.

This is the single interface between ZAI's half (F1-F4) and YD's half (F5-F8).
ZAI produces files that satisfy `validate_patient`. YD consumes them and never
needs to know how they were made.

Freeze this early. Changing it mid-build costs both of you a day.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field, asdict
from typing import Any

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
