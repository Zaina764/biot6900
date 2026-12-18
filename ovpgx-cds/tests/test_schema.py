"""Tests for the patient JSON contract.

Run with:  pytest -q

These guard the interface between ZAI and YD. If one of these fails, YD's
half is about to receive something it cannot safely interpret.
"""

import json
import copy

import pytest

from src.schema import (
    SCHEMA_VERSION,
    GeneCall,
    Patient,
    SchemaError,
    TumourMarker,
    load_patient,
    validate_patient,
)

MOCK = "data/mock_patient.json"


def _valid_raw():
    with open(MOCK) as fh:
        return json.load(fh)


# -- the mock file itself ------------------------------------------------


def test_mock_patient_is_valid():
    validate_patient(_valid_raw())


def test_mock_round_trips():
    patient = load_patient(MOCK)
    assert patient.patient_id == "MOCK001"
    # The anchor: hormone receptor retained plus CYP2D6 poor metabolizer.
    assert patient.gene("CYP2D6").phenotype == "Poor Metabolizer"
    assert patient.marker("PGR").state == "Positive"


def test_mock_is_marked_synthetic():
    """The worked *3/*3 case is constructed. The record must say so."""
    patient = load_patient(MOCK)
    assert patient.synthetic_genotype is True


def test_mock_has_ancestry_label():
    """R3 depends on every patient carrying a super-population."""
    patient = load_patient(MOCK)
    assert patient.super_population in {"AFR", "AMR", "EAS", "EUR", "SAS"}


# -- validation rejects bad records --------------------------------------


def test_rejects_missing_patient_id():
    raw = _valid_raw()
    del raw["patient_id"]
    with pytest.raises(SchemaError, match="patient_id"):
        validate_patient(raw)


def test_rejects_version_mismatch():
    raw = _valid_raw()
    raw["schema_version"] = "0.9.0"
    with pytest.raises(SchemaError, match="schema_version"):
        validate_patient(raw)


def test_rejects_unknown_phenotype():
    """An unmapped phenotype string must never reach YD's rules engine."""
    raw = _valid_raw()
    raw["gene_calls"][0]["phenotype"] = "Sort Of Slow"
    with pytest.raises(SchemaError, match="not valid"):
        validate_patient(raw)


def test_rejects_metabolizer_phenotype_on_consequence_gene():
    """VKORC1 reports sensitivity, not a metabolizer class."""
    raw = _valid_raw()
    vkorc1 = next(g for g in raw["gene_calls"] if g["gene"] == "VKORC1")
    vkorc1["phenotype"] = "Poor Metabolizer"
    with pytest.raises(SchemaError):
        validate_patient(raw)


def test_rejects_duplicate_gene():
    raw = _valid_raw()
    raw["gene_calls"].append(copy.deepcopy(raw["gene_calls"][0]))
    with pytest.raises(SchemaError, match="duplicate"):
        validate_patient(raw)


def test_rejects_bad_super_population():
    raw = _valid_raw()
    raw["super_population"] = "EUROPE"
    with pytest.raises(SchemaError, match="super_population"):
        validate_patient(raw)


def test_rejects_bad_marker_state():
    raw = _valid_raw()
    raw["tumour_markers"][0]["state"] = "Maybe"
    with pytest.raises(SchemaError, match="state"):
        validate_patient(raw)


# -- phenotype normalisation ---------------------------------------------


def test_indeterminate_is_preserved_not_coerced():
    """The most important behaviour in the whole pipeline.

    An uncallable gene must stay Indeterminate. Silently promoting it to
    Normal Metabolizer would make the system confidently recommend a standard
    dose for a patient whose genotype is unknown.
    """
    from src.f3_phenotype import normalise_phenotype

    assert normalise_phenotype(None, "CYP2C9") == "Indeterminate"
    assert normalise_phenotype("", "CYP2C9") == "Indeterminate"
    assert normalise_phenotype("n/a", "CYP2C9") == "Indeterminate"
    assert normalise_phenotype("¯\\_(ツ)_/¯", "CYP2C9") == "Indeterminate"


@pytest.mark.parametrize(
    "raw,expected",
    [
        ("Poor Metabolizer", "Poor Metabolizer"),
        ("poor metabolizer", "Poor Metabolizer"),
        ("Ultrarapid Metabolizer", "Ultrarapid Metabolizer"),
        ("Ultra-rapid metabolizer", "Ultrarapid Metabolizer"),
        ("Rapid Metabolizer", "Rapid Metabolizer"),
        ("Intermediate Metabolizer", "Intermediate Metabolizer"),
        ("Extensive Metabolizer", "Normal Metabolizer"),
    ],
)
def test_phenotype_normalisation(raw, expected):
    from src.f3_phenotype import normalise_phenotype

    assert normalise_phenotype(raw, "CYP2C9") == expected


def test_ultrarapid_not_matched_as_rapid():
    """'ultrarapid' contains 'rapid'. Order of checks matters."""
    from src.f3_phenotype import normalise_phenotype

    assert normalise_phenotype("Ultrarapid Metabolizer", "CYP2D6") != (
        "Rapid Metabolizer"
    )


def test_consequence_genes_use_sensitivity_vocabulary():
    from src.f3_phenotype import normalise_phenotype

    assert normalise_phenotype(
        "Increased Sensitivity", "VKORC1"
    ) == "Increased Sensitivity"
    assert normalise_phenotype("Poor Metabolizer", "VKORC1") == "Indeterminate"


# -- absent genes --------------------------------------------------------


def test_absent_core_genes_become_indeterminate():
    """A gene PharmCAT never reported must not look like a normal result."""
    from src.f3_phenotype import fill_absent_genes

    calls = [
        GeneCall(
            gene="CYP2C9",
            diplotype="*1/*1",
            call_type="metabolizer",
            phenotype="Normal Metabolizer",
        )
    ]
    filled = fill_absent_genes(calls)
    genes = {c.gene: c for c in filled}

    assert "CYP2D6" in genes
    assert genes["CYP2D6"].phenotype == "Indeterminate"
    assert genes["CYP2C9"].phenotype == "Normal Metabolizer"


def test_bche_is_not_in_the_callable_panel():
    """BCHE is the secondary anchor but PharmCAT cannot call it.

    Adding it to CORE_PGX_GENES would emit an Indeterminate row for every
    patient and disguise a coverage gap as a failed call. The gap belongs in
    the limitations section, stated plainly.
    """
    from src.schema import CORE_PGX_GENES, UNCALLABLE_GENES

    assert "BCHE" not in CORE_PGX_GENES
    assert "BCHE" in UNCALLABLE_GENES


def test_anchor_markers_are_in_the_panel():
    from src.schema import CORE_TUMOUR_MARKERS

    for marker in ("PGR", "BCHE", "GREB1"):
        assert marker in CORE_TUMOUR_MARKERS


# -- construction --------------------------------------------------------


def test_minimal_patient_validates():
    patient = Patient(patient_id="T1", super_population="AFR")
    validate_patient(json.loads(patient.to_json()))


def test_schema_version_is_set_by_default():
    assert Patient(patient_id="T2").schema_version == SCHEMA_VERSION


def test_profile_builds_every_core_marker():
    """A profile must cover the whole panel, not a subset."""
    import random

    from src.f4_tumour_markers import profile_to_markers, sample_profile
    from src.schema import CORE_TUMOUR_MARKERS

    markers = profile_to_markers(sample_profile(random.Random(1)))
    assert {m.marker for m in markers} == set(CORE_TUMOUR_MARKERS)


def test_tumour_marker_unknown_differs_from_negative():
    """Not assayed and assayed-absent are different clinical situations."""
    unknown = TumourMarker(marker="FGFR2", state="Unknown")
    negative = TumourMarker(marker="FGFR2", state="Negative")
    assert unknown.state != negative.state
