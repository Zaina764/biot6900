"""Tests for the recommendation engine (YD's half).

Run:  pytest -q

These enforce the safety properties of the engine. A failure here means the
system could emit a wrong or unsourced recommendation.
"""

import json
from pathlib import Path

import pytest

from src.f6_rules import DEFAULT_KB, RulesEngine
from src.schema import GeneCall, Patient, TumourMarker


def patient(genes=None, markers=None, **kw):
    return Patient(
        patient_id=kw.pop("pid", "T"),
        gene_calls=[GeneCall(**g) for g in (genes or [])],
        tumour_markers=[TumourMarker(**m) for m in (markers or [])],
        **kw,
    )


PM_2C9 = {"gene": "CYP2C9", "diplotype": "*3/*3",
          "call_type": "metabolizer", "phenotype": "Poor Metabolizer"}
NM_2C9 = {"gene": "CYP2C9", "diplotype": "*1/*1",
          "call_type": "metabolizer", "phenotype": "Normal Metabolizer"}
INDET_2C9 = {"gene": "CYP2C9", "diplotype": "Unknown/Unknown",
             "call_type": "metabolizer", "phenotype": "Indeterminate"}


@pytest.fixture
def engine():
    return RulesEngine.from_file(DEFAULT_KB, allow_unverified=True)


@pytest.fixture
def strict_engine():
    return RulesEngine.from_file(DEFAULT_KB, allow_unverified=False)


# -- the verification gate -----------------------------------------------

def test_unverified_rules_are_withheld_by_default(strict_engine):
    """The core safety property: no unchecked text reaches a clinician."""
    r = strict_engine.evaluate(
        patient(genes=[PM_2C9], markers=[{"marker": "FGFR2", "state": "Positive"}])
    )
    all_modifiers = [m for rec in r.recommendations for m in rec.modifiers]
    assert all_modifiers == []
    assert any("withheld" in w for w in r.warnings)


def test_dev_mode_is_stamped(engine):
    r = engine.evaluate(patient(genes=[PM_2C9]))
    assert any("DEVELOPMENT MODE" in w for w in r.warnings)


# -- the anchor case -----------------------------------------------------

def test_anchor_case_fires_both_halves(engine):
    """FGFR2-positive tumour + CYP2C9 PM. The project in one test."""
    r = engine.evaluate(patient(
        genes=[PM_2C9],
        markers=[{"marker": "FGFR2", "state": "Positive"}],
    ))
    erda = next(x for x in r.recommendations if x.drug == "erdafitinib")
    assert erda.origin == "indication"
    assert any(m.gene == "CYP2C9" for m in erda.modifiers)
    assert erda.severity == "caution"


def test_no_drug_no_modifier(engine):
    """Do not warn about a drug the patient will never receive."""
    r = engine.evaluate(patient(
        genes=[PM_2C9],
        markers=[{"marker": "FGFR2", "state": "Negative"}],
    ))
    assert not any(x.drug == "erdafitinib" for x in r.recommendations)


# -- indeterminate handling ----------------------------------------------

def test_indeterminate_fires_no_rule(engine):
    r = engine.evaluate(patient(genes=[INDET_2C9]))
    warf = next(x for x in r.recommendations if x.drug == "warfarin")
    assert warf.modifiers == []


def test_indeterminate_is_surfaced_not_hidden(engine):
    """Silence must not read as safety."""
    r = engine.evaluate(patient(genes=[INDET_2C9]))
    assert "CYP2C9" in r.indeterminate_genes
    assert any("could not be called" in w for w in r.warnings)


def test_normal_metabolizer_fires_nothing(engine):
    r = engine.evaluate(patient(genes=[NM_2C9]))
    assert all(x.modifiers == [] for x in r.recommendations)


# -- provenance ----------------------------------------------------------

def test_every_recommendation_has_a_source(engine):
    r = engine.evaluate(patient(
        genes=[PM_2C9],
        markers=[{"marker": "FGFR2", "state": "Positive"}],
    ))
    for rec in r.recommendations:
        assert rec.source
        for m in rec.modifiers:
            assert m.source
            assert m.tier in (1, 2, 3)


def test_tiers_are_not_mixed_silently(engine):
    """A Tier 2 prediction must declare its tier, not inherit Tier 1."""
    r = engine.evaluate(patient(
        genes=[PM_2C9],
        markers=[{"marker": "FGFR2", "state": "Positive"}],
    ))
    erda = next(x for x in r.recommendations if x.drug == "erdafitinib")
    assert erda.tier == 2
    assert all(m.tier == 2 for m in erda.modifiers if m.gene == "CYP2C9")


# -- ordering ------------------------------------------------------------

def test_caution_sorts_before_no_action(engine):
    r = engine.evaluate(patient(
        genes=[PM_2C9],
        markers=[{"marker": "FGFR2", "state": "Positive"}],
    ))
    severities = [x.severity for x in r.recommendations]
    assert severities == sorted(
        severities, key=lambda s: {"caution": 0, "note": 1, "none": 2}[s]
    )


# -- the negative control ------------------------------------------------

def test_rucaparib_rule_exists_and_says_no_change(engine):
    """The point of the negative control is that it is represented at all."""
    r = engine.evaluate(patient(
        genes=[{"gene": "CYP2D6", "diplotype": "*4/*4",
                "call_type": "metabolizer", "phenotype": "Poor Metabolizer"}],
        markers=[{"marker": "BRCA1", "state": "Positive"}],
    ))
    ruca = next(x for x in r.recommendations if x.drug == "rucaparib")
    mod = next(m for m in ruca.modifiers if m.gene == "CYP2D6")
    assert mod.severity == "none"
    assert mod.tier == 3


def test_duplicate_drug_appears_once(engine):
    """BRCA1 and BRCA2 both point at olaparib. Show it once."""
    r = engine.evaluate(patient(markers=[
        {"marker": "BRCA1", "state": "Positive"},
        {"marker": "BRCA2", "state": "Positive"},
    ]))
    names = [x.drug for x in r.recommendations]
    assert len(names) == len(set(names))


# -- knowledge base integrity --------------------------------------------

def test_kb_rule_ids_are_unique():
    kb = json.loads(Path(DEFAULT_KB).read_text())
    ids = [r["id"] for r in kb["indications"]] + \
          [r["id"] for r in kb["pgx_rules"]]
    assert len(ids) == len(set(ids))


def test_every_kb_rule_has_tier_and_source():
    kb = json.loads(Path(DEFAULT_KB).read_text())
    for rule in kb["indications"] + kb["pgx_rules"]:
        assert rule.get("tier") in (1, 2, 3), rule["id"]
        assert rule.get("source"), rule["id"]
