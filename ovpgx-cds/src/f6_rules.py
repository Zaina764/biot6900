"""
F6 :: the recommendation engine.

Takes a patient record (ZAI's output) plus the knowledge base, and produces a
list of drug recommendations, each carrying an evidence tier and a source.

Two kinds of rule, combined:

  indication rules   tumour marker state  -> a drug is a candidate
  pgx rules          (gene, phenotype)    -> that drug needs a modifier

A drug can appear from an indication, from a supportive-care list, or both.
A pgx modifier only attaches to a drug that is already on the list - we do not
warn about drugs the patient will never receive.

Safety design
-------------
Rules with verified:false are withheld. The whole point of this system is that
recommendations are traceable, so emitting text nobody has checked against the
source would defeat it. Pass --allow-unverified during development only; the
output is stamped so the state is visible.

Usage
-----
    python -m src.f6_rules --patient out/patients/MOCK001.json
    python -m src.f6_rules --patients-dir out/patients --summary
"""

from __future__ import annotations

import argparse
import json
from dataclasses import dataclass, asdict, field
from pathlib import Path
from typing import Any

from .schema import Patient, load_patient

DEFAULT_KB = Path(__file__).resolve().parent.parent / "data" / "knowledge_base.json"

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
    def from_file(cls, path: Path | str = DEFAULT_KB, **kw) -> "RulesEngine":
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


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--patient", type=Path, default=None)
    ap.add_argument("--patients-dir", type=Path, default=None)
    ap.add_argument("--kb", type=Path, default=DEFAULT_KB)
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


if __name__ == "__main__":
    main()
