"""
F7 :: the clinician-facing report.

    streamlit run src/f7_report.py -- --patients-dir out/patients

Design rules, in priority order:

  1. Anything that changes management appears first.
  2. Every line carries a source. No source, no line.
  3. What the system could NOT determine is shown, not hidden. A clinician
     who does not know CYP2D6 was uncallable may read silence as safety.
  4. Evidence tiers are visually distinct. A simulation-based prediction must
     not look like a published guideline.

Keep this page simple. It is the piece most likely to expand and eat the
final week. One page, no styling pass, no interactivity beyond patient
selection.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import streamlit as st

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from src.f6_rules import DEFAULT_KB, PatientReport, RulesEngine  # noqa: E402
from src.schema import load_patient  # noqa: E402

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
    ap.add_argument("--kb", type=Path, default=DEFAULT_KB)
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


def main() -> None:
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


main()
