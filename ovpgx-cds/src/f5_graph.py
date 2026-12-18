"""
F5 :: the knowledge graph.

Loads genes, drugs, guidelines and evidence tiers into Neo4j, and provides the
query that demonstrates the anchor path.

Why a graph rather than a table
-------------------------------
A lookup table would need one row per (marker, gene, drug) combination. The
graph stores each edge once and lets you walk paths that were never explicitly
written down. The anchor path is the demonstration:

    (Gene FGFR2)-[:TARGET_OF]->(Drug erdafitinib)-[:METABOLIZED_BY]->(Gene CYP2C9)

Nobody encoded "FGFR2 relates to CYP2C9". The system finds it by traversal.
Add a drug and new connections appear for free.

Usage
-----
    # start Neo4j first:
    #   docker run -d --name neo4j -p 7474:7474 -p 7687:7687 \
    #       -e NEO4J_AUTH=neo4j/ovpgx2026 neo4j:5

    python -m src.f5_graph --build
    python -m src.f5_graph --anchor-path
    python -m src.f5_graph --stats
"""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
from typing import Any

try:
    from neo4j import GraphDatabase
except ImportError:  # pragma: no cover
    GraphDatabase = None

DEFAULT_KB = Path(__file__).resolve().parent.parent / "data" / "knowledge_base.json"

URI = os.environ.get("NEO4J_URI", "bolt://localhost:7687")
USER = os.environ.get("NEO4J_USER", "neo4j")
PASSWORD = os.environ.get("NEO4J_PASSWORD", "ovpgx2026")


# --------------------------------------------------------------------------
# Schema
# --------------------------------------------------------------------------

CONSTRAINTS = [
    "CREATE CONSTRAINT gene_symbol IF NOT EXISTS "
    "FOR (g:Gene) REQUIRE g.symbol IS UNIQUE",
    "CREATE CONSTRAINT drug_name IF NOT EXISTS "
    "FOR (d:Drug) REQUIRE d.name IS UNIQUE",
    "CREATE CONSTRAINT guideline_id IF NOT EXISTS "
    "FOR (g:Guideline) REQUIRE g.rule_id IS UNIQUE",
    "CREATE CONSTRAINT marker_name IF NOT EXISTS "
    "FOR (m:Marker) REQUIRE m.name IS UNIQUE",
]


class GraphBuilder:
    def __init__(self, uri: str = URI, auth: tuple[str, str] | None = None):
        if GraphDatabase is None:
            raise RuntimeError(
                "neo4j driver not installed. pip install neo4j"
            )
        self.driver = GraphDatabase.driver(
            uri, auth=auth or (USER, PASSWORD)
        )

    def close(self) -> None:
        self.driver.close()

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()

    # -- building -------------------------------------------------------

    def wipe(self) -> None:
        """Clear the graph. Build is idempotent; this makes it repeatable."""
        with self.driver.session() as s:
            s.run("MATCH (n) DETACH DELETE n")

    def apply_constraints(self) -> None:
        with self.driver.session() as s:
            for stmt in CONSTRAINTS:
                s.run(stmt)

    def load_kb(self, kb: dict[str, Any]) -> dict[str, int]:
        """Load the knowledge base into the graph. Returns node counts."""
        with self.driver.session() as s:
            # Tier nodes first, so everything can point at them.
            for tier, label in kb.get("tiers", {}).items():
                s.run(
                    "MERGE (t:EvidenceLevel {tier: $tier}) "
                    "SET t.description = $label",
                    tier=int(tier),
                    label=label,
                )

            # Indications: Marker -[:INDICATES]-> Drug, and the
            # Gene -[:TARGET_OF]-> Drug edge that the anchor path needs.
            for rule in kb.get("indications", []):
                s.run(
                    """
                    MERGE (m:Marker {name: $marker})
                    MERGE (d:Drug {name: $drug})
                      SET d.drug_class = $drug_class
                    MERGE (g:Gene {symbol: $marker})
                      SET g.is_target = true
                    MERGE (t:EvidenceLevel {tier: $tier})
                    MERGE (gl:Guideline {rule_id: $rule_id})
                      SET gl.action = $action,
                          gl.source = $source,
                          gl.verified = $verified
                    MERGE (m)-[r:INDICATES {state: $state}]->(d)
                      SET r.rule_id = $rule_id
                    MERGE (g)-[:TARGET_OF]->(d)
                    MERGE (gl)-[:HAS_EVIDENCE]->(t)
                    MERGE (gl)-[:APPLIES_TO]->(d)
                    """,
                    marker=rule["marker"],
                    drug=rule["drug"],
                    drug_class=rule.get("drug_class"),
                    state=rule["state"],
                    tier=rule["tier"],
                    rule_id=rule["id"],
                    action=rule["action"],
                    source=rule["source"],
                    verified=bool(rule.get("verified")),
                )

            # PGx rules: Drug -[:METABOLIZED_BY]-> Gene, plus the
            # phenotype-specific guideline edge.
            for rule in kb.get("pgx_rules", []):
                s.run(
                    """
                    MERGE (d:Drug {name: $drug})
                    MERGE (g:Gene {symbol: $gene})
                      SET g.is_pharmacogene = true
                    MERGE (t:EvidenceLevel {tier: $tier})
                    MERGE (gl:Guideline {rule_id: $rule_id})
                      SET gl.action = $action,
                          gl.source = $source,
                          gl.severity = $severity,
                          gl.phenotypes = $phenotypes,
                          gl.verified = $verified
                    MERGE (d)-[:METABOLIZED_BY]->(g)
                    MERGE (gl)-[:HAS_EVIDENCE]->(t)
                    MERGE (gl)-[:APPLIES_TO]->(d)
                    MERGE (gl)-[:DEPENDS_ON]->(g)
                    """,
                    drug=rule["drug"],
                    gene=rule["gene"],
                    tier=rule["tier"],
                    rule_id=rule["id"],
                    action=rule["action"],
                    source=rule["source"],
                    severity=rule.get("severity", "note"),
                    phenotypes=rule["phenotypes"],
                    verified=bool(rule.get("verified")),
                )

        return self.stats()

    # -- querying -------------------------------------------------------

    def stats(self) -> dict[str, int]:
        """Node and edge counts. This is deliverable R4."""
        out: dict[str, int] = {}
        with self.driver.session() as s:
            for label in ["Gene", "Drug", "Guideline", "Marker",
                          "EvidenceLevel"]:
                rec = s.run(
                    f"MATCH (n:{label}) RETURN count(n) AS c"
                ).single()
                out[label] = rec["c"] if rec else 0
            rec = s.run(
                "MATCH ()-[r]->() RETURN count(r) AS c"
            ).single()
            out["relationships"] = rec["c"] if rec else 0
        return out

    def anchor_path(self, target: str = "FGFR2") -> list[dict[str, Any]]:
        """The query the whole project exists to demonstrate.

        Walks target gene -> drug -> pharmacogene. Nothing in the data says
        these two genes are connected; the path is discovered.
        """
        query = """
        MATCH (target:Gene {symbol: $target})-[:TARGET_OF]->(d:Drug)
              -[:METABOLIZED_BY]->(pgx:Gene)
        OPTIONAL MATCH (gl:Guideline)-[:APPLIES_TO]->(d)
        WHERE (gl)-[:DEPENDS_ON]->(pgx)
        OPTIONAL MATCH (gl)-[:HAS_EVIDENCE]->(t:EvidenceLevel)
        RETURN target.symbol AS target,
               d.name        AS drug,
               pgx.symbol    AS pharmacogene,
               gl.action     AS action,
               t.tier        AS tier,
               gl.verified   AS verified
        ORDER BY tier, drug
        """
        with self.driver.session() as s:
            return [dict(r) for r in s.run(query, target=target)]

    def drugs_for_gene(self, gene: str) -> list[dict[str, Any]]:
        """Every drug touched by one gene, either as target or as metaboliser.

        Useful for the demo: it shows one germline gene reaching several
        drugs, which is the argument for genotyping once rather than per-drug.
        """
        query = """
        MATCH (g:Gene {symbol: $gene})
        OPTIONAL MATCH (g)-[:TARGET_OF]->(targeted:Drug)
        OPTIONAL MATCH (metabolised:Drug)-[:METABOLIZED_BY]->(g)
        RETURN collect(DISTINCT targeted.name)    AS as_target,
               collect(DISTINCT metabolised.name) AS as_pharmacogene
        """
        with self.driver.session() as s:
            return [dict(r) for r in s.run(query, gene=gene)]


# --------------------------------------------------------------------------
# CLI
# --------------------------------------------------------------------------


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--kb", type=Path, default=DEFAULT_KB)
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--wipe", action="store_true",
                    help="clear the graph before building")
    ap.add_argument("--stats", action="store_true")
    ap.add_argument("--anchor-path", action="store_true")
    ap.add_argument("--gene", default=None,
                    help="show every drug touched by this gene")
    ap.add_argument("--target", default=None,
                    help="override the anchor target (default from the KB)")
    args = ap.parse_args()

    kb = json.loads(args.kb.read_text())
    target = args.target or kb.get("anchor_target", "FGFR2")

    with GraphBuilder() as gb:
        if args.wipe:
            gb.wipe()
            print("graph cleared")

        if args.build:
            gb.apply_constraints()
            counts = gb.load_kb(kb)
            print("built:")
            for k, v in counts.items():
                print(f"  {k:<16}{v}")

        if args.stats:
            print(json.dumps(gb.stats(), indent=2))

        if args.anchor_path:
            rows = gb.anchor_path(target)
            if not rows:
                print(f"No path found from {target}.")
                print("Either the KB has no indication for this target, or")
                print("no drug for it has a METABOLIZED_BY edge.")
            for r in rows:
                flag = "" if r.get("verified") else "  [UNVERIFIED]"
                print(f"{r['target']} -> {r['drug']} -> {r['pharmacogene']}"
                      f"  (tier {r['tier']}){flag}")
                if r.get("action"):
                    print(f"    {r['action']}")

        if args.gene:
            for r in gb.drugs_for_gene(args.gene):
                print(f"{args.gene} as target of: {r['as_target']}")
                print(f"{args.gene} metabolises:   {r['as_pharmacogene']}")


if __name__ == "__main__":
    main()
