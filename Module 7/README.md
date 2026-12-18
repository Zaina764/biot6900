# BIOT 6900 · Module 7 · Knowledge graph for ovarian carcinoma

**Name:** Zaina [Last name]
**Disease:** Ovarian carcinoma (my Part I disease)

A Neo4j knowledge graph that joins my Module 2 multi-omics ranking and Module 3 druggability prior with curated phenotypes (HPO), pathways (Reactome), drugs (Open Targets) and a related disease (endometrial carcinoma). The notebook queries it, ranks candidate biomarkers (PageRank fused with my gene evidence) and finds communities.

Final graph: 29 nodes, 31 relationships (16 genes, 5 drugs, 4 phenotypes, 2 diseases, 2 pathways).

## Files

| File | What it is |
| --- | --- |
| `BIOT6900_Module7_Starter.ipynb` | Completed notebook, run top to bottom |
| `data/targets_ovarian.csv` | Module 2 ranked genes (RNA, protein, GWAS evidence) |
| `data/targets_ovarian_w3.csv` | Module 3 re-ranked genes (druggability prior `p_sm`) |
| `my_knowledge_graph.png` | Graph figure, coloured by node type |
| `nodes.csv`, `edges.csv` | Node and edge tables, with source and confidence on every edge |
| `biomarker_ranking.csv` | Fused biomarker ranking |
| `Module7_Report.pdf` | 3–4 page report |

## How to run

1. Create a free Neo4j AuraDB instance and download its credentials file.
2. Put the credentials file (`Neo4j-*.txt`) in this folder. It is listed in `.gitignore` and is not committed.
3. Open the notebook with the `biot6900` environment and run **Kernel → Restart & Run All**.

Packages: `neo4j networkx matplotlib pandas requests scipy`.

## What didn't work / notes

- NetworkX's PageRank needs `scipy`, which the starter's install cell did not include. I added it.
- The Neo4j instance kept nodes from earlier test runs, so the database count was higher than the graph's. I reset it with `MATCH (n) DETACH DELETE n` before the final run.
- Module 2 stores GWAS evidence as −log10 p and has no druggability column, so the loader converts the GWAS value and merges `p_sm` from my Module 3 file.
- FGFR2's GWAS p (about 10⁻²⁵⁴) most likely comes from breast cancer associations rather than ovarian cancer. This is discussed in the report as the main limitation.
- [Variant layer: describe whether the Module 5 variants were added, or why not.]
