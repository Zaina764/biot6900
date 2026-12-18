# The report — what to write in each section

8–10 pages. Your split is roughly 4–5 pages each, with the limitations
section written together.

The grading is 60% execution, 40% interpretation. Most people lose marks on
the 40%: they describe what they did instead of what it meant. Every section
below ends with the interpretive sentence that earns those marks.

---

## 1. Introduction and clinical background — ZAI, ~1 page

**Write:** Ovarian carcinoma is diagnosed late and treated with a near-uniform
first-line regimen, so personalisation mostly happens after relapse. Two kinds
of genetic information could change that, and they are handled by separate
systems: tumour markers decide *which* drug, germline pharmacogenes decide
*how much*. Nobody reads both together.

Then state the specific decision your system addresses, and say plainly that
the two genes are **functionally unrelated** — connected only through a drug.

**The sentence that earns the 40%:**
> PGR and CYP2D6 have no biological relationship. They are connected only by
> tamoxifen, which PGR status indicates and CYP2D6 activates. The clinical
> decision requires both, which is precisely why they sit in separate reports.

**Say where the target came from.** Three of our top fifteen genes — PGR,
GREB1 and MAOA — are oestrogen-regulated. The hormone axis was surfaced by
the integration, not chosen in advance. That provenance is worth a sentence:
it is the difference between a target you found and a target you looked up.

**Do not** write a general essay on precision medicine. Get to the decision
in the first paragraph.

---

## 2. Data and methods — ZAI, ~1.5 pages

**Write:** every source with a version and an access date. The PharmCAT
release number. The cohort seed. The number of patients and the
stratification. Say which chromosomes you took and why.

Then the honest paragraph that most reports omit:

> TCGA germline variants are controlled-access, so we could not pair a real
> tumour with its real germline genotype. Our patients are composites:
> tumour marker profiles drawn at TCGA-OV frequencies, attached to 1000
> Genomes germline genotypes. Each record is marked as such.

**The sentence that earns the 40%:**
> We constructed the CYP2C9 \*3/\*3 cases deliberately, because the genotype
> occurs in under 1% of people and would not appear by chance in a cohort of
> 200. A worked case built this way demonstrates the logic; it does not
> demonstrate prevalence.

---

## 3. Genotyping and validation — ZAI, ~1.5 pages

**Write:** the concordance result against GeT-RM, per gene and overall. The
number of samples compared. Every discordant call, with its cause.

Include the Indeterminate counts by gene. Expect CYP2D6 to be high.

**The sentence that earns the 40%:**
> CYP2D6 was indeterminate in N of 200 patients because the PharmCAT Named
> Allele Matcher cannot resolve structural variants or copy number from VCF
> alone. The system therefore cannot support the ondansetron recommendation
> for those patients, and says so explicitly rather than defaulting to normal
> function.

If you ran the degraded-input experiment, it goes here: the same patients at
full, array-like and depleted position coverage, and how the calls changed.

---

## 4. Knowledge graph and decision logic — YD, ~1.5 pages

**Write:** the schema (node labels, relationship types), the node and edge
counts, and the anchor query with its output.

Include the Cypher. One query, four lines, and the point lands:

```cypher
MATCH (target:Gene {symbol:'FGFR2'})-[:TARGET_OF]->(d:Drug)
      -[:METABOLIZED_BY]->(pgx:Gene)
RETURN target.symbol, d.name, pgx.symbol
```

Then explain the three evidence tiers and why they are never mixed.

**The sentence that earns the 40%:**
> No edge in the graph asserts that FGFR2 relates to CYP2C9. The connection
> is discovered by traversal, which is the argument for a graph over a lookup
> table: adding one drug creates new paths without editing any existing rule.

---

## 5. Recommendations and validation — YD, ~1.5 pages

**Write:** the agreement rate against CPIC test cases (should be 100% — say
so, and say that anything lower would be a bug rather than a finding). The
number of rules, by tier. The coverage spread across super-populations.

Give the worked anchor patient in full, as the system output.

**The sentence that earns the 40%:**
> A single CYP2D6 poor-metaboliser result changes the tamoxifen
> recommendation but not the rucaparib one, despite rucaparib's label naming
> CYP2D6 as its principal metabolising enzyme — population pharmacokinetic
> analysis found comparable clearance across CYP2D6 phenotypes. Same gene,
> same phenotype, opposite conclusions. A decision support system that cannot
> represent a negative finding will accumulate false positives as its rule
> set grows.

Also worth a paragraph: the same CYP2D6 ultrarapid result pushes tamoxifen
toward standard dosing and ondansetron toward a different agent. One
genotype, two drugs, two directions — the argument for genotyping a patient
once rather than per prescription.

If you ran the ancestry analysis, the spread number goes here with a figure.

---

## 6. Limitations — both, ~1 page

Write this together. It is the section most likely to be read closely.

Six limitations, in this order:

1. **ClinVar answers the wrong question for pharmacogenes.** Your CYP2C9
   work found \*2, \*3 and \*6 all labelled benign and scored as tolerated,
   despite reducing or destroying enzyme function. Only 8 labelled variants
   were available and calibration was impossible.
2. **Synthetic patients have real genotypes but no outcomes.** Nothing here
   demonstrates clinical benefit.
3. **CYP2D6 copy number is not callable** from VCF alone.
4. **The CPIC tamoxifen guideline was written for breast cancer.** Applying
   it to ovarian carcinoma extends it beyond its stated scope. Say so in the
   introduction, not only here.
5. **PGR is downregulated in our data**, so most patients fall on the branch
   where endocrine therapy is unlikely to help. Our anchor case is therefore
   the minority situation, constructed deliberately.
6. **BCHE cannot be genotyped by our pipeline.** It is in the knowledge base
   and the graph, but PharmCAT does not call it, so the rule can never fire.
   The architecture supports the gene; the panel does not reach it.
7. **Tumour expression is not germline genotype.** Our BCHE evidence is
   expression; the succinylcholine risk is germline. We do not conflate them,
   and neither should the report.
5. **Ancestry coverage is uneven**, because guideline evidence and allele
   definitions were built mainly on European cohorts.
6. **A rule-based system cannot generalise.** It knows only what you encoded,
   and cannot signal that it is out of its depth.

**The sentence that earns the 40%:**
> "Benign" and "no drug effect" are different claims. A variant interpretation
> pipeline built on disease pathogenicity will systematically discard the
> alleles that change dosing — which is the specific failure mode a
> pharmacogenomic decision support system exists to prevent.

---

## 7. Deployment considerations — YD, ~0.5 page

Four things a real deployment would need and yours does not have: EHR
integration, a defined scope of practice, provenance on every recommendation,
and version pinning so a past recommendation can be reproduced after a
guideline changes.

**The sentence that earns the 40%:**
> Our evidence-tier design addresses the third of these and only partially.
> A guideline updated tomorrow would silently change what our system
> recommends today, with no record of which version produced a given output.

---

## 8. Conclusion — both, ~0.5 page

Keep the claim narrow. Resist the urge to oversell.

> The system shows that a target identified through multi-omics evidence and
> a pharmacogene characterised through variant interpretation are connected by
> a real prescribing decision, and that this connection can be made computable
> and traceable end to end. It does not show clinical benefit, and was not
> designed to.

---

## Figures

Five is enough. Each must have a caption that states a finding, not a
description.

| Figure | Content | Caption states |
|---|---|---|
| 1 | System architecture | How the two input paths meet |
| 2 | Concordance by gene, bar chart | The concordance number and which gene failed |
| 3 | The graph, anchor path highlighted | That the path was traversed, not encoded |
| 4 | Screenshot of the worked anchor patient | What a clinician would see |
| 5 | Coverage by super-population | The size of the gap |

Bad caption: *"Figure 2. Concordance by gene."*
Good caption: *"Figure 2. Genotype concordance against GeT-RM consensus,
by gene (n=20 comparisons). CYP2D6 is excluded because structural variants
are not callable from VCF."*

---

## Three things that will cost you marks

**Describing instead of interpreting.** "We built a knowledge graph with 47
nodes" is execution. "The graph discovered a connection we never encoded" is
interpretation. You need both; only one is scarce.

**Hiding the failures.** The Indeterminate counts, the calibration failure,
the ancestry gap and the FGFR2 provenance question are your most interesting
content. A report with no negative results reads as one where nobody looked.

**Overclaiming.** Every sentence that implies clinical utility is a sentence
a reviewer will attack. Say "demonstrates the logic," not "could improve
outcomes."

---

## Presentation, 15 minutes

| Minutes | Who | Content |
|---|---|---|
| 0–2 | ZAI | The clinical problem, in one patient |
| 2–5 | ZAI | Data, pipeline, concordance result |
| 5–7 | ZAI | What could not be called, and why |
| 7–10 | YD | Graph, anchor query run live |
| 10–12 | YD | Live demo of the worked patient |
| 12–14 | YD | Validation, ancestry coverage |
| 14–15 | Both | Limitations, one sentence each |

Rehearse twice. Run the demo from a saved patient file, never from a live
pipeline run — a Neo4j connection failing in front of the room costs you more
than the demo gains.

**The question you will be asked:** "Is this clinically useful?"

The answer: "Not yet, and we can say exactly why — our patients are
synthetic, the erdafitinib evidence is modelled rather than observed, and
we cannot call CYP2D6 copy number. What it does show is that the connection
between target discovery and dosing is computable and traceable, which is a
prerequisite for clinical usefulness rather than a substitute for it."
