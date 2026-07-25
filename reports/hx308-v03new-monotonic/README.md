# iHX308 v0.3new monotonic evidence augmentation

## Outcome

`v0.3new` is the first post-v0.2 candidate that improves the final MEMOTE
score without deleting any curated-core reaction, metabolite, or gene and
without adding swap constraints.

The release-facing model is
`data/processed/hx308/v0.3new-monotonic/iHX308-GEM-v0.3new-simulation-qualified.xml`
(SHA-256 `875b3bfd…9b72b2`). It contains 3,016 reactions, 2,576 metabolites,
1,648 genes, and 2,117 gene-associated reactions. Its MEMOTE 0.17.0 score is
`0.913827205791`; all 17 frozen v0.2 metabolic tasks pass.

The separate evidence-review model contains 3,018 reactions, 2,577
metabolites, 1,649 genes, and 2,119 gene-associated reactions. Its two
unresolved additions remain zero-bound and are not part of the executable
claim.

## Paired result

| Model | Reactions | Metabolites | Genes | GPR reactions | MEMOTE | Consistency | Met annotation | Reaction annotation | Gene annotation | SBO |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| manual v0.2 | 3,015 | 2,576 | 1,648 | 2,116 | 0.913686685419 | 0.964687 | 0.673207 | 0.861489 | 0.333333 | 0.997358 |
| v0.2 balance-repaired | 3,015 | 2,576 | 1,648 | 2,116 | 0.913792499178 | 0.965134990166 | 0.673207227555 | 0.861488852036 | 0.333333333333 | 0.997189811081 |
| v0.3new simulation-qualified | 3,016 | 2,576 | 1,648 | 2,117 | **0.913827205791** | **0.965156794425** | **0.673533667420** | **0.861516357206** | 0.333333333333 | **0.997189833239** |
| v0.3new evidence review | 3,018 | 2,577 | 1,649 | 2,119 | not scored | not scored | not scored | not scored | not scored | not scored |

The v0.3new executable model retains zero MEMOTE mass-balance failures, zero
charge-balance failures, and a passing stoichiometric-consistency test. Its
default biomass objective is `0.566225245247`, unchanged to numerical
tolerance from the balanced core.

## What was admitted

Only one addition passed the complete manual gate:

- `RHEA:15841` / `KEGG:R00835`, D-glucose-6-phosphate dehydrogenase, was
  connected to the existing generic D-glucose-6-phosphate branch. The GPR was
  corrected from the old F00 rule `A5580 or A6492` to `A6492`: A6492 has
  cross-source K00036 and cytosolic support, whereas A5580's stronger evidence
  supports hexokinase K00844.

Two scientifically interesting additions are retained only in the
evidence-review view:

- `RHEA:15613`, possible precorrin-2 dehydrogenase, remains zero-bound because
  the proposed gene has function/localization conflicts.
- `RHEA:16637`, possible chitin synthase, remains zero-bound because the
  enzyme/domain evidence is not reconciled with the current 945-aa gene model
  and its missing expected membrane topology.

This split is deliberate: “evidence retained” and “simulation qualified” are
different claims.

## Annotation improvement

The build added public metabolite cross-references only when a source and
target had a unique shared public identifier plus the same compartment,
formula, and charge. Reaction cross-references are never propagated from an
identifier alone because exchange, transport, and internal reactions can share
database chemistry while representing different model operations.
Semicolon-packed invalid accession tokens were not propagated. This admitted
103 public cross-reference entries across 37 metabolites and no propagated
reaction entries.

The metabolite annotation section rose by `0.000326439864`; the admitted
RHEA:15841 reaction's own reviewed annotations raised the reaction annotation
section by `0.000027505170`. The gene annotation section remains
`0.333333333333`, because MEMOTE 0.17 scores target-gene accessions
such as UniProt, NCBI Protein, RefSeq, or KEGG Genes. HX308 has strong KO,
InterPro, eggNOG, homology, and localization evidence, but homolog accessions
cannot ethically be asserted as HX308's own deposited accessions.

## Formula diagnosis and revised method

The previous scalar formula had a real selection effect: relative to F00,
removing individual components changed executable reaction counts by -334
(D01), -76 (D02), -308 (D03), -285 (D05), +206 (D07), and -451 (D13).
D04, D08, and D11 were null in reaction count.

The formula nevertheless lacked independent accuracy validation, and the F00
implementation bypassed its own hard gate: all 19,840 candidate-universe rows
were `decision_status=deferred`, `simulation_eligible=false`, and
`rule_based_unvalidated`, yet 904 were selected into F00. It also flattened
some enzyme-complex and isoenzyme logic into biologically incorrect OR rules.
Therefore the formula was not useless; it was assigned too much authority and
was incompletely wired to the protocol.

The revised working method is **monotonic evidence-constrained augmentation**:

1. Freeze the accepted curated core outside the deletion search space.
2. Require `R_core ⊆ R_new`, `M_core ⊆ M_new`, and `G_core ⊆ G_new`.
3. Use quantitative evidence scores only to rank additions.
4. Admit an addition only when identity, chemistry, charge, direction,
   localization, GPR semantics, network safety, and manual biochemical review
   all pass.
5. Retain unresolved evidence in a separate, zero-bound review model.

This is a defensible methodological innovation candidate, not yet a
literature-priority or generalizability claim. A formal innovation claim
requires primary-literature positioning and independent-organism validation.

## Reproduction and audit

Build:

```bash
.venv/modeling/bin/python scripts/build_hx308_v03new_monotonic.py \
  --core-model data/processed/hx308/v0.2-balance-repaired/iHX308-GEM-v0.2-balance-repaired-simulation-ready.xml \
  --reference-model data/processed/hx308/stage1-comparison-v0.4new/models/HX308/F00_full_joint_method/simulation_qualified.xml
```

The local output directory contains the two SBML files, candidate-decision
ledger, cross-reference-addition ledger, build manifest, 17-task results, and
the single final MEMOTE snapshot. Model payloads and detailed entity ledgers
remain local processed artifacts under the project's licensing boundary.

Status: scientific branch candidate. Merge, release, and a novelty claim still
require the corresponding governance and scientific review gates.
