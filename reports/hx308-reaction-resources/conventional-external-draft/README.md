# HX-308 conventional three-model-external draft

This layer applies the high-recall Stage 1 convention used in standard GSMM reconstruction: a standard KO/EC/reliable-homology mapping is sufficient to retain a candidate, while evidence confidence and unresolved chemistry/GPR logic determine simulation status. The five-reaction strict external patch is retained as a curated subset, not used as an admission gate.

## Result

- Complete knowledgebase: 981 KEGG reactions and 759 HX-308 genes.
- ModelSEED-balanced input: all 482 retained; 469 occur in the standalone SBML patch and 13 exact chemistry duplicates are represented by existing union reactions.
- Rhea-only input: 48 of 236 reactions have a unique, balanced ChEBI-to-ModelSEED crosswalk and enter the SBML patch; 188 remain disabled knowledgebase reactions.
- Chemistry-unresolved input: all 263 remain in the reaction/GPR ledger with `simulation_active=false`.
- Standalone patch: 517 reactions, 925 metabolites, 366 GPR genes; 490 reactions active and 27 computable reactions disabled for incomplete complex logic or ambiguous identity.
- SBML Level 3 FBC round-trip: PASS; every patch reaction is mass/charge balanced.

Same-KO paralogs are joined by `OR`. Multiple KOs mapping to the same reaction are joined by `OR` only when their database definitions do not indicate a subunit/component relationship. If a complex marker is present, no `AND` is invented: the chemistry remains in SBML at zero bounds and the GPR is marked incomplete. Localization and InterPro can refine review status but are not admission gates.

Artifacts are in `data/processed/hx308/model/conventional_external_draft/`: `reaction_ledger.tsv`, `metabolite_ledger.tsv`, `gpr_ledger.tsv`, `rhea_crosswalk.tsv`, the standalone SBML patch, QA, provenance, summary and manifest.
