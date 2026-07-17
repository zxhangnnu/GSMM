# Expanded B-supported HX-308 GPR layer

The strict layer remains unchanged at **43 reactions**. The expanded layer adds **314 reactions**, for **357 accepted reaction GPRs** and **197 unique HX-308 genes**. No lipid reaction was automatically accepted.

## Interpretation

iVS1191 is the primary reaction chemistry and Boolean template. Each T66 leaf is evaluated independently. A selected HX gene requires the T66-leaf KO path plus either a unique high-coverage Aurli1 RBH converging through both the iCS1079 and iCY1170_DHA members of the same reaction cluster, or a unique KOfam/eggNOG/full-Swiss-Prot convergence. Shared KO paralogs are never all converted into an inferred OR.

Rules are parsed as a Boolean AST and expanded to true DNF. Every AND leaf must pass. For original OR or mixed rules, complete branches are retained and missing branches remain explicitly unresolved in `boolean_branch_audit.tsv`. This preserves supported isoenzymes without pretending that an incomplete complex is functional.

Non-cytosolic reactions require positive localization/topology evidence. eggNOG disjoint conflicts, Swiss-Prot partial/fusion evidence, giant/chunked proteins, known gene-model risks and ambiguous candidate sets are downgraded. PUFA/FAS/ELO/DES/TAG/phospholipid/lipolysis/beta-oxidation remain manual. Future InterPro results can corroborate or trigger a conflict, but cannot independently expand acceptance.

## Draft build

`iHX308_GEM_v0_1_expanded_B_draft` build validation: **PASS_current_inputs**. Model SHA-256: `54e2d7d895a902fadaed594882ac713717a699195af8b944d815b32bef8a23ba`. It contains the unchanged iVS1191 chemistry scaffold with all T66 GPRs removed before the expanded HX rules were installed. Biomass remains the explicit provisional iVS-derived, non-HX-measured draft objective; nutrient uptake remains closed by default.

## Outputs

- `config/hx308_stage1_expanded_gpr_decisions.tsv`: strict carry-forward plus expanded decisions;
- `incremental_decisions.tsv`: expanded additions only;
- `leaf_evidence.tsv`: every evaluated leaf/candidate and failed gates;
- `boolean_branch_audit.tsv`: complete and unresolved DNF branches;
- `reaction_gate_audit.tsv`: one row per iVS1191 reaction;
- `summary.json`: frozen policies, counts, input hashes and build validation;
- `independent_sbml_roundtrip.json`: independent structural QA.

`accepted` is eligibility for this expanded research draft, not release acceptance. Owner decision, independent review, MEMOTE failures and HX-specific metabolic tasks remain separate gates.
