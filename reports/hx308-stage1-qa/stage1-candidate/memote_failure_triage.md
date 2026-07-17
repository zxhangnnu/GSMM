# HX-308 Stage1 MEMOTE failure triage

## Verdict

The candidate has **135 failed rows across 41 unique tests**, versus 112 rows in iVS1191 (net +23). Of these, 110 rows are inherited, 25 are new at the row/parameter level, and 2 baseline rows are no longer reported failed. No failure is waived; tool defects and non-applicable namespace expectations are retained and labeled.

The 25 new rows comprise 8 biomass-default-production rows, 7 default-medium precursor rows, 9 direct-biomass rows caused by the infeasible-medium/pytest compatibility path, and 1 gene-annotation-presence row. The two apparently resolved rows are `test_gene_sbo_presence` and `test_gene_specific_sbo_presence`; these are **false passes from MEMOTE's inverted SBO assertion**, not genuine improvements.

The official MEMOTE score decreased from 0.901243475014 to 0.766997264909 (delta -0.134246210105). Only the scored components below changed:

| contribution to total | section | test | baseline test score | candidate test score |
| ---: | --- | --- | ---: | ---: |
| -0.041732699419 | consistency | `test_find_reactions_unbounded_flux_default_condition` | 0.751188589540 | 0.000000000000 |
| -0.037037037037 | annotation_sbo | `test_gene_sbo_presence` | 1.000000000000 | 0.000000000000 |
| -0.037037037037 | annotation_sbo | `test_gene_specific_sbo_presence` | 1.000000000000 | 0.000000000000 |
| -0.018518518519 | annotation_gene | `test_gene_product_annotation_presence` | 1.000000000000 | 0.000000000000 |
| +0.000077160344 | annotation_sbo | `test_metabolic_reaction_specific_sbo_presence` | 0.997220291869 | 0.999303621170 |
| +0.000001921562 | annotation_sbo | `test_transport_reaction_specific_sbo_presence` | 0.992771084337 | 0.992822966507 |

The large drop is therefore not a chemistry-score collapse. It is dominated by: (1) removal of template genes followed by creation of 202 HX genes without SBO or external annotation metadata; and (2) an intentionally empty default medium, which makes the objective infeasible. The official total does **not** score GPR coverage directly, although the unscored GPR tests correctly show that conservative template-GPR removal lowers provisional coverage.

## GPR completeness gap — do not call this complete Stage1

The current artifact is a **high-confidence scaffold-mapped core**, not the complete Stage1 model. Its 202 accepted genes and 471 accepted GPR reactions must be read against three different evidence spaces:

| comparison space | accepted core | comparison | fraction | interpretation |
| --- | ---: | ---: | ---: | --- |
| iVS declared genes | 202 | 1191 | 16.96% | unsupported T66 genes were intentionally removed |
| iVS reactions with GPR | 471 | 1630 | 28.90% | accepted HX GPRs only |
| candidate-model non-boundary reactions | 471 | 1863 | 25.28% | 1,392 still lack GPR |
| three-model unique HX candidate genes | 202 | 1452 | 13.91% | candidates still require reaction/Boolean/compartment adjudication |
| HX proteins | 202 | 9326 | 2.17% | search-space scale, not a target |
| HX genes in KO union | 202 | 5473 | 3.69% | many KOs are non-model, ambiguous, or not yet reaction-adjudicated |

Transport coverage is particularly incomplete: only 57/418 transport reactions have GPRs; 361 remain without one. The three-model ledger contains 22,655 candidate rows, 1,452 unique HX candidate genes, and candidates for 4,143 template-reaction instances. These are leads, not accepted rules.

A higher MEMOTE score after adding SBO metadata or a bounded default medium would be legitimate QA improvement, but it would not close this completeness gap. The GPR coverage and unresolved ledgers remain independent release gates.

## MEMOTE 0.17.0 interpretation hazards

- The installed SBO tests assert `missing_count == total_count`; therefore zero missing SBO terms is reported as a pytest failure, while the metric used for scoring still rewards coverage.
- `test_fast_growth_default` describes growth below 2.81 h-1 as expected, but asserts the opposite boolean.
- `test_find_medium_metabolites` raises `TypeError` because it divides by a list returned by the external-metabolite helper.
- With an infeasible objective, `test_direct_metabolites_in_biomass` attempts `pytest.skip` with a dict and is reported as `TypeError` rather than skipped.
- Several annotation-conformity rows fail because a namespace is absent, not because a present identifier is malformed. Bacterial/human-specific or obsolete gene namespaces and optional reaction/metabolite namespaces must not be fabricated.

These are classifications, not waivers. The raw HTML/JSON and every failed row remain part of the gate evidence.

## Priority order

1. **P0 — safe metadata and condition fixes:** add `SBO:0000243` plus evidence-backed annotations to all accepted HX genes; select one bounded measured-growth medium as the SBML default; rerun MEMOTE and the independent medium/task suite.
2. **P0/P1 — GPR completion without template leakage:** continue evidence-backed non-lipid, lipid, and transporter GPR curation. Never restore T66 rules merely to improve coverage.
3. **P1 — chemistry and feasibility:** repair six mass-balance findings, one charge-balance finding, reaction/SBO metadata, blocked biomass precursors, unbounded flux/cycles, and transporter energetics.
4. **P1 — HX biomass:** replace the provisional iVS hierarchical biomass with measured HX macromolecular/lipid composition and experimentally constrained GAM/NGAM. Do not add GAM to every helper reaction.
5. **P2/P3 — cross-references and tool limitations:** add exact Rhea/SEED/KEGG/chemical mappings, keep custom IDs stable, and run an independently corrected MEMOTE comparison; never manufacture optional namespace accessions.

## Unique-test catalogue

| priority | test | failed rows | inherited/new | category | safe fix | HX experiment | chemistry | tool/namespace |
| --- | --- | ---: | ---: | --- | --- | --- | --- | --- |
| P0 | `test_biomass_default_production` | 9 | 1/8 | medium_and_biomass | yes | no | no | no |
| P0 | `test_biomass_precursors_default_production` | 9 | 2/7 | medium_and_biomass | yes | no | conditional | no |
| P0 | `test_direct_metabolites_in_biomass` | 9 | 0/9 | tool_runtime_and_medium | yes | no | no | yes |
| P0 | `test_find_reactions_unbounded_flux_default_condition` | 1 | 1/0 | medium_and_thermodynamics | yes | no | yes | partial |
| P0 | `test_gene_product_annotation_presence` | 1 | 0/1 | gene_annotations | yes | no | no | no |
| P0 | `test_gene_protein_reaction_rule_presence` | 1 | 1/0 | gpr_coverage | no | conditional | yes | no |
| P1 | `test_biomass_consistency` | 8 | 8/0 | biomass | conditional | yes | yes | partial |
| P1 | `test_biomass_precursors_open_production` | 1 | 1/0 | biomass | no | yes | yes | partial |
| P1 | `test_blocked_reactions` | 1 | 1/0 | network_topology | no | conditional | yes | no |
| P1 | `test_essential_precursors_not_in_biomass` | 9 | 9/0 | biomass | no | yes | yes | partial |
| P1 | `test_find_stoichiometrically_balanced_cycles` | 1 | 1/0 | thermodynamic_consistency | no | conditional | yes | no |
| P1 | `test_gam_in_biomass` | 8 | 8/0 | biomass | no | yes | yes | partial |
| P1 | `test_metabolic_reaction_specific_sbo_presence` | 1 | 1/0 | sbo_metadata_and_tool_assertion | yes | no | no | yes |
| P1 | `test_metabolites_formula_presence` | 1 | 1/0 | metabolite_chemistry | no | yes | yes | partial |
| P1 | `test_reaction_charge_balance` | 1 | 1/0 | reaction_chemistry | conditional | no | yes | no |
| P1 | `test_reaction_mass_balance` | 1 | 1/0 | reaction_chemistry | conditional | no | yes | no |
| P1 | `test_transport_reaction_gpr_presence` | 1 | 1/0 | transport_gpr | no | conditional | yes | no |
| P1 | `test_transport_reaction_specific_sbo_presence` | 1 | 1/0 | sbo_metadata_and_tool_assertion | yes | no | no | yes |
| P2 | `test_absolute_extreme_coefficient_ratio` | 1 | 1/0 | matrix_conditioning | conditional | no | yes | no |
| P2 | `test_find_deadends` | 1 | 1/0 | network_topology | no | conditional | yes | no |
| P2 | `test_find_metabolites_not_consumed_with_open_bounds` | 1 | 1/0 | network_topology | no | conditional | yes | no |
| P2 | `test_find_metabolites_not_produced_with_open_bounds` | 1 | 1/0 | network_topology | no | conditional | yes | no |
| P2 | `test_find_orphans` | 1 | 1/0 | network_topology | no | conditional | yes | no |
| P2 | `test_find_reactions_with_identical_genes` | 1 | 1/0 | gpr_and_duplicates | no | no | yes | partial |
| P2 | `test_find_reactions_with_partially_identical_annotations` | 1 | 1/0 | reaction_annotations | no | no | yes | partial |
| P2 | `test_gene_product_annotation_overview` | 10 | 10/0 | gene_annotations | conditional | no | no | partial,yes |
| P2 | `test_metabolite_annotation_overview` | 11 | 11/0 | metabolite_annotations | conditional | no | yes | partial,yes |
| P2 | `test_reaction_annotation_overview` | 9 | 9/0 | reaction_annotations | conditional | no | yes | partial,yes |
| P3 | `test_demand_specific_sbo_presence` | 1 | 1/0 | tool_assertion | no | no | no | yes |
| P3 | `test_exchange_specific_sbo_presence` | 1 | 1/0 | tool_assertion | no | no | no | yes |
| P3 | `test_fast_growth_default` | 9 | 9/0 | tool_assertion | no | no | no | yes |
| P3 | `test_find_medium_metabolites` | 1 | 1/0 | tool_runtime | no | no | no | yes |
| P3 | `test_find_unique_metabolites` | 1 | 1/0 | identifier_convention | no | no | conditional | yes |
| P3 | `test_gene_product_annotation_wrong_ids` | 10 | 10/0 | gene_annotations | conditional | no | no | partial,yes |
| P3 | `test_metabolite_annotation_wrong_ids` | 2 | 2/0 | metabolite_annotations | conditional | no | no | yes |
| P3 | `test_metabolite_id_namespace_consistency` | 1 | 1/0 | identifier_convention | no | no | no | yes |
| P3 | `test_metabolite_sbo_presence` | 1 | 1/0 | tool_assertion | no | no | no | yes |
| P3 | `test_metabolite_specific_sbo_presence` | 1 | 1/0 | tool_assertion | no | no | no | yes |
| P3 | `test_reaction_annotation_wrong_ids` | 4 | 4/0 | reaction_annotations | conditional | no | yes | yes |
| P3 | `test_reaction_sbo_presence` | 1 | 1/0 | tool_assertion | no | no | no | yes |
| P3 | `test_sink_specific_sbo_presence` | 1 | 1/0 | tool_assertion | no | no | no | yes |

Machine-readable row-level classifications are in `memote_failure_triage.tsv`; full summaries and exact score attribution are in `memote_failure_triage.json`.
