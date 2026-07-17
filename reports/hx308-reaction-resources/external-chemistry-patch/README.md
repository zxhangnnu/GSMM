# HX-308 three-model-external chemistry patch

> Standalone evidence patch only: no gap-filling and no merge into the high-confidence core or lipid model. Owner review is required before integration.

## Outcome

- Outside-template KEGG inputs: 981.
- Accepted patch reactions: 5; genes: 5; metabolites: 23.
- ModelSEED exact-chemistry acceptances: 3; Rhea/ChEBI crosswalk acceptances: 2.
- ec-ready: 3; ec-not-ready due partial/fusion risk: 2.
- SBML Level 3 FBC round-trip: PASS.

## Accepted patch

| KEGG | Patch reaction | GPR | Chemistry | Compartment | Direction ready | ec-ready |
| --- | --- | --- | --- | --- | --- | --- |
| R01361 | HXEXT_R01361_c | A0533 | ModelSEED_v1.1.2_KEGG_exact_alias | c | true | true |
| R02144 | HXEXT_R02144_c | A2028 | ModelSEED_v1.1.2_KEGG_exact_alias | c | true | true |
| R02911 | HXEXT_R02911_c | A4890 | ModelSEED_v1.1.2_KEGG_exact_alias | c | true | false |
| R08678 | HXEXT_R08678_m | A2091 | Rhea_141_master_ChEBI_to_ModelSEED_unique_crosswalk | m | false | true |
| R12017 | HXEXT_R12017_c | A7548 | Rhea_141_master_ChEBI_to_ModelSEED_unique_crosswalk | c | false | false |

## Scientific gates

Acceptance required balanced non-generic chemistry, no exact union duplicate, one KO, one global KEGG reaction for that KO, cross-source KO support, InterPro catalytic support, no KO/topology conflict and one supported compartment. InterPro subunits without a complete complex GPR were rejected. No connectivity or growth objective was used.

## Rhea-only resolution

Among 244 Rhea master rows, 48 had unique ChEBI-to-ModelSEED crosswalks and passed rebalancing; 196 remained C. Rhea master equations are treated as direction-neutral, so their physiological directions remain pending.

## Published directory

/data/p232701007/projectsAgents/research/GSMM/data/processed/hx308/model/external_chemistry_patch

The directory contains candidate adjudication, Rhea crosswalk, reaction/metabolite/GPR patch tables, standalone SBML, QA, provenance and a verified manifest. ModelSEED v1.1.2 and Rhea release 141 source hashes are frozen in build_provenance.json.
