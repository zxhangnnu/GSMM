# iHX308 v0.2 reference-model freeze

Freeze date: `2026-07-17`. Registered sources: **15**; materialized models: **15**; eligible to enter per-entity screening: **13**; policy candidate-only artifacts: **1**; declared model-level blocks: **1**.

Raw model and support files are retained under ignored `data/external/` paths. The tracked registry records exact versions, commits, licenses, scopes, hashes and byte sizes. A separate registry freezes **5** code/data/support resources.

| Reference | Tier | Selected version | Availability | QA disposition | Entity screen | Filters | Photo exclusions |
| --- | ---: | --- | --- | --- | --- | --- | ---: |
| `iCY1170_DHA` | 1 | published_supplement | available | format_blocked | false | false | 0 |
| `iVS1191` | 1 | bioRxiv_2020_model_artifact | available_restricted_derivatives | entity_screen | true | true | 0 |
| `iCS1079` | 1 | bioRxiv_supplement | available_restricted_derivatives | entity_screen | true | true | 0 |
| `iYali4` | 2 | 4.1.2 | available | entity_screen | true | true | 0 |
| `iYali5` | 2 | v1.0.1 | available | entity_screen | true | true | 0 |
| `eciYali5` | 2 | v1.0.1 | available_mechanism_only | entity_screen | true | true | 0 |
| `iRhto1108C` | 2 | release2_ver2023-03-01 | available | entity_screen | true | true | 0 |
| `rhtoGEM` | 2 | v1.3.0 | available | entity_screen | true | true | 0 |
| `iRhto1120C` | 2 | rtRBA_commit_5e70ed1_C | available | entity_screen | true | true | 0 |
| `iRhto1120N` | 2 | rtRBA_commit_5e70ed1_N | available | entity_screen | true | true | 0 |
| `iNS934` | 2 | published_supplement | available_with_phototrophic_exclusions | entity_screen | true | true | 963 |
| `iSO1949` | 2 | 0.0.1_zenodo.10658527 | available_with_phototrophic_exclusions | entity_screen | true | true | 980 |
| `iLB1027_lipid` | 2 | published_PLOS_supplement | available_with_phototrophic_exclusions | entity_screen | true | true | 691 |
| `Yeast9` | 3 | v9.1.0 | available | entity_screen | true | true | 0 |
| `AlphaGEM_Rtoruloides` | 3 | structure_alignment_model_commit_c85832f | available_candidate_only | candidate_only | false | true | 0 |

## Interpretation gates

- `crosswalk_eligible=true` only allows a model to enter per-entity screening. It is not an entity pass, model merge, reaction activation, or independent evidence vote.
- Paper-linked MIT-licensed `iRhto1120C` and `iRhto1120N` JSON artifacts are both frozen and audited. They share one source family and cannot count as independent evidence.
- AlphaGEM code (GPL-3.0), Figshare v2 resources (CC-BY-4.0), and the author R. toruloides model repository (MIT) are frozen to exact versions. The model remains candidate-only because a single generative source family cannot activate or accept reactions.
- Every model entering the screen still has explicit chemistry, charge, identifier, construct, or scope filters in `reference_model_qc.tsv`; no model is labeled entity-clean by omission.
- `iNS934`, `iSO1949` and `iLB1027_lipid` contribute non-phototrophic lipid chemistry only. The normalized `reference_entity_exclusions.tsv` is the union of explicit phototrophic text matches and every reaction touching frozen source-local chloroplast/thylakoid compartments (963, 980 and 691 reactions respectively). Calvin-cycle directions and light-specific biomass or maintenance parameters remain non-transferable.
- `iYali5` and `eciYali5` share one source family. The ec model is mechanism-only; kcat and protein-pool parameters are explicitly forbidden from transfer.

## Rebuild

```bash
./.venv/modeling/bin/python scripts/freeze_hx308_v02_references.py
./.venv/modeling/bin/python scripts/freeze_hx308_v02_references.py --offline
```

Custom output directories must be subdirectories of the repository `reports/` tree so every manifest path remains portable and repository-relative.
