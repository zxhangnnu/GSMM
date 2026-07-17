# HX-308 GPR reconstruction status

This directory records auditable, versioned summaries for converting annotation and reference-model evidence into HX-308 GPR decisions. Large row-level ledgers are written under `data/processed/hx308/gpr/` and are reproducible from scripts; they are not model assertions by themselves.

## iVS1191 KO-expanded template baseline

`scripts/map_ivs1191_gpr_candidates.py` reads the author-supplied iVS1191 SBML and gene-reannotation workbook, preserves each reference Boolean rule, and expands each T66 gene leaf to every non-excluded HX-308 gene sharing its KO. The expansion deliberately emits `UNRESOLVED[...]` for missing leaves and marks every row `candidate_only_not_an_accepted_hx_gpr`.

Current counts are recorded in `ivs1191_ko_candidate_mapping_summary.json`:

- 2,095 reference reactions and 1,191 reference genes;
- 1,034 reactions for which every template GPR leaf has at least one HX KO candidate;
- 261 partially mapped reactions, 335 with no mapped GPR leaf, and 465 reactions whose template has no GPR;
- 913 mapped template genes and 1,022 unique HX candidate genes;
- zero automatically accepted HX-308 GPRs.

These numbers are a high-recall starting point, not model coverage. Shared KO alone cannot resolve paralogs, subunit requirements, substrate specificity or compartment. Acceptance additionally requires direct sequence/domain support, localization/topology, reaction chemistry and gene-model integrity; lipid/PUFA candidates receive manual review.

Rebuild with:

```bash
.venv/modeling/bin/python scripts/map_ivs1191_gpr_candidates.py \
  --model data/external/hx308/reference_models/models/iVS1191.xml \
  --template-model-id iVS1191 \
  --gene-workbook data/external/hx308/reference_models/sources/ivs1191_biorxiv_2020-11-08/SuppInfo_Gene_reannotation.xlsx \
  --hx-ko-consensus data/processed/hx308/annotation/hx308_gene_ko_consensus.tsv \
  --lipid-priority config/hx308_lipid_priority_genes.tsv \
  --ledger data/processed/hx308/gpr/ivs1191_to_hx308_ko_candidate_ledger.tsv \
  --reaction-summary data/processed/hx308/gpr/ivs1191_to_hx308_reaction_gpr_candidates.tsv \
  --summary-json reports/hx308-gpr/ivs1191_ko_candidate_mapping_summary.json
```
