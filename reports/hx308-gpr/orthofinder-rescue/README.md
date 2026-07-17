# OrthoFinder GPR rescue

OrthoFinder 3.1.5 was deployed and run locally against the complete HX-308 proteome (9,326 proteins) and the official Aurli1 protein catalog (14,859 proteins). The analysis is used for pairwise orthogroup/paralog rescue only; a two-proteome run is not used to claim a robust species phylogeny.

## Quantified increment

- Baseline high-recall draft: 1,644 HX-308 genes and 2,347 reaction clusters with a draft GPR.
- OrthoFinder-extended draft: 1,657 genes and 2,349 covered reaction clusters.
- Increment: 13 genes and 2 newly covered reaction clusters.
- Broader effect: 175 template reaction records in 113 clusters receive added draft isoenzyme candidates.
- Evidence ledger: 1,986 rows, of which 1,422 meet the small-family single/OR integration rule and 177 are complex-leaf evidence only.
- The 114 manually curated lipid rules are byte-for-byte unchanged by this integration.

All additions remain confidence 2 and `curated_flag=false`. Exact substrate, compartment, protein-complex membership and paralog subfunctionalization must be reviewed before curated-model admission.

## Reproduction

The installed source is OrthoFinder tag 3.1.5, commit `0b19747bd6f4e8f7a35d0d7ef6454eeca9bf159d`. Its repository `LICENSE` is GPL-3.0, although upstream `pyproject.toml` reports LGPL-3.0-only; both facts are recorded rather than silently choosing one.

```bash
python scripts/run_hx308_orthofinder.py --run
.venv/modeling/bin/python scripts/integrate_hx308_orthofinder_gprs.py
.venv/modeling/bin/pytest -q tests/test_orthofinder_gpr_rescue.py
```

The run manifest contains input SHA-256 values and the exact command. The integration summary contains input hashes, policy and output paths.

## Outputs

- `data/processed/hx308/orthology/orthofinder3.1.5_hx308_aurli1/run_manifest.json`
- `data/processed/hx308/gpr/high_recall_template_gpr_ledger_orthofinder.tsv`
- `data/processed/hx308/gpr/orthofinder_template_gpr_evidence.tsv`
- `reports/hx308-gpr/orthofinder-rescue/summary.json`

Method/source: <https://github.com/OrthoFinder/OrthoFinder>, <https://doi.org/10.1186/s13059-019-1832-y>. Full comparison and admission rationale: `docs/research/hx308-gpr-completion-methods.md`.
