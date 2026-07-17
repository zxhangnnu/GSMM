# iHX308 v0.2 localization evidence freeze

Freeze date: `2026-07-17`. Frozen proteome: **9,326 proteins**.

WoLF PSORT and TMbed have complete executed calls for every protein. DeepLoc 2.1, TargetP 2.0 and SignalP 6.0/6.0i were verified as the current protocol-selected versions but were not run: no authorized local package/weights were present and HX308 sequences were not uploaded to third-party services.

| Tool | Rows | Canonical run status | Observation status | Role |
| --- | ---: | --- | --- | --- |
| DeepLoc 2.1 | 9,326 | not_run_unlicensed | not_applicable | compartment/membrane/sorting signal |
| TargetP 2.0 | 9,326 | not_run_unlicensed | not_applicable | mitochondrial/secretory targeting |
| SignalP 6.0 | 9,326 | not_run_unlicensed | not_applicable | signal peptide and cleavage |
| WoLF PSORT 0.2 | 9,326 | completed | call | provisional compartment |
| TMbed 1.0.2 | 9,326 | completed | call | SP/TM topology |

The three `*_raw.tsv` files are per-protein raw-schema run ledgers with blank prediction fields. They deliberately do not fabricate output for tools that were not run. `localization_consensus.tsv` preserves WoLF labels/scores and TMbed topology without renaming them as modern-tool consensus.

The frozen forced-review queue contains **3,111 proteins** and the rule-based conflict table contains **333 rows** across **332 proteins**. These are review priorities, not automatic rejections or activation decisions.

## Rebuild

```bash
./.venv/modeling/bin/python scripts/build_hx308_v02_localization.py
```
