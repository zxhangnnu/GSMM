# iHX308 v0.2 localization evidence freeze

Freeze date: `2026-07-17`. Frozen proteome: **9,326 proteins**.

DeepLoc 2.1 Fast, TargetP 2.0 Non-plant and SignalP 6.0i Fast/Eukarya have complete authorized local calls for every protein, alongside the earlier WoLF PSORT and TMbed evidence. HX308 sequences were never uploaded to third-party services.

| Tool | Rows | Canonical run status | Observation status | Role |
| --- | ---: | --- | --- | --- |
| DeepLoc 2.1 Fast | 9,326 | completed | call | compartment/membrane/sorting signal |
| TargetP 2.0 Non-plant | 9,326 | completed | call | mitochondrial/secretory targeting |
| SignalP 6.0i Fast/Eukarya | 9,326 | completed | call | signal peptide and cleavage |
| WoLF PSORT 0.2 | 9,326 | completed | call | provisional compartment |
| TMbed 1.0.2 | 9,326 | completed | call | SP/TM topology |

The three `*_raw.tsv` files preserve per-protein predictions, probabilities, modes, truncation metadata and external raw-output hashes. `source-results/` contains the normalized import layer, never licensed packages, weights, license text or holder data.

SignalP slow_sequential remains pending because that model was not supplied. This is a forced-review-mode gap only; it does not change the completed SignalP Fast baseline to an unlicensed or unrun state.

The frozen forced-review queue contains **6,091 proteins** and the rule-based conflict table contains **5,433 rows** across **4,691 proteins**. These are review priorities, not automatic rejections or activation decisions.

## Reuse the external tool environments

Set `GSMM_LICENSED_LOCALIZATION_RUNTIME` to the permission-restricted external runtime. The exact tool-to-environment, executable and CUDA mapping is frozen in `config/hx308_v02_localization_tool_envs.tsv`. The runner resumes completed batches by default and does not install a separate CUDA runtime.

```bash
.venv/modeling/bin/python scripts/run_hx308_v02_localization_tools.py check --tool deeploc-fast
.venv/modeling/bin/python scripts/run_hx308_v02_localization_tools.py check --tool targetp
.venv/modeling/bin/python scripts/run_hx308_v02_localization_tools.py check --tool signalp-fast
```

## Rebuild

```bash
./.venv/modeling/bin/python scripts/build_hx308_v02_localization.py
```
