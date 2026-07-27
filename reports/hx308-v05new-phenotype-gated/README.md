# iHX308 v0.5new conservative sugar-phenotype gate

## Outcome

`v0.5new-phenotype-gated` converts the temporary monosaccharide-screen
constraints into a persistent simulation-qualified model policy. It prevents
provisional reference-derived sugar transport reactions from producing
unsupported sole-carbon-source growth.

The model contains 3,016 reactions, 2,576 metabolites, 1,648 genes and 2,117
GPR-associated reactions. Its SHA-256 is
`36198572…45a56922`. No reaction, metabolite or gene was deleted; no
stoichiometry, GPR or objective was changed; and no swap constraint was added.

## Gate policy

All external-to-internal routes for each reviewed monosaccharide are enumerated
before the model is written. The build fails if the configuration omits an
alternative import route.

- Glucose uptake remains active because HX-308 growth in glucose-containing
  media is owner-confirmed and recorded in the medium evidence tables.
- Xylose and ribose uptake is closed because the project owner reported
  qualitative no-growth on 2026-07-27. The raw assay protocol, replicates and
  measurements remain pending, so this is phenotype-calibrated rather than
  independently validated.
- Fructose, galactose and mannose uptake is closed conservatively because no
  accepted substrate-specific transporter GPR or positive HX-308 phenotype has
  been supplied. Their status is `closed_pending_positive_evidence`, not
  experimentally negative.
- L-arabinose uptake is closed because its transporter is unresolved and the
  represented L-arabinose/L-arabitol reactions form a dead end rather than a
  path into the pentose-phosphate pathway.

Eleven transport reactions have their import direction closed. Reversible
transporters retain any originally available export direction. Two
glucose-transport routes are retained by the positive-phenotype override.

## Paired sugar screen

The screen uses the HX308_SD defined base, closes all uptake, restores only the
explicit non-carbon components and then supplies one sugar at a time. The
table below uses the 60 C-mmol carbon-normalized condition.

| Sugar | Status | v0.4new permissive growth | v0.5new gated growth | Interpretation |
| --- | --- | ---: | ---: | --- |
| Glucose | reported positive | 0.248344 | 0.248344 | positive retained |
| Fructose | unknown | 0.248344 | 0 | closed pending positive evidence |
| Galactose | unknown | 0.248344 | 0 | closed pending positive evidence |
| Mannose | unknown | 0.248344 | 0 | closed pending positive evidence |
| Xylose | reported negative | 0.248344 | **0** | former false positive removed |
| Ribose | reported negative | 0.248344 | **0** | former false positive removed |
| L-arabinose | unsupported pathway | 0 | 0 | remains non-growing |

The same classification is obtained at 6 C-mmol. Carbon-free growth is zero.
There are zero false positives among the two reported negatives and zero false
negatives for the reported glucose-positive phenotype.

## Model-wide checks

- Default glucose-containing objective flux:
  `0.566225245247`, unchanged from v0.4new within solver tolerance.
- Frozen organism-specific tasks: 17 PASS / 0 FAIL / 0 ERROR.
- MEMOTE 0.17.0: `0.914186386518`, versus `0.913827205791` for v0.4new.
- Consistency: `0.966080402010`, versus `0.965156794425`.
- Metabolite, reaction, gene and SBO annotation sections: unchanged.

The MEMOTE increase is a secondary consequence of the tighter executable
network and is not the reason for the gate. The phenotype result and evidence
semantics take precedence over score optimization.

## Reproduce

```bash
.venv/modeling/bin/python scripts/build_hx308_v05new_phenotype_gated.py

.venv/modeling/bin/python scripts/run_hx308_sugar_growth_screen.py \
  --model data/processed/hx308/v0.5new-phenotype-gated/iHX308-GEM-v0.5new-phenotype-gated.xml \
  --output-tsv data/processed/hx308/v0.5new-phenotype-gated/sugar_growth_screen.tsv \
  --output-json data/processed/hx308/v0.5new-phenotype-gated/sugar_growth_summary.json
```

The detailed SBML, gate ledger, sugar-screen rows, tasks and MEMOTE snapshot
remain under `data/processed/` within the existing model licensing boundary.
