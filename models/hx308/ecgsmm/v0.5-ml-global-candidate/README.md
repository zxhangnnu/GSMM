# eciHX308 v0.5 ML-global candidate

Status: **provisional_parameterized**
Engineering validation: **PASS_WITH_DECLARED_GAPS**

> **Gene-deletion warning (superseded by v0.5.1):** this historical build used
> enzyme-readiness status to remove individual GPR OR branches before explicit
> splitting. That changes genetic redundancy for 283 partially retained
> reactions and can create false essential genes. Its positional `E001/E002`
> ML-kcat identifiers are internally consistent in this frozen artifact, but are
> not safe keys for reuse after branches are restored or inserted. Keep this
> artifact for reproducibility and historical comparison, but use the
> GPR-preserved v0.5.1 candidate for gene deletion and new biological
> interpretation.

This is the canonical global enzyme-constrained derivative of the reviewed
`iHX308-GEM-v0.2-simulation-ready` model. It advances v0.4 by integrating a
reaction-specific, applicability-audited CatPred/TurNuP consensus only where the
previous model used a provisional biochemical default. BRENDA-selected values,
transport defaults, blocked reactions, the base topology, GPRs, bounds and
objective are not overwritten.

## Canonical artifact

- `eciHX308-v0.5-ml-global-candidate.xml`
- Base model: `iHX308-GEM-v0.2-simulation-ready.xml`
- Base size: 3,015 reactions, 2,576 metabolites and 1,648 genes
- ecModel size: 14,540 reactions, 6,664 COBRA metabolites and 1,648 genes
- Enzyme-direction-isozyme parameter rows: 9,291
- Shared base-reaction direction-capacity arms: 2,607
- Shared protein entities: 1,480
- GPR-derived complex rows: 145

The canonical mid scenario uses an effective pool of `0.03375 g protein/gDW`.
That value is the product of separately recorded total-protein, metabolic-fraction
and saturation assumptions. It is a literature-bracketed scenario, not an
HX-308 measurement.

## Kinetic evidence integrated in v0.5

The frozen prediction policy was declared before inspecting the production
outputs. It admits monomeric, chemically representable, provisional biochemical
defaults; retains experimental/database-priority values; combines two accepted
models by the median on the log10 scale; and uses the union of their uncertainty
envelopes.

- 998 provisional biochemical-default rows were audited.
- 281 rows had both CatPred and TurNuP predictions.
- 35 rows had CatPred only and 394 had TurNuP only.
- 288 rows remained defaults because neither model was applicable.
- 710 rows received an ML point estimate and interval.
- 37 two-model rows differed by at least 1 log10 unit.
- 307 selected intervals spanned at least 2 log10 units.

All accepted predictions retain reaction direction, enzyme branch, gene,
sequence hash, chemical-input hash, applicability decision, model version and
hash-bound run receipt. `reports/hx308-kcat-ml-v05/run_manifest.json` binds the
frozen policy, preparation receipt, prepared inputs, raw predictor outputs and
versioned consensus outputs. Large checkpoints and raw sequence-bearing
prediction payloads remain outside Git; their source, license boundary and
SHA-256 inventory are recorded.

## Numerical and biological QA

The base objective is `0.5662252452469316`; the canonical mid-pool objective is
`0.02267686008982419`. Conservative, mid and permissive pool scenarios all solve
optimally. With an effectively unlimited protein pool, the ecModel recovers the
base objective within `1e-6`. Crosswalk chemistry, objective coefficients,
directional aggregate bounds and protein use pass structural validation.

All 17 release-required metabolic tasks pass in the canonical mid scenario,
including no-substrate ATP/redox/biomass controls, four growth media, lipid/PUFA
synthesis and cytosolic/peroxisomal/mitochondrial fatty-acid turnover. The
energy-cycle QA closes real nutrient/product boundaries while leaving only the
2,608 registered internal enzyme-coupling pseudo-boundaries open; all 10
constructible dissipation tests pass with zero cycle flux and no errors.

The frozen interval analysis has 11/11 optimal objective scenarios and 68/68
passing endpoint task results. Moving all uncertain parameters together to their
lower or upper bounds changes the mid-pool objective to `0.0007311016` or
`0.0287982850`; this deliberately correlated envelope shows that absolute growth
predictions remain globally parameter-sensitive. Moving only the 710 integrated
ML parameters gives `0.0195069206–0.0232406958`, while all 17 tasks pass at both
ML endpoints. Qualitative pathway capability is therefore stable, but an exact
growth-rate claim is not.

Independent HX-308 literature is used only as a qualitative holdout: glucose
growth, DHA formation, neutral-lipid accumulation and post-glucose lipid
turnover are mapped to predeclared model tasks. This establishes pathway
capability, not quantitative agreement with fermentation time courses or
intracellular fluxes. Exact results and interpretation boundaries are in
`reports/hx308-ecgsmm-v05-ml-global-candidate/`.

## Rebuild

Run from the repository root with the `opensyn4090` Python:

```bash
python scripts/build_hx308_ecgsmm.py \
  --config config/hx308_ecgsmm_v05.json \
  --base-model models/hx308/stage1/v0.2/iHX308-GEM-v0.2-simulation-ready.xml \
  --protein-fasta /data/p232701007/projectsAgents/research/GSMM/data/raw/hx308/intake/02_genome_annotation/HX.308.pep \
  --brenda /data/p232701007/projectsAgents/research/GSMM/data/external/hx308/software/GECKO-3.2.5/databases/max_KCAT.txt \
  --ml-consensus reports/hx308-kcat-ml-v05/kcat_ml_consensus.tsv \
  --readiness reports/hx308-stage1-union/enzyme_catalog.tsv \
  --readiness reports/hx308-gpr/comprehensive-scaffold/gene_enzyme_constraint_readiness.tsv \
  --framework-registry config/hx308_ec_framework_registry.tsv \
  --output-model models/hx308/ecgsmm/v0.5-ml-global-candidate/eciHX308-v0.5-ml-global-candidate.xml \
  --report-dir reports/hx308-ecgsmm-v05-ml-global-candidate
```

The prediction preparation, CatPred/TurNuP runners, frozen consensus builder,
task translation, sensitivity, energy-cycle and independent-validation entry
points are documented in `scripts/README.md`.

## Interpretation boundary

This is a complete, reproducible **global provisional ecGSMM**, not a calibrated
condition-specific or dynamic fermentation model. The remaining experimental
gaps are explicit:

- no HX-308 total-protein measurement or absolute proteome;
- no registered HX-308 `13C`-MFA payload;
- no uptake-normalized quantitative growth/exchange holdout;
- unknown complex copy numbers use one copy per Boolean AND leaf;
- 288 audited biochemical rows still require defaults, and ML intervals are
  often broad.

The model may support hypothesis generation, sensitivity analysis and experiment
prioritization. It must not be presented as an experimentally calibrated
predictor of HX-308 growth rate, lipid productivity or intracellular flux.
