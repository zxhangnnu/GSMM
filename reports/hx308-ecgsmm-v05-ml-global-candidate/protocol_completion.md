# Generic ecGSMM protocol completion matrix for eciHX308 v0.5

Date: 2026-07-22

Protocol: `GSMM-generic-protocols/docs/protocols/generic-ecgsmm-construction.md`

Canonical SHA-256: `d5fb8ec3319574ae680613a67b8874f63ddc5b2fd82e3415fbe2ea777c11b5f4`

## Outcome

`eciHX308-v0.5-ml-global-candidate` is complete as a reproducible global
provisional ecGSMM. Its engineering verdict is `PASS_WITH_DECLARED_GAPS` and its
independent biological verdict is
`PASS_QUALITATIVE_WITH_QUANTITATIVE_GAPS`. It is not promoted to a calibrated
condition-specific model because the required HX-308 quantitative payloads do
not exist in the intake directories.

## Step matrix

| Protocol step | Status | Evidence |
| --- | --- | --- |
| 1. Frozen base and gene–protein–reaction–compartment mapping | PASS | Reviewed iHX308 v0.2 base and SHA; 3,015 reaction readiness rows; 9,291 enzyme-direction-isozyme rows; 1,480 protein entities |
| 2. Reaction-specific EC review | PASS_WITH_RETAINED_GAPS | Stage-1 multi-tool EC evidence inherited; exact/partial/missing status retained per reaction; 253 blocked and 899 not-applicable base reactions are explicit |
| 3. Full ecModel structure | PASS | Direction/isozyme splitting, GPR complexes, shared proteins and 2,607 aggregate direction-capacity arms; small-model tests and published geckopy compatibility pass |
| 4. MW, complex and kcat parameterization | PASS_WITH_INTERVALS | FASTA-derived MW; 145 provisional unit-stoichiometry complexes; BRENDA hierarchy; CatPred 316/316 and TurNuP 675/675; 710 ML rows integrated and 288 defaults retained; per-row sequence/chemical hashes and a policy-to-output run manifest bind the ML evidence chain |
| 5. Enzyme capacity and total pool | PASS_WITH_LITERATURE_POOL | Explicit `1/(kcat×3600)` coefficients and shared pool; conservative/mid/permissive scenarios; infinite pool recovers the base objective |
| 6. Experimental calibration and proteomics | PROVISIONAL_NOT_AVAILABLE | No HX-308 total protein, absolute proteome, uptake-normalized growth/exchange set or registered 13C-MFA payload; no parameter was fabricated or phenotype-fitted |
| 7. Uncertainty, independent validation and release bundle | PASS_WITH_DECLARED_GAPS | 11/11 objective scenarios optimal; 68/68 endpoint tasks pass; 10/10 constructible energy tests pass; 4/4 independent qualitative observations pass; canonical rebuild is byte-identical |

## Numerical gates

- Base objective: `0.5662252452469316`.
- Canonical mid-pool objective: `0.02267686008982419`.
- Point-kcat pool envelope: `0.0056470404–0.0730992924`.
- ML-only mid-pool envelope: `0.0195069206–0.0232406958`.
- Correlated all-parameter mid-pool envelope: `0.0007311016–0.0287982850`.
- Infinite-pool recovery, chemistry, objective coefficients, aggregate bounds,
  round-trip counts and protein connectivity: PASS.
- Canonical tasks: 17/17 PASS; sensitivity endpoint tasks: 68/68 PASS.
- Energy dissipation: 10 PASS_NO_CYCLE, 10 explicitly not applicable, 0 error.

## Independent evidence boundary

The holdout source is the primary HX-308 fermentation study
<https://pmc.ncbi.nlm.nih.gov/articles/PMC5472558/>. It reports aerobic glucose
culture, DHA as a major fatty-acid component, 87.90% neutral lipid at 132 h, and
21.39 g/L lipid consumed during the 48 h after glucose exhaustion. These
observations were not used to select kcat or protein-pool parameters. They are
mapped only to predeclared feasibility tasks and therefore validate pathway
capability, not quantitative fermentation dynamics or internal flux.

## Environment decision

`opensyn4090` remains unchanged and hosts COBRApy plus the canonical build.
Conflicting published stacks are isolated in `hx308-geckopy3`, `catpred` and
`turnup`; the existing modeling venv supplies MEMOTE. External code, checkpoints,
raw sequence-bearing inputs and prediction payloads remain outside Git. Exact
versions, licenses, paths, hashes and production receipts are recorded in
`deployment_validation.json`, `config/hx308_kcat_tool_registry.tsv`, the external
preparation/predictor receipts and `reports/hx308-kcat-ml-v05/run_manifest.json`.

## Remaining experimental promotion requirements

1. Measure HX-308 total protein and preferably absolute proteomics under a
   matched condition.
2. Register uptake, oxygen, growth and product rates with units, uncertainty and
   independent calibration/validation roles.
3. Deposit the intended `13C` tracer/MID/MFA payload and map identifiable
   reaction groups.
4. Resolve high-impact complex copy numbers and experimentally validate the most
   sensitive low-confidence kcat parameters.

Until those inputs exist, the correct released claim is “complete global
provisional ecGSMM with audited uncertainty,” not “experimentally calibrated
HX-308 ecGSMM.”
