# Generic ecGSMM protocol completion matrix for eciHX308 v0.5.1

Date: 2026-07-22

Protocol: `GSMM-generic-protocols/docs/protocols/generic-ecgsmm-construction.md`

Canonical SHA-256: `0b3d1f807ae9a15075447426a8583b8eba11f8544213d54ae448c1d76f86f8e0`

## Outcome

`eciHX308-v0.5.1-gpr-preserved-candidate` corrects the v0.5 GPR-branch
preservation defect and hardens ML-branch identity for structural revisions.
Its engineering verdict is
`PASS_WITH_DECLARED_GAPS`, its gene-essentiality topology gate is `PASS`, and
its independent biological verdict is
`PASS_QUALITATIVE_WITH_QUANTITATIVE_GAPS`. It remains provisional because the
required HX-308 quantitative calibration payloads are unavailable.

## Step matrix

| Protocol step | Status | Evidence |
| --- | --- | --- |
| 1. Frozen base and gene–protein–reaction–compartment mapping | PASS | Reviewed iHX308 v0.2 base and SHA; 3,015 readiness rows; 7,890 branch-ledger rows; 10,505 direction–isozyme rows; 1,644 protein entities |
| 2. Reaction-specific EC review | PASS_WITH_RETAINED_GAPS | All accepted GPR branches with sequence are retained; 5,786 branches use declared provisional fallback; one explicitly blocked reaction remains conventional |
| 3. Full ecModel structure | PASS | 2,106 base reactions replaced by 10,505 direction–isozyme reactions and 2,946 shared capacity arms; exact expansion ledger and GPR-DNF validation pass |
| 4. MW, complex and kcat parameterization | PASS_WITH_INTERVALS | FASTA-derived MW; 467 provisional unit-stoichiometry complexes; BRENDA hierarchy; 710 frozen ML rows bound by reaction+direction+genes |
| 5. Enzyme capacity and total pool | PASS_WITH_LITERATURE_POOL | Explicit `1/(kcat×3600)` coefficients and shared pool; three finite scenarios optimal; infinite pool recovers the base objective |
| 6. Experimental calibration and proteomics | PROVISIONAL_NOT_AVAILABLE | No HX-308 total protein, absolute proteome, uptake-normalized quantitative physiology or registered `13C`-MFA payload |
| 7. Uncertainty, validation and release bundle | PASS_WITH_DECLARED_GAPS | 11/11 objective scenarios optimal; 68/68 endpoint tasks, 17/17 canonical tasks, 10/10 constructible energy tests, 4/4 qualitative observations and geckopy compatibility pass |
| 8. Gene-essentiality topology control | PASS | 8,240/8,240 deletion solves optimal; base and infinite-pool essential sets identical at 1%, 10% and 50% thresholds |

## Numerical gates

- Base objective: `0.5662252452469316`.
- Canonical mid-pool objective: `0.0029243359249923806`.
- Point-kcat pool envelope: `0.0007281665–0.0094605746`.
- ML-only mid-pool envelope: `0.0028640629–0.0029331203`.
- Correlated all-parameter mid-pool envelope:
  `0.0005818185–0.0030551538`.
- GPR branch semantics, chemistry, objective coefficients, aggregate bounds,
  round-trip counts, protein connectivity and geckopy explicit-draw semantics:
  PASS.
- Canonical tasks: 17/17 PASS; sensitivity endpoint tasks: 68/68 PASS.
- Energy dissipation: 10 PASS_NO_CYCLE, 10 explicitly not applicable, 0 error.
- Single-gene deletion at 1% and 10%: 42 essentials in every scenario; base
  versus infinite pool Jaccard `1.0`; no resource-conditional essentials.

Sensitivity positive-flux endpoints use a fixed witness strictly above their
predeclared threshold; negative controls and carbon-recovery tasks retain
objective maximization. This avoids spending hours calculating uncalibrated
maximum lipid yields while preserving the qualitative endpoint gate. GLPK
presolve, dual simplex and `1e-9` feasibility tolerance are recorded in the
summary.

## Environment decision

`opensyn4090` remains the canonical COBRA runtime. The published geckopy reader
remains isolated in `/home/p232701007/.conda/envs/hx308-geckopy3`; its old NumPy
and pandas pins still conflict with `opensyn4090`, so no environment was merged
or downgraded. Existing isolated CatPred and TurNuP environments and their
hash-bound v0.5 prediction payloads are reused unchanged.

## Remaining promotion requirements

1. Measure HX-308 total protein and preferably absolute proteomics under a
   matched condition.
2. Register uptake, oxygen, growth and product rates with units and uncertainty.
3. Deposit the intended `13C` tracer/MID/MFA payload.
4. Resolve high-impact complex copy numbers and validate sensitive provisional
   kcat branches.

Until those inputs exist, the supported claim remains “complete global
provisional ecGSMM with preserved GPR semantics,” not a calibrated predictor of
growth rate, lipid productivity or intracellular flux.
