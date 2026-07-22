# HX-308 generic ecGSMM protocol audit

Date: 2026-07-22

Reviewed protocol:
`GSMM-generic-protocols/docs/protocols/generic-ecgsmm-construction.md`.

## Decision

The generic protocol has a sound overall sequence: freeze a simulation-ready
base model, register an enzyme-constraint representation, curate protein and
kinetic parameters with provenance, build an explicit full ecModel, and validate
structure, limiting behavior, sensitivity, and independent phenotypes. It is a
method template rather than a turnkey HX-308 recipe. The following project-level
decisions are required before its output can be interpreted as a calibrated
HX-308 model.

## Findings and resolutions

1. **Base-model authority.** The reviewed and merged
   `iHX308-GEM-v0.2-simulation-ready.xml` is the production base. The unmerged
   v0.3 candidate adds only two KEGG annotations and soft 48-hour RNA evidence;
   it does not change topology, GPR, bounds, or objective and therefore supplies
   no additional enzyme-constraint information.
2. **Phase-order gap.** The project master plan requires existing `13C` data to
   be mapped to identifiable reaction groups and assigned an experiment-level
   calibration/benchmark/independent-validation role before Phase 7. The intake
   directories for `04_13c_mfa` and `05_fermentation_phenotype` contain no
   payload. Construction may proceed as an engineering scaffold, but release
   status must remain provisional.
3. **Protein-pool gap.** No HX-308 total-protein measurement, absolute proteome,
   or fitted metabolic/saturation fraction is available. The canonical pool is
   therefore a literature-bracketed scenario, not a measured parameter.
4. **Framework name collision.** PyPI `geckopy==2.0.2` is the older GECKO Python
   interface and is not the published SBML Groups implementation commonly
   referred to as geckopy 3. The latter was pinned from its paper repository and
   used as a semantic comparator in an isolated environment. Its reader adds a
   native protein pseudo-exchange to proteins discovered only through an SBML
   group; that extra source must be disabled when comparing against this model's
   already explicit `draw_prot_*` reactions. Both unaligned and aligned results
   are preserved rather than treating the default bypass as a valid match.
5. **Dependency conflict.** The published geckopy implementation pins
   `numpy<=1.23.1` and `pandas~=1.1.5`, which conflicts with `opensyn4090`.
   CatPred and TurNuP also require specialized ML stacks and large checkpoint
   payloads. They are deployed in isolated environments; `opensyn4090` keeps its
   CUDA/PyTorch/NumPy/Pandas versions unchanged.
6. **Kinetic-value policy.** BRENDA maxima are not used blindly. Candidate values
   are selected by exact EC/substrate/eukaryote preference and summarized on the
   log scale. Explicit biochemical and transport defaults remain labeled
   provisional. CatPred/TurNuP predictions are independent candidate evidence
   and do not overwrite database values automatically.
7. **Complex stoichiometry.** Boolean AND GPR leaves identify required subunits,
   but do not establish copy number. Unknown complexes use one copy per leaf and
   are listed explicitly for future correction.
8. **Isozyme-bound ambiguity.** Direction splitting must not copy the full base
   bound independently onto every OR branch, because doing so expands the
   feasible region in proportion to the isozyme count. The implementation uses
   one SBML-serializable shared capacity arm per base reaction and direction;
   all corresponding isozyme fluxes consume that arm, which also preserves any
   nonzero directional lower bound.

## Implemented representation

The production implementation is a full explicit Python ecModel: reversible
enzyme reactions are split by direction; OR branches become isozymes; AND leaves
share all required protein entities; each protein has one shared-pool draw
reaction; all isozymes in one direction share the original directional capacity;
and catalytic coefficients use `1 / (kcat * 3600)`. Molecular weights
are calculated from the frozen 9,326-protein FASTA. The SBML `Protein` group is
included for compatibility with the published geckopy reader.

The base-to-ec crosswalk, enzyme usage, protein molecular weights, complexes,
selected and candidate kcat values, consensus status, blocked reactions, pool
scenarios, and parameter provenance are all machine-readable. The complete
bundle is described in
`models/hx308/ecgsmm/v0.4-provisional/README.md`.

## Interpretation boundary

The current result is `provisional_parameterized` and its validation verdict is
`PASS_WITH_DECLARED_GAPS`. It is suitable for reproducible software development,
parameter sensitivity, and planning the missing experiments. It is not yet a
validated predictor of HX-308 growth, lipid productivity, or intracellular flux.
Promotion requires HX-308 protein-pool evidence, registered `13C` inputs, and an
independent phenotype or ecGSMM validation set that was not used for calibration.

## Deployed runtimes

- `opensyn4090`: Python 3.10.12, COBRApy 0.31.1, libSBML 5.21.1;
  NumPy 1.26.4, pandas 2.3.3, PyTorch 2.7.1/CUDA 12.6 were not downgraded.
- `/home/p232701007/.conda/envs/hx308-geckopy3`: paper geckopy 0.0.1,
  COBRApy 0.27.0, NumPy 1.23.1, pandas 1.1.5.
- `/data/p232701007/projectsAgents/research/GSMM/data/external/hx308/envs/catpred`:
  isolated venv inheriting the read-only `opensyn4090` CUDA stack, with CatPred,
  fair-esm 2.0.0 and PyG CUDA extensions; a verified official kcat checkpoint
  loads on `cuda:0`.
- `/data/p232701007/projectsAgents/research/GSMM/data/external/hx308/envs/turnup`:
  isolated venv with fair-esm 0.4.0, XGBoost 1.6.1 and pandas 1.5.3; a complete
  local KEGG-ID prediction passed on the RTX 4090.

The attempted full Conda clone of `opensyn4090` was rolled back after shared-path
`ClobberError` conflicts among mixed channels. No original CUDA, SQLite, X11, or
scientific package was downgraded. CatPred/TurNuP instead use independent venv
site directories while inheriting the existing CUDA-enabled PyTorch runtime.
