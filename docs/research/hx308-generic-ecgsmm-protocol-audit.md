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
v0.4 baseline is described in
`models/hx308/ecgsmm/v0.4-provisional/README.md`; the current integrated bundle
is described in
`models/hx308/ecgsmm/v0.5-ml-global-candidate/README.md`.

## v0.5 execution update

The protocol's prediction branch has now been executed rather than left as a
deployment-only option. A policy file was frozen before production outputs were
inspected. It limits replacement to monomeric provisional biochemical defaults,
preserves all higher-priority BRENDA/database selections, rejects chemically or
sequence-inapplicable rows, combines accepted predictions on the log scale, and
retains model-specific uncertainty envelopes.

CatPred completed its official ten-checkpoint ensemble for all 316 applicable
rows. TurNuP completed all 675 applicable rows; 59 proteins exceed its native
1,022-aa input limit and are explicitly labeled as truncated. Of 998 audited
default rows, 281 have both predictions, 429 have one prediction and 288 retain
the prior default. This evidence produces `eciHX308-v0.5-ml-global-candidate`
without changing the base topology, GPR, objective or bounds.

The committed applicability and consensus rows retain sequence and chemical
input SHA-256 values without committing raw sequences. A versioned run manifest
binds the frozen policy and preparation receipt to both predictor inputs,
hash-bound raw outputs, predictor receipts and the committed consensus outputs;
the canonical model manifest separately binds its build config, both readiness
tables and the ec-framework registry.

The protocol wording around CatPred should be interpreted against the released
implementation: the production kcat path accepts a unique structure identifier,
but does not consume coordinate-derived features. It therefore supplies
sequence-plus-substrate evidence, not an independently validated protein
structure channel. Multisubunit GPR branches were excluded from both prediction
routes because neither production model establishes complex-level kinetics.

The canonical v0.5 model passes all 17 translated metabolic tasks and the energy
cycle gate. Sensitivity results use direct replacement of catalytic
stoichiometric coefficients in the already frozen ecModel structure. A unit test
confirms this produces the same endpoint as rebuilding the full explicit model;
the optimized method avoids repeatedly reconstructing 14,540 reactions.

Independent public HX-308 observations of aerobic glucose growth, DHA and
neutral-lipid formation, and post-glucose lipid turnover are reserved as a
qualitative holdout. They were not used to fit kcat or the protein pool. The
validation therefore checks predeclared pathway capabilities and does not claim
quantitative agreement with lipid composition, time-resolved turnover, growth
rate or exchange flux.

## Interpretation boundary

The current result is `provisional_parameterized` and its engineering validation
verdict remains `PASS_WITH_DECLARED_GAPS`. It is suitable for reproducible
software development, parameter sensitivity, pathway-capability analysis and
planning the missing experiments. It is not yet a quantitatively validated
predictor of HX-308 growth, lipid productivity, fermentation dynamics or
intracellular flux. Promotion requires HX-308 protein-pool evidence, registered
`13C` inputs, and an uptake-normalized quantitative phenotype or ecGSMM
validation set that was not used for calibration.

## Deployed runtimes

- `opensyn4090`: Python 3.10.12, COBRApy 0.31.1, libSBML 5.21.1;
  NumPy 1.26.4, pandas 2.3.3, PyTorch 2.7.1/CUDA 12.6 were not downgraded.
- `/home/p232701007/.conda/envs/hx308-geckopy3`: paper geckopy 0.0.1,
  COBRApy 0.27.0, NumPy 1.23.1, pandas 1.1.5.
- `/data/p232701007/projectsAgents/research/GSMM/data/external/hx308/envs/catpred`:
  isolated venv inheriting the read-only `opensyn4090` CUDA stack, with CatPred,
  fair-esm 2.0.0 and PyG CUDA extensions; all ten official kcat checkpoints and
  the ESM2 dependency completed the 316-row production batch on `cuda:0`.
- `/data/p232701007/projectsAgents/research/GSMM/data/external/hx308/envs/turnup`:
  isolated venv with fair-esm 0.4.0, XGBoost 1.6.1 and pandas 1.5.3; the complete
  675-row production batch passed on the RTX 4090.

The attempted full Conda clone of `opensyn4090` was rolled back after shared-path
`ClobberError` conflicts among mixed channels. No original CUDA, SQLite, X11, or
scientific package was downgraded. CatPred/TurNuP instead use independent venv
site directories while inheriting the existing CUDA-enabled PyTorch runtime.

## v0.5.1 GPR-preservation correction

Post-build gene-deletion analysis exposed a semantic defect not detected by the
v0.5 objective and task gates. The readiness filter could retain one accepted
OR branch while removing another, so the explicit ecModel no longer represented
the base model's genetic redundancy. The frozen v0.5 ML assignments themselves
are internally consistent, but their positional enzyme indexes are not stable
identities once branches are restored or inserted.

The v0.5.1 policy separates annotation acceptance from parameter confidence.
Every accepted branch with sequence is constrained; low-readiness branches use
sequence molecular weight plus the same reaction-level BRENDA/default hierarchy
and remain explicitly provisional. A missing sequence causes the complete
conventional reaction to remain unsplit. ML rows are matched by reaction,
direction and genes, preventing positional reuse during the structural revision.
A new branch-level ledger and validator require zero
partially pruned reactions and exact DNF equality for each constrained
direction.

The corrected model contains 16,005 reactions, of which 10,505 are explicit
direction–isozyme reactions and 2,946 are shared capacity arms. The remaining
increase over the 3,015-reaction base consists of 1,644 protein draws and one
pool exchange after 2,106 base reactions are replaced. These are bookkeeping
entities, not additional biochemical claims.

The required gene-essentiality comparison uses each scenario's own wild-type
objective and an infinite-pool topology control. At 1% and 10%, base and all ec
scenarios share the same 42 essential genes; base versus infinite pool is exact.
This removes the three v0.5 pruning artifacts while retaining the existing
experimental-data limitations on any quantitative ecGSMM claim.
