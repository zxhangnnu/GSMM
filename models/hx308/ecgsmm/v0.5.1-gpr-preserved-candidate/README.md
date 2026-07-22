# eciHX308 v0.5.1 GPR-preserved candidate

Status: **provisional_parameterized**
Engineering validation: **PASS_WITH_DECLARED_GAPS**
Gene-essentiality topology gate: **PASS**

This version corrects a structural defect in the historical v0.5 candidate.
Enzyme-constraint readiness is now treated as parameter provenance rather than
evidence that an accepted base-model isozyme is biologically absent. Every
accepted GPR branch with an HX-308 protein sequence is retained. If any branch
were to lack sequence, the whole conventional reaction would remain
unconstrained instead of being partially split.

## Canonical artifact

- `eciHX308-v0.5.1-gpr-preserved-candidate.xml`
- Base: `iHX308-GEM-v0.2-simulation-ready.xml`
- Base size: 3,015 reactions, 2,576 metabolites, 1,648 genes
- ecModel size: 16,005 reactions, 7,167 COBRA metabolites, 1,648 genes
- Direction–isozyme reactions: 10,505
- Shared direction-capacity arms: 2,946
- Shared protein entities: 1,644
- GPR complex parameter rows: 467

The increase is an explicit encoding expansion, not 12,990 new biochemical
reactions. The exact reaction ledger is:

`3,015 − 2,106 split base reactions + 10,505 direction/isozyme reactions +
2,946 capacity arms + 1,644 protein draws + 1 pool exchange = 16,005`.

The metabolite ledger is:

`2,576 base + 2,946 capacity pseudo-metabolites + 1,644 protein
pseudo-metabolites + 1 protein pool = 7,167`.

Both ledgers are machine-readable in the canonical manifest.

## GPR and kinetic fixes

- All 7,887 eligible GPR branches are retained in enzyme splits; 5,786 use a
  declared provisional fallback because one or more proteins did not pass the
  earlier readiness screen.
- Three branches belong to one explicitly blocked conventional reaction and are
  retained together outside the enzyme split.
- Zero reactions are partially GPR-pruned.
- ML kcat rows are bound by base reaction, direction and normalized gene branch,
  rather than the unstable positional `E001/E002` label. All 710 audited v0.5 ML
  rows remain integrated on their intended branches.
- The structural validator compares DNF branch sets for every constrained
  direction and confirms that unconstrained GPR reactions remain unchanged.

The canonical mid-pool objective is `0.0029243355411078644`. It is lower than
v0.5 mainly because restoring all accepted GPR branches expands enzyme-constraint
coverage: v0.5.1 adds 1,214 direction–isozyme parameter rows and constrains 252
additional base reactions that remained conventional in v0.5. The 9,291 rows
shared with v0.5 retain identical kcat values and sources. Stable
reaction+direction+genes matching is preventive hardening for this structural
revision, not evidence that frozen v0.5 ML rows were historically misbound. The
absolute value is still uncalibrated: the protein pool is a literature scenario
and no HX-308 absolute proteomics or uptake-normalized quantitative validation
set is available.

## Gene essentiality

Single-gene deletion uses five parallel scenarios (base, conservative, mid,
permissive and infinite protein pool) with explicit GLPK presolve. All 8,240
optimizations are optimal. At both the 1% and 10% normalized-growth thresholds,
every scenario predicts the same 42 essential genes. The base and infinite-pool
sets are identical (Jaccard 1.0), so the three v0.5-only predictions `A1893`,
`A8211` and `A8521` are confirmed as artifacts of partial GPR pruning.

The full table and threshold summaries are in
`reports/hx308-ecgsmm-v051-gpr-preserved-candidate/gene-essentiality/`; the
same gated analysis of historical v0.5 is preserved in the adjacent
`gene-essentiality-v05-reference/` directory and fails as expected.

## Numerical and biological QA

The structural bundle, infinite-pool recovery and published geckopy semantic
comparison pass. Canonical task maximization is 17/17 PASS; all 10 constructible
energy-dissipation checks report no cycle; and 4/4 independent HX-308 literature
observations pass their predeclared qualitative pathway mappings.

All 11 objective sensitivity scenarios are optimal. The point-kcat pool envelope
is `0.0007281665–0.0094605746`; the global correlated lower/upper mid-pool
envelope is `0.0005818185–0.0030551538`; and the 710-row ML-only mid-pool
envelope is `0.0028640629–0.0029331203`. All 68 endpoint tasks pass. Positive
endpoint tasks use an explicit threshold-feasibility witness, while negative
controls and carbon-recovery tasks retain objective maximization. GLPK uses
presolve, `1e-9` feasibility tolerance and dual simplex; these solver choices and
the task mode are recorded in `sensitivity_summary.json`.

## Rebuild

Run from the repository root with the `opensyn4090` Python:

```bash
python scripts/build_hx308_ecgsmm.py \
  --config config/hx308_ecgsmm_v051.json \
  --base-model models/hx308/stage1/v0.2/iHX308-GEM-v0.2-simulation-ready.xml \
  --protein-fasta /data/p232701007/projectsAgents/research/GSMM/data/raw/hx308/intake/02_genome_annotation/HX.308.pep \
  --brenda /data/p232701007/projectsAgents/research/GSMM/data/external/hx308/software/GECKO-3.2.5/databases/max_KCAT.txt \
  --ml-consensus reports/hx308-kcat-ml-v05/kcat_ml_consensus.tsv \
  --readiness reports/hx308-stage1-union/enzyme_catalog.tsv \
  --readiness reports/hx308-gpr/comprehensive-scaffold/gene_enzyme_constraint_readiness.tsv \
  --framework-registry config/hx308_ec_framework_registry.tsv \
  --output-model models/hx308/ecgsmm/v0.5.1-gpr-preserved-candidate/eciHX308-v0.5.1-gpr-preserved-candidate.xml \
  --report-dir reports/hx308-ecgsmm-v051-gpr-preserved-candidate
```

The gene-essentiality command and all structural, task, energy, sensitivity,
geckopy and independent-validation entry points are documented in
`scripts/README.md`.

## Interpretation boundary

This remains a global provisional ecGSMM. GPR semantics, software structure and
parameter provenance now pass their engineering gates, but quantitative growth,
lipid-productivity and intracellular-flux claims require matched HX-308 protein,
exchange, physiology and ideally `13C`-MFA data.
