# eciHX308 v0.4 provisional enzyme-constrained model

Status: **provisional_parameterized**
Validation: **PASS_WITH_DECLARED_GAPS**

This bundle is derived from the reviewed iHX308 v0.2 simulation-ready model.
It contains a full explicit enzyme-constraint representation with direction and
isozyme splitting, shared protein entities, GPR-derived complexes, molecular
weights from the HX-308 protein FASTA, a shared metabolic-protein pool, and
shared direction-capacity arms that retain each base reaction's aggregate bounds.

## Canonical artifact

- `eciHX308-v0.4-provisional.xml`
- Base: `iHX308-GEM-v0.2-simulation-ready.xml`
- Base size: 3,015 reactions, 2,576 metabolites, 1,648 genes
- ecModel size: 14,540 reactions, 6,664 COBRA metabolites, 1,648 genes
- Parameterized enzyme-direction-isozyme reactions: 9,291
- Shared base-reaction direction-capacity arms: 2,607
- Shared protein entities: 1,480
- GPR-derived complex parameter rows: 145

The canonical mid scenario uses an effective pool of `0.03375 g protein/gDW`.
This equals `0.15 * 0.45 * 0.50` and is a literature-bracketed assumption, not an
HX-308 measurement. Conservative and permissive scenarios remain available in
`config/hx308_ecgsmm_v04.json` and the report bundle.

## Numerical validation

The base objective is `0.5662252452469316`. The canonical mid-pool objective is
approximately `0.02281567`; conservative, mid, and permissive pool objectives are
approximately `0.00568058`, `0.02281567`, and `0.07354593`. With an effectively
unlimited protein pool the ecModel recovers the base objective within `1e-6`.
All three pool scenarios solve optimally, mapped reaction chemistry is preserved,
split objective coefficients and aggregate directional bounds are preserved, and
no protein entity is orphaned from catalytic use.

The published geckopy reader detects all 1,480 SBML `Protein` members. Its
default native protein pseudo-exchanges bypass an already explicit draw-reaction
model and therefore reproduce the unconstrained base objective; that unaligned
result is retained as a representation warning. With only those extra native
sources disabled, geckopy returns the canonical objective with an absolute
difference below `1e-15`. See `geckopy_compatibility.json`.

Readiness across the 3,015 base reactions is 364 ready, 1,499 provisional, 253
blocked, and 899 not applicable. Blocked base reactions remain in their original
unconstrained form and are listed in `blocked_parameterisation.tsv`; they are not
silently assigned a kinetic value.

## Rebuild and validate

Run from the repository root with the `opensyn4090` Python:

```bash
python scripts/build_hx308_ecgsmm.py \
  --protein-fasta /data/p232701007/projectsAgents/research/GSMM/data/raw/hx308/intake/02_genome_annotation/HX.308.pep \
  --brenda /data/p232701007/projectsAgents/research/GSMM/data/external/hx308/software/GECKO-3.2.5/databases/max_KCAT.txt \
  --readiness reports/hx308-stage1-union/enzyme_catalog.tsv \
  --readiness reports/hx308-gpr/comprehensive-scaffold/gene_enzyme_constraint_readiness.tsv
python scripts/validate_hx308_ecgsmm.py
```

External downloads are intentionally outside Git. Their exact source, version,
license, environment, and deployment status are recorded in the framework and
kcat-tool registries.

## Declared gaps

- no HX-308 total-protein measurement or absolute proteome;
- no `13C`-MFA payload registered to identifiable reaction groups;
- no independent ecGSMM phenotype validation dataset;
- unknown complex copy numbers use one copy per GPR AND leaf;
- ML kcat candidates require reaction-specific substrate/structure preparation
  and are not substituted automatically.

These gaps prevent release or biological-performance claims. The model is an
auditable engineering scaffold for subsequent calibration and validation.
