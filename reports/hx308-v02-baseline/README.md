# iHX308 v0.2 Step 0/1 baseline

This directory is a generated, source-backed baseline; it is not a v0.2 model release. Rebuild it with `python scripts/build_hx308_v02_baseline.py`.

## Frozen result

- Full GENRE: 4,046 reactions.
- Simulation-ready GEM: 2,988 reactions.
- v0.1 high-confidence GEM: `not_applicable` because no such artifact exists.
- Unaccepted decisions: 1,058; unresolved retained: 1,052.
- Priority queue: P0 497, P1 893, P2 467, P3 289, P4 1,900.
- Tasks: 10 PASS, 0 FAIL, 7 NOT_CONFIGURED, 0 ERROR.

The Full static classification contains 160 ordinary mass-unbalanced and 265 charge-unbalanced reactions; most are inactive retained candidates and are therefore distinct from simulation-ready MEMOTE failures. The original source model annotation is absent for 2,095 reactions; these are labeled `iHX308_v0.1_bundle_unattributed` rather than assigned a guessed source.

P0 is derived from the exact v0.1 MEMOTE 0.17.0 reaction lists (mass-balance failure, stoichiometrically balanced cycles and erroneous energy cycles) plus direct reaction targets of configured, required v0.1 tasks. Target-metabolite neighbors and reactions merely mentioned in task details remain separately labeled and are not automatically promoted. Blocked status is retained as a separate diagnostic rather than automatically promoted to P0. P1 is generated from the versioned target-module rules in `config/hx308_v02_priority_rules.tsv`.

## Limits

The two SBML files are materialized and match the v0.1 manifest, but final canonical SBML revalidation remains blocked until a Git LFS client is available. Long-read transcriptome and lipidomics inputs are not frozen; their arrival triggers versioned follow-up builds and must not overwrite this baseline.
