# HX-308 Stage 1.1 chemistry-repair QA

This directory binds QA evidence to
`iHX308-GEM-v0.1-chemistry-repair-simulation-ready.xml`, SHA-256
`45b1161cea932e305316bd08378101e20ca7c3b6497cbfed172cdc247281e51b`.

## Results

- simulation-ready model: 2,988 reactions, 2,553 metabolites, 1,650 genes;
- SBML/FBC round trip: PASS, zero libSBML errors, zero changed GPRs;
- configured metabolic tasks: 10 PASS, 0 FAIL, 7 NOT_CONFIGURED;
- MEMOTE 0.17.0: 0.895874 (89 passed, 118 failed, 11 skipped);
- MEMOTE consistency section: 0.953460;
- stoichiometric consistency: PASS;
- reaction charge balance: PASS;
- reaction mass balance: 7 active failures remain.
- MNXref 4.5 exact-identifier audit: 1,058/1,058 rows emitted; 25 exact
  undirected equation matches, 66 equation mismatches, and no direction or
  bounds inferred.

The overall project gate remains INCOMPLETE because seven required custom
tasks are not configured and active mass-balance, biomass, network-connectivity
and annotation gaps remain. MEMOTE is an informational structural score, not a
substitute for phenotype, lipid-pathway or energy-cycle validation.

The full 1,058-row repair decisions and repaired GENRE/GEM artifacts are
generated under `data/processed/hx308/model/stage1_chemistry_repair/` by
`scripts/repair_hx308_stage1_chemistry.py`.
