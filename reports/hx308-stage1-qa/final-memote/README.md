# HX-308 comprehensive Stage 1 MEMOTE

MEMOTE 0.17.0 completed successfully against the frozen comprehensive simulation-ready model (SHA-256 `8f240c168da51c3a7e6c313b8544f57e4c6f6f3bb695835695db0c37d9564f6e`). The total score is **0.708706311628**. The five reported section scores are consistency 0.501520, metabolite annotation 0.550180, reaction annotation 0.735891, gene annotation 0.333333, and SBO annotation 0.981543.

The test ledger contains 80 passed, 126 failed and 12 skipped entries. The overall project gate is **INCOMPLETE**, not PASS: all MEMOTE artifacts and the SBML round-trip pass their provenance gates, but no individual MEMOTE failure has been waived and seven required HX-specific metabolic tasks remain unconfigured.

Important raw failure fractions include blocked reactions 0.475037, dead-end metabolites 0.057237, orphan metabolites 0.050633, mass-balance failures 0.091912, charge-balance failures 0.075226, missing metabolite formulae 0.030820, reactions without GPR 0.350717, and transport reactions without GPR 0.624441. The GPR fractions intentionally count only formal SBML GPRs; disabled candidate genes remain in the reconstruction ledger and are not presented to MEMOTE as adopted Boolean rules. Six MEMOTE energy-carrier checks fail. These are repair targets, not accepted exceptions. The separate project-specific closed-uptake ATP/NADH/NADPH/biomass controls pass, but they do not use identical definitions and therefore do not waive the MEMOTE results.

Artifacts:

- `memote.html`: complete human-readable report;
- `memote.json.gz` and `memote.scored.json.gz`: machine-readable raw and scored results;
- `memote_scorecard.tsv`: flattened per-test ledger;
- `run_metadata.json`: command, versions, hashes and total score;
- `qa_gate.json`: combined SBML, MEMOTE and custom-task gate.
