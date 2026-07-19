# HX-308 v0.3 omics benchmark

This report freezes the v0.2 comparator before any v0.3 model change. The
benchmark uses only exact KEGG compound identities from the owner-scoped A-group
metabolomics derivative. The full compound-level mapping remains restricted
under `data/processed/` and is not committed.

## v0.2 baseline

- Distinct KEGG compound candidates: 425
- Simulation-ready exact matches: 200/425
  (47.1%)
- Best level-1 matches: 184/
  298 (61.7%)
- Best level-2 matches: 16/
  126 (12.7%)
- Simulation-ready MEMOTE: 0.913686685419
- Required metabolic tasks: 17/
  17 PASS
- Operational energy-cycle screen: PASS

## v0.3 non-regression gates

The v0.3 simulation-ready model must keep MEMOTE at or above
`0.913686685419`, retain all
17 required task passes and the operational energy
screen, and retain at least 200 exact KEGG identity
matches. Better exact identity coverage is useful only when supported by a
reviewed identity correction or addition; unmatched observations never authorize
reaction gap filling. Relative peak intensity does not define direction,
concentration, flux, compartment, or thermodynamic bounds.

RNA expression concordance will be added after standard counting and library
QC. Until then this is a frozen v0.2 baseline, not evidence that v0.3 has already
improved.
