# HX-308 v0.3 omics benchmark

This benchmark compares the immutable v0.2 model with the current v0.3
wild-type 48 h omics candidate. The full compound-level mappings remain under
`data/processed/` and are not committed.

## Simulation-ready comparison

| Gate | v0.2 | v0.3 candidate | Result |
|---|---:|---:|---|
| Exact KEGG identities | 200/425 | 202/425 | PASS |
| Level-1 exact identities | 184/298 | 186/298 | PASS |
| MEMOTE | 0.913686685419 | 0.913687992485 | PASS |
| Required tasks | 17/17 | 17/17 | PASS |
| Energy-cycle screen | PASS | PASS | PASS |

## Interpretation

The candidate adds two reviewed KEGG identities to chemical entities already
present in v0.2. Reactions, metabolites, bounds, GPRs, compartments, and the
objective are unchanged. Relative peak intensity is not used as flux,
direction, concentration, or thermodynamic evidence, and unmatched peaks do
not authorize gap filling.

Short-read transcriptomics passed the declared condition-evidence gate with QC
caveats and is linked as soft gene/reaction expression support only. It does not
close reactions or constrain bounds or fluxes. The long-read transcriptome can
later refine gene models without changing this frozen short-read/metabolomics
intake.
