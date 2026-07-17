# iHX308 v0.2 priority gap casebook

This casebook indexes every P0/P1 gene--reaction candidate in
`gene_mining_candidates.tsv`. A missing structure, HMM, genome-alignment, or
omics source is recorded as unavailable and blocks promotion; it is never
treated as biological no-support. Pfa/FAS gene-model findings are frozen in
`gene_model_repair_candidates.tsv`, while incomplete mandatory complexes and
transport candidates remain blocked in their dedicated ledgers.

The current evidence pass is deliberately non-activating. Scores rank manual
review; canonical model membership and bounds are decided in the later model
registry build after chemistry, direction, compartment, transport, complex,
and network-safety gates.
