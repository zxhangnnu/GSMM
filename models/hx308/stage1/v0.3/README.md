# iHX308 v0.3 omics-integrated candidate

This three-layer bundle is derived from the reviewed v0.2 release and integrates
the owner-scoped wild-type 48 h metabolomics and short-read transcriptomics.

- Build status: `PASS_OMICS_INTEGRATED`
- Metabolite identity changes: 2 reviewed KEGG annotations on
  existing entities only
- Transcriptomics: `reviewed_condition_evidence_tables_only`
- Network policy: no metabolite, reaction, bound, GPR, compartment, or objective
  change from v0.2

The simulation-ready layer is the primary functional and MEMOTE comparison
target. Exact RNA and metabolite abundance tables remain restricted under
`data/processed/`; tracked reports contain aggregate QA and provenance only.
The future long-read transcriptome is an independent gene-structure refinement
input and must not overwrite this frozen short-read/metabolomics evidence.
