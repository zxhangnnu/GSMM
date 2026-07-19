# 0002: iHX308 v0.2 public model classification

- Status: accepted by project owner
- Date: 2026-07-19

## Decision

iHX308 v0.2 is classified as an independently curated, multi-reference HX308
genome-scale metabolic model and is authorized for public distribution under
the repository's model/data terms.

The decision is based on the model's distinct HX308 gene set, integration of
multiple reference models and public biochemical databases, HX308-specific
annotation and localization evidence, explicit conflict handling, manual GPR
and network adjudication, and independent QA/benchmarking. Reference models are
sources and comparison points; their original payloads are not release
artifacts.

## Publication boundary

Publish the complete v0.2 SBML/JSON/MAT model bundle, registries, aggregate QA
and benchmark results. Do not publish DeepLoc, TargetP or SignalP license files,
installers, weights, license-holder information, HX308 sequences or machine
absolute paths.

## Consequences

Reference provenance and attribution remain in the model and documentation.
Path normalization may change byte hashes but must not change reaction sets,
metabolites, genes, stoichiometry, bounds, objectives or GPRs. Every normalized
format must be revalidated before release.
