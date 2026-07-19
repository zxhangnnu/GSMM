# iHX308 v0.2 public release record

The complete iHX308 v0.2 three-layer bundle is published in the adjacent
[`v0.2/`](../v0.2/README.md) directory as canonical SBML plus JSON and MAT
interoperability formats. `manifest.json` records the public canonical hashes.

The project owner classifies iHX308 as an independently curated HX308 model:
it uses a distinct HX308 gene set, integrates several reference models and
public biochemical databases, and applies HX308-specific evidence and manual
adjudication. Reference models remain attributed; their original payloads are
not redistributed as part of this release.

Before publication, machine-specific absolute path prefixes were converted to
repository-relative evidence references. This changed the JSON/XML byte hashes
but did not change reaction sets, metabolite sets, genes, stoichiometry, bounds,
objectives or GPRs. XML/JSON/MAT semantic identity and positive simulation-ready
growth were revalidated after normalization.

DeepLoc, TargetP and SignalP license files, installers, weights and license-holder
information are excluded. No scientific information was deleted to meet a file
size threshold, and the repository does not impose a 10 MiB model limit.
