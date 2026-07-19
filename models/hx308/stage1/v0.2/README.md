# iHX308 v0.2 three-layer model bundle

Public release status: **RELEASE_READY**. The project owner classifies iHX308 as
an independently curated, multi-reference HX308 reconstruction and authorizes
distribution of this complete bundle. DeepLoc, TargetP and SignalP license files,
installers, weights and license-holder information are not part of the bundle.

Before public release, machine-specific absolute path prefixes in evidence
annotations were converted to repository-relative references. This normalization
does not alter model chemistry, bounds, objectives, GPRs or layer membership.

Current bound-QA status: **RELEASE_READY**. The bundle contains 27 newly
added balanced PBOX reactions and reuses three exact existing reactions instead
of duplicating chemistry. Evidence grade and simulation state remain independent:
Candidate reactions may be active only after formal reaction scoring, explicit
chemistry, direction, compartment, strict metabolic-task, and network-safety
decisions. This topology-completion rule does not silently upgrade evidence or
claim strict orphan support. Every unresolved PBOX enzyme/transporter GPR is
empty and remains marked applicable/incomplete. The high-confidence layer remains
intentionally strict and reports capability loss rather than gap filling.

The final annotation pass propagates public identifiers only through exact
MetaNetX identities, unique exact InChIKey-to-MNXM identities, unanimous resolvable
primary-public-xref-to-MNXref identities, exact InChIKey-to-PubChem lookups, shared EC
numbers, and Rhea's own Reactome cross-references. Mechanically unambiguous legacy
namespace strings are normalized only when their original values are retained in
an appropriate or `hx308.legacy` namespace. The pass also classifies post-build
PBOX entities with their actual SBO roles. No reaction, metabolite, gene,
chemistry, bound, GPR, or layer membership is removed or changed, and homolog
accessions are never asserted as accessions assigned to HX308 genes.

The canonical SBML files are the source for the JSON and deterministic-header
MAT derivatives. `model_membership_registry.tsv` is the single membership
registry. Legacy COBRA groups are preserved in deterministic
`model_group_registry.tsv` instead of embedding unordered set iteration in the
SBML Groups package. `model_layer_invariants.json` verifies set inclusion,
chemistry, GPR AST, and bounds consistency. Full and simulation-ready models
must pass all 17 release tasks; MEMOTE results are accepted only when bound to
the exact current SBML hashes.

The simulation-ready SBML is immediately executable with its reviewed 42-exchange
`HX308_seed_v2` default medium:

```python
from cobra.io import read_sbml_model

model = read_sbml_model("models/hx308/stage1/v0.2/iHX308-GEM-v0.2-simulation-ready.xml")
solution = model.optimize()
assert solution.status == "optimal" and solution.objective_value > 1e-6
print(solution.objective_value)
```

The manifest records the original accepted build command and exact input hashes.
That complete evidence-assembly workflow depends on HX308 sequence-derived and
licensed-tool inputs that are intentionally outside the public tree. The
released SBML can be loaded directly for simulation, and the public benchmark
scripts verify its canonical hash before analysis.
