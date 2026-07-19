# Third-party and restricted-material notices

This public tree intentionally excludes the following materials:

- DeepLoc 2.1, TargetP 2.0, SignalP 6.0i, their license files, model weights,
  installation archives, license-holder information, and per-protein outputs;
- HX308 protein sequences and other restricted or identifying raw inputs;
- entity-level crosswalks or model payloads derived from iVS1191 or iCS1079,
  whose recorded source license is CC BY-NC-ND 4.0 and does not authorize
  redistribution of adapted model content;
- local absolute paths, private environment inventories, and restricted package
  acceptance records.

The iCY1170_DHA reference is recorded as CC BY 4.0 and may be used only with
the attribution and terms documented in the repository source registries. The
absence of a third-party payload from this public tree does not change its
license.

The public v0.2 benchmark tables are aggregate in-silico results. They identify
the exact privately retained model by SHA-256 so an authorized holder can rerun
the public analysis code. They do not redistribute reaction stoichiometry,
gene-protein-reaction rules, reference-model crosswalks, or licensed predictor
outputs.

Earlier Git history on the already-public remote may contain legacy v0.1 model
payloads. This release removes them from the current tree but does not rewrite
remote history. A separate owner-approved history-remediation operation is
required if those old objects must be purged from the hosting service.
