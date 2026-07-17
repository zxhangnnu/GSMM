# iHX308 v0.2 evidence, mining, and status bundle

This bundle scores 11187 unambiguous gene--reaction pairs and all
4046 frozen v0.1 Full reactions. An additional
3715 cluster-level gene records remain explicitly
unresolved instead of being assigned to an arbitrary compartment-specific
reaction. Gene support and reaction existence are separate. A completed
no-hit source remains `completed + no_hit` but is excluded from coverage with
availability zero and no score. Unavailable structure search is
`not_run_out_of_scope + not_applicable`, also with no fabricated negative score.

The reaction status registry is provisional and non-activating. Modeling
constructs use `modeling_construct_gate.tsv`, never receive biological
reaction scores, and are closed when their role gate fails. Existing GPRs are
copied byte-for-byte; candidate inventories never invent Boolean logic.
`atomic_evidence_ledger.tsv` is the normalized foreign-key index;
`atomic_evidence_source_records.tsv` preserves raw source rows and metrics,
while `atomic_evidence_adjudications.tsv` records reaction-specific expected
targets, comparison rules, parent atoms, and support/conflict outcomes.
This normalization is lossless: the repository's plain-Git file-size policy is
a storage rule, never a reason to delete evidence, sample rows, simplify model
chemistry, or reduce numerical precision. Artifacts that genuinely require a
larger representation must use Git LFS or a deterministic rebuild path.
Rebuild with:

```bash
python scripts/build_hx308_v02_evidence.py
```
