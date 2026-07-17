# iHX308 v0.2 lipid/terpenoid blueprint and chemical crosswalk

This bundle freezes Step 3 and Step 4 of the v0.2 protocol. It contains
20 lipid-scope entries, 32 lipid blueprint steps,
9 terpenoid steps, and entity-level crosswalks for
13 QA-eligible reference artifacts.

No HX308 lipidomics input is frozen. Therefore all exact task lipids are marked
`reference_defined_task_species` or `hypothesis`; none are called measured.
The old generic TAG/DAG/PA pools remain class-level candidates and cannot satisfy
an exact task. Positional-isomer and generic-pool links have dedicated statuses,
appear in the conflict ledger, and never enter an exact reaction signature. n-3
and n-6 DPA are separate canonical scope entries.

Crosswalk priority is structure, ChEBI, MetaNetX, Rhea, KEGG, BiGG, then a
low-confidence formula/charge/compartment/name fallback. Direction and boundary
semantics are audited independently. Excluded phototrophic entities never enter
the crosswalk, and every eligible reference entity reconciles independently as
exact, positional/stereo-ambiguous, generic-pool, compartment-unresolved,
conflicted, unmapped, or excluded.

Rebuild with:

```bash
python scripts/build_hx308_v02_blueprint.py
```
