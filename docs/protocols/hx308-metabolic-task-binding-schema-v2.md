# HX308 metabolic-task binding schema v2

This schema extends the Stage 1 task binding without changing the meaning of
existing v0.1 rows. Missing v2 fields are read as empty, so the frozen v0.1
suite remains reproducible. A ready v2 binding may use the following fields:

| Field | Encoding | Solver effect |
| --- | --- | --- |
| `required_reaction_ids` | Semicolon-separated reaction IDs | Every listed reaction receives a positive lower bound equal to the task threshold in the same target solve. |
| `forbidden_reaction_ids` | Semicolon-separated reaction IDs | Every listed reaction is fixed to `0,0`. |
| `forbidden_uptake_ids` | Semicolon-separated exchange reaction IDs | Only the uptake direction is closed; secretion remains available. Non-exchange IDs are errors. |
| `net_product_ids` | Semicolon-separated metabolite IDs | A task-only demand is created for each metabolite and constrained to at least the task threshold. |
| `carbon_recovery_rule` | Strict JSON object described below | Adds lower and upper linear carbon-recovery constraints linking the declared input uptake to declared net-product demands. |

`required_reaction_ids` uses the canonical positive direction. Reactions whose
accepted biological direction is reverse must first be canonicalized by the
reaction registry; a task binding must not encode direction by relying on an
unreviewed negative flux.

The carbon rule has exactly five keys:

```json
{
  "input_reaction_id": "EX_palmitate_e",
  "input_carbon": 16,
  "product_metabolite_carbons": {"accoa_c": 2},
  "minimum_fraction": 1.0,
  "maximum_fraction": 1.0
}
```

Every carbon-rule product must also occur in `net_product_ids`. The input must
be a single-metabolite exchange with coefficient exactly `-1` or `+1`, and it
cannot also be a forbidden uptake. This unit-coefficient rule prevents hidden
rescaling of the declared carbon count. Carbon counts must be positive
integers, the condition-controlled input exchange must have uptake capacity,
and finite fractions must satisfy `0 <= minimum <= maximum <= 1`. Unknown or
duplicate JSON keys at any nesting level and non-standard non-finite values are
rejected; ordinary solver feasibility tolerance applies only after the rule
has passed parsing.

Each target is solved in a fresh context copied from the condition-controlled
task model. Required/forbidden constraints, temporary demands and carbon rules
are reapplied for that target and rolled back afterward. Consequently one
target's demand cannot satisfy or perturb another target, and no task-only
reaction or constraint is written into a canonical model.

The result table repeats the binding fields and records a deterministic
`target_results_json` array containing objective flux, solver status, required
and forbidden reaction fluxes, forbidden uptake, net-product demand flux and
carbon recovery for each independently solved target. A missing ID, malformed
rule, ambiguous exchange, non-optimal solve or contradictory required/forbidden
set is an `ERROR`, never a biological zero-flux pass.
