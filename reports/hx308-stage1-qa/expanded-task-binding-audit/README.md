# Expanded draft Stage 1 task-binding audit

The 13 formerly unconfigured tasks were checked against exact reaction/metabolite IDs and compartments in model `iHX308_GEM_v0_1_simulation_ready_draft` (SHA-256 `8f240c168da51c3a7e6c313b8544f57e4c6f6f3bb695835695db0c37d9564f6e`).

Four no-substrate controls are now executable: ATP maintenance `AUR0416`, cytosolic `nadh[c]`, cytosolic `nadph[c]`, and draft biomass reaction `biomass`. The scaffold forces `AUR0416 >= 9.9`, so each no-substrate diagnostic explicitly changes only that lower bound to zero. Otherwise the closed-uptake model is infeasible; the runner now reports non-optimal solves as errors instead of interpreting them as zero flux. All four controls solve optimally at zero flux. This does not validate the provisional iVS1191-derived biomass composition.

DHA and EPA are now executable as exact cytosolic metabolite-demand tasks under the routinely used, already mapped `HX308_seed_v2` condition. Both solve with positive flux. These are qualitative pathway-feasibility checks under finite conservative exchange bounds, not quantitative titer or yield predictions.

Four synthesis/biomass tasks with candidate metabolite IDs remain `NOT_CONFIGURED`: biomass precursors lack an HX-measured biomass equation and defined minimal medium; TAG uses a generic R-group pool; DPA lacks curated isomer identity; and the representative fatty-acid set is only inherited from the provisional biomass equation and includes that unresolved DPA target.

The three degradation tasks remain `NOT_CONFIGURED`. The scaffold contains compartment-specific internal steps and transport candidates, but no explicit net fatty-acid degradation, peroxisomal beta-oxidation, or mitochondrial beta-oxidation task reaction spanning substrate entry through declared products. No internal step was substituted for a net task.

Across all 17 Stage 1 tasks, the runner reports 10 PASS, 0 FAIL, and 7 NOT_CONFIGURED; the required gate remains INCOMPLETE. See `binding_audit.tsv` for exact equations, formulas, compartments, pathway context, and per-task gaps.
