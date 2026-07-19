# HX308 common-media growth panel

This report screens **31 named media** across aerobic, anoxic,
strict carbon-free and strict nitrogen-free variants (124 solves).
The exact public simulation-ready model is identified by SHA-256
`47d605465865ca7181bd8b63674f5e8585a491879abb262f83d199f6356354b6`.
The model payload is published under `models/hx308/stage1/v0.2/`;
`media_predictions.tsv` is the aggregate prediction table.

`biomass_flux_model_units` is a model objective under finite assumed uptake caps.
It is **not** a calibrated measured growth rate in h^-1.  Compare media using
`relative_to_reference` only within this panel.  Complex recipes use explicitly
bounded ingredient proxies.  BG-11 and f/2 require light, but this heterotrophic
HX308 model has no photon exchange; their rows are marked `LIGHT_INPUT_UNMAPPED`.
TAP can only test its acetate-supported heterotrophic component.

Use `minimal_experimental_panel.tsv` for a low-burden eight-condition first validation and fill
`experimental_validation_template.tsv` without uploading sequences or restricted
software/data.
