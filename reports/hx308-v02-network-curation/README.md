# iHX308 v0.2 network-curation checkpoint

This bundle resolves the first targeted Step 7--9 cases before any three-layer
model is written. It validates 2 public-reference alignments,
records 10 gene--reaction corrections, adjudicates
5 existing reactions, and defines a balanced 30-reaction
C16-to-acetyl-CoA peroxisomal beta-oxidation design.

The key correction is explicit: A8249 is listerin, not a membrane desaturase.
A7740 is a candidate for C16 delta-9 activity based on a high-identity, full-length
match to functionally verified T66Des9, but that evidence is not extrapolated
to C18 delta-9 or omega-6 activity. AUR0732 is reversed for PSS2 synthesis and
restricted to the ER multipass PSS-family candidate A6271. Both corrected GPRs
remain formally incomplete, localization-conflicted, zero-bound candidates.
The canonical C18 delta-9 chemistry is retained closed because no
substrate-specific HX308 GPR has been established.

The peroxisomal design has explicit entry, activation, seven complete
oxidation/hydration/dehydrogenation/thiolysis rounds, no shortcut, no sink, and
mass/charge-balanced formulas. Its transport entry is an explicit orphan
mechanism supported by a close-strain model plus an independent oleaginous
yeast model; no transporter gene is fabricated. Balanced chemistry and a
non-empty candidate GPR never imply GPR acceptance. All 30 new reactions are
`Candidate + inactive_retained`: formal gene/reaction scores, chain-specific
substrate adjudication, the transport orphan rule, and model-level network
safety remain open before any canonical activation. Their executable bounds
are fixed at `0,0`; `design_direction=forward_irreversible` records chemistry
orientation without opening model flux.

No HX308 sequence string or licensed software asset is present in this bundle.
Only local sequence hashes and public-reference identifiers/derived alignment
metrics are frozen.

Rebuild with:

```bash
python scripts/build_hx308_v02_network_curation.py
```
