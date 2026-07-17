# PUFA synthase representation decision

## Current Stage-1 choice

All 78 iVS1191 detailed PUFA mechanism reactions are retained as a computational decomposition of one processive PfaABC synthase. Each receives `A1592 and A1593 and A1117` as a system-level knockout gate. This is supported independently of the old template gene names by curated near-neighbour full-length homology, Aurli RBH, the HX locus/domain architecture and targeted gene-model audit. The rule means that disrupting any core Pfa subunit disables the processive system; it does not claim which subunit/domain directly catalyses each elementary step.

A4585 is represented only by the separate, balanced apo-ACP to holo-ACP activation reaction `AUR1141` and its dependency metadata. It is not a fourth product-level AND subunit.

A1593 and A1117 use the frozen parent gene IDs; their extended candidate sequences remain traceable metadata aliases pending read/transcript validation and do not enter the SBML gene namespace.

## Future lumped alternative

A product-level DHA/EPA/DPA formulation may be added only after deriving a net reaction from verified branch stoichiometry, checking atom/charge and NADPH/CO2/water accounting, and deciding which ACP state is catalytic. The model must then use an exclusive representation mode: either the validated detailed mechanism or the lumped product reactions. The lumped reactions must not be active in parallel with the 78 detailed steps, because that would duplicate PUFA flux and create a bypass. No lumped reaction is added in this change.

## Evidence required to upgrade the system-level gate to domain-specific elementary-step attribution

The current 78 system-level GPRs already provide correct PfaABC knockout gating for the processive pathway. Upgrading any step to claim a particular subunit/domain directly catalyses it requires read/transcript validation of the extended A1593 and A1117 gene models; active-site/domain mapping that assigns KS, KR, DH/isomerase, ER, transferase and product-release activities to specific Pfa subunits; validation of ACP intermediate structures and branch stereochemistry; and either curated near-neighbour biochemistry/genetic perturbation or HX-specific experimental support. A balanced net reaction would additionally require verified NADPH, CO2, water, ACP-state and product-release stoichiometry.
