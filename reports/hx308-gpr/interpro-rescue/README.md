# Full-proteome InterPro metabolic universe and GPR rescue

All **9,326** HX-308 proteins were audited. The candidate universe contains **5,007 genes** across identifier, eggNOG, reviewed-homology, InterPro and reference-orthology dimensions. `metabolic_candidate_universe.tsv` separates genes already linked to the reference scaffold from specific reaction chemistry absent from all three references and family-level candidates whose chemistry is still unknown. The full-KO union identifies **981 KEGG reactions across 759 genes** outside all three reference models; **652** of those genes also have catalytic or transport InterPro evidence. These are a missing-chemistry queue, not silently accepted reactions.

Enzyme-constraint readiness is explicit per gene: **192** genes are linked to an accepted Stage-1 GPR with predicted compartment and no current gene-model risk; all others remain blocked by gene-model review, GPR/reaction acceptance, or reaction-level discovery.

The GPR rescue audit rechecked **1,214** unresolved original OR branches plus unaccepted single-leaf reactions. It produced **15** reaction-level proposals and **0 automatically accepted decisions**. This is intentional: InterPro is a corroborating dimension, not a substrate/compartment/Boolean assignment. Proposals retain manual review state.

No lipid override, PUFA synthase rule, Pfa dependency or reaction chemistry was modified.
