# Strict B-supported GPR decisions

This is a specificity-first Stage-1 decision layer on iVS1191 reaction IDs. Accepted rows passed unique three-model chemistry mapping, identical iCS/iCY Boolean topology and leaves, unique high-coverage RBH, independent HX KO support, cytosolic localization conflict checks, and gene-integrity checks.

No lipid reaction is bulk accepted. PUFA/FAS/ELO/DES/TAG/phospholipid/lipolysis/beta-oxidation and broader lipid-name matches remain in `lipid_manual_review.tsv`; PfaABC product logic remains separate from PPTase.

`accepted` means eligible for this draft builder only. Every row is labelled `Codex_stage1_evidence_review_pending_owner` and still requires the project owner's decision plus independent review before release acceptance. Exact/partial eggNOG agreement adds evidence only; an unresolved disjoint KO conflict downgrades the whole proposed GPR.

The real draft `iHX308_GEM_v0_1_strict_B_draft` was built with 43 accepted GPR reactions and passed structural QA; current-input validation is `PASS_current_inputs`.
