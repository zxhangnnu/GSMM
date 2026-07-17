# HX-308 GPR completion methods and OrthoFinder decision

Date checked: 2026-07-17

## Decision

Use **OrthoFinder 3.1.5** now as an independent orthogroup/paralog evidence layer. It is a local protein-FASTA workflow, complements the existing pairwise RBH, eggNOG-mapper, KOfam and InterPro evidence, and can expose plausible HX-308 paralogs missed by one-best-hit transfer. Its output is admitted only to a separate confidence-2 high-recall draft; it does not set `curated_flag=true`.

Do not treat any single reconstruction package as a GPR truth source. The systematic tool assessment found material differences among automated reconstructions and showed that close, high-quality templates improve performance. The practical HX-308 strategy is therefore evidence union plus explicit adjudication, with especially strict review of protein complexes, transporter families and lipid substrate specificity.

## Method comparison

| Method | Current/checked implementation | Useful output for HX-308 | Main advantage | Main limitation for this project | Decision |
|---|---|---|---|---|---|
| OrthoFinder | v3.1.5, local CLI; repository license is GPL-3.0, while its `pyproject.toml` says LGPL-3.0-only (upstream metadata inconsistency retained in the manifest) | Orthogroups, pairwise orthologue sets, paralog-expanded families, gene trees | Protein-only, reproducible and independent of current annotations | The present two-proteome run cannot support a robust rooted multi-species phylogeny; paralogs can differ in substrate or compartment | **Run now**; small-family single/OR rules only |
| OMA standalone | official documentation checked at v2.7.0; MPL-2.0 | Pairwise orthologs, OMA groups, HOGs/OrthoXML and GO propagation | Conservative orthology framework and standards-friendly output | All-v-all Smith-Waterman is heavier; reliable HOG interpretation benefits from several close species and an informed root/outgroup | Next orthology cross-check after assembling 4–8 close stramenopile proteomes |
| RAVEN | official GitHub release v2.11.1 (2026-04-19); MATLAB; GPL-3.0 | Homology-derived model from close templates, KEGG/MetaCyc reconstruction, gap filling and QC | Mature GEM reconstruction/analysis toolbox | Homology route requires template protein identifiers/sequences and MATLAB; current Python ledger already exposes three template transfers and the T66 sequence mapping is incomplete | Retain as later whole-model cross-check, not a new evidence source today |
| MetaDraft | official release 0.9.5; Python/Qt/CBMPy; GPL-3.0 | User-prioritized multi-template draft, GPRs and SBML L3 FBC/Groups/COMBINE output | Transparent template selection and standards-oriented export | GUI/legacy runtime; template metaproteome sequences are needed for a fair run and are incomplete for all current model IDs | Do not deploy until template sequence provenance is complete |
| merlin | merlin4 publication/software; Java GUI, GPL family license reported by the project | De novo and template-assisted enzyme/reaction annotation, transport curation, manual review | Integrated reconstruction and curation workflow | Interactive/service-heavy and KEGG-centered; it would largely repeat the already completed full-proteome KOfam, eggNOG and InterPro pass | Use only as a later independent reconstruction audit |
| eggNOG-mapper | project run: v2.1.15 with eggNOG 5.0.2 | Orthology-restricted functional annotation, KO/EC/GO labels | Whole-proteome, broad taxonomic annotation already integrated | Orthology-based function is not proof of exact reaction, substrate, compartment or complex membership | Keep as the main broad functional layer; do not count it twice as a new method |

## Primary and official sources

- OrthoFinder official repository and releases: <https://github.com/OrthoFinder/OrthoFinder>. Method papers: Emms & Kelly 2015, <https://doi.org/10.1186/s13059-015-0721-2>; Emms & Kelly 2019, <https://doi.org/10.1186/s13059-019-1832-y>. The installed v3 help also cites the 2025 preprint <https://doi.org/10.1101/2025.07.15.664860>.
- OMA standalone documentation: <https://omabrowser.org/standalone/>. Primary standalone paper: Altenhoff et al. 2019, <https://doi.org/10.1101/gr.243212.118>.
- RAVEN official repository and documentation: <https://github.com/SysBioChalmers/RAVEN>, <https://sysbiochalmers.github.io/RAVEN/doc/core/index.html>. RAVEN 2 paper: <https://doi.org/10.1371/journal.pcbi.1006541>; original fungal reconstruction paper: <https://doi.org/10.1371/journal.pcbi.1002980>.
- MetaDraft official site and user guide: <https://systemsbioinformatics.github.io/cbmpy-metadraft/>, <https://systemsbioinformatics.github.io/cbmpy-metadraft/userguide/metadraft-user.html>. Release 0.9.5 record: <https://doi.org/10.5281/zenodo.4291058>.
- merlin and merlin4 primary papers: <https://doi.org/10.1093/nar/gkv294>, <https://doi.org/10.1093/nar/gkac459>. Project documentation: <https://merlin-sysbio.org/documentation/>.
- eggNOG-mapper v2 paper: <https://doi.org/10.1093/molbev/msab293>; official repository: <https://github.com/eggnogdb/eggnog-mapper>.
- Cross-tool reconstruction benchmark: Mendoza et al. 2019, <https://doi.org/10.1186/s13059-019-1769-1>.

## Admission policy for orthology-derived GPRs

1. Match an exact Aurli1 template GPR leaf to an OrthoFinder-reported group.
2. Permit direct draft integration only when the template is a single-enzyme or OR-only rule and the group contains at most five Aurli1 and five HX-308 proteins.
3. Add accepted HX-308 paralogs as OR alternatives at confidence 2 and keep `curated_flag=false`.
4. For AND-containing templates, emit leaf-level evidence but preserve the original Boolean AST. Do not invent a complete complex from a family match.
5. Keep the 114 manually adjudicated lipid GPRs unchanged. All fatty-acid/PUFA paralog additions require domain architecture, catalytic motif, localization and substrate review.
6. Preserve the original high-recall ledger and write the OrthoFinder result to a separate file.

## Result and next action

The two-proteome run grouped 19,302 of 24,185 proteins into 8,325 orthogroups; 8,024 groups contained both proteomes and 7,028 were single-copy orthogroups. The conservative integration adds 13 HX-308 genes, changes 175 template reaction records across 113 reaction clusters, and raises reaction clusters with any draft GPR from 2,347 to 2,349. The two newly covered clusters are the genuine coverage increment; the other 111 changed clusters are added isoenzyme/paralog alternatives.

Final integration uses two machine-readable layers. The active formal SBML layer contains 1,563 of the 1,657 authoritative OrthoFinder/template genes; all 1,657 remain in the formal-or-candidate evidence layer. Disabled chemistry, incomplete complexes and Pfa/FAS reaction-granularity conflicts have no formal Boolean GPR. Their candidate genes remain traceable in the ledger and reaction annotations. `proposed_gpr` records a source proposal only where its Boolean interpretation is meaningful; `final_gpr` is populated only when it is identical to the adopted SBML rule.

The next orthology step should add several close Labyrinthulomycete/stramenopile proteomes and run both OrthoFinder and OMA HOG comparison. That will distinguish lineage-specific duplications from broad family membership more reliably than the current two-proteome analysis.
