# HX-308 transport and complex GPR completion

## Executed baseline

The current executable triage is `scripts/triage_hx308_transport_complex_gprs.py`. It joins the 297 exact TCDB-accession candidates to the 9,326-protein TMbed/WoLF PSORT table and the comprehensive simulation-ready model, emits a local-only TranSyT FASTA, and creates a separate queue for incomplete AND complexes.

Current result:

- 1,855 HX proteins have at least one TMbed membrane segment; 1,430 are multipass.
- 297 genes have an exact supplier-accession hit in the frozen TCDB snapshot; 103 also have TMbed membrane topology.
- 107/297 TCDB genes already occur in the active formal model GPR layer.
- 47 topology-supported genes absent from the formal model layer are the first local TranSyT queue. They are **candidates, not accepted GPRs**: the present TCDB table lacks controlled substrate, membrane, coupling ion and reaction identity.
- 47 additional absent primary-active candidates require permease/ATPase complex resolution; a soluble ATPase subunit must not be rejected merely for lacking a TM helix.
- 13 incomplete-complex template records in 12 reaction clusters remain blank-GPR repair items. No missing AND leaf was converted into an OR isoenzyme.
- New transport GPRs accepted automatically: 0. New complex GPRs accepted automatically: 0. This is the defensible result until substrate/mechanism or every required complex leaf is resolved.

Outputs are under `reports/hx308-gpr/transport-complex-completion/`:

- `transport_candidate_triage.tsv`
- `transyt_priority_candidates.faa`
- `incomplete_complex_queue.tsv`
- `summary.json`

## Tool choice and deployment boundary

TranSyT is the primary transport-reaction generator because it maps TCDB evidence to reaction equations using ModelSEED, MetaCyc, KEGG and BiGG context, rather than treating a TC family name as a reaction. The official code checkout is frozen locally at commit `6dca6d1ff9142eda4e55b80c19889b51017ef65a`; the paper reproduction repository is frozen at `ba2ac8a7ec3c1bc17349d752b27ccaf99071b09e` (MIT). The current runner is not executed because the repository requires Maven/Java 11 plus project/server dependencies that are not installed, and no authorization was given to upload HX sequences to the web service. See the [TranSyT paper and availability statement](https://pmc.ncbi.nlm.nih.gov/articles/PMC10444967/) and [official TCDB downloads](https://saierlab.biosci.ucsd.edu/download/).

DeepLoc 2.1 is the preferred second localization vote for this eukaryote because it predicts multiple compartments and membrane association. Its web server allows 500 sequences per job, while the portable package requires institutional acceptance of a research-only academic license; therefore Codex cannot accept the license for the owner. TargetP 2.0 is useful specifically for mitochondrial/secretory N-termini and SignalP 6.0 for secretion, but their portable-use boundaries likewise require respecting DTU terms. Existing WoLF PSORT plus locally run TMbed remain the reproducible baseline. See [DeepLoc 2.1](https://services.healthtech.dtu.dk/services/DeepLoc-2.1/), [TargetP 2.0](https://services.healthtech.dtu.dk/services/TargetP-2.0/), and [SignalP 6.0](https://services.healthtech.dtu.dk/services/SignalP-6.0/7-Portable.php).

For complexes, the evidence order is: exact reaction-template Boolean AST and orthology; KEGG MODULE completeness; orthology to experimentally curated yeast/protist complexes in Complex Portal; then domain/structure predictions as supporting evidence. Complex Portal provides curated components, stoichiometry and evidence in downloadable formats, but does not directly cover HX-308. CORUM 5.0 is mammalian-only and therefore is not a primary transfer source. [Complex Portal documentation](https://www.ebi.ac.uk/complexportal/documentation), [KEGG MODULE](https://www.genome.jp/kegg/module.html), and [CORUM 5.0](https://mips.helmholtz-muenchen.de/corum/) define those scopes.

DeepFRI can provide GO/EC support from sequence/contact maps and is BSD-3-Clause, but it must remain a score-only rescue because a GO/EC prediction does not establish substrate, membrane, coupling or complex Boolean logic. It is not installed into the production environment in this pass. See the [official DeepFRI repository](https://github.com/flatironinstitute/DeepFRI).

## Admission workflow

For each of the 47 local TranSyT priority proteins:

1. Run TranSyT locally against the frozen HX FASTA and record tool/database versions.
2. Normalize substrate to ChEBI/ModelSEED/model metabolite IDs; reject generic “ion/drug/metabolite” descriptions from automatic admission.
3. Require an explicit membrane pair (plasma, mitochondrial, peroxisomal or ER), mechanism (uniport/symport/antiport/ABC/channel), and coupling species/stoichiometry.
4. Cross-check TMbed topology plus DeepLoc/TargetP/SignalP when licensed results become available. Localization is a consistency gate, not proof of substrate.
5. Reconcile the equation to Rhea/ModelSEED/MetaNetX, check mass/charge, and assign direction from mechanism/thermodynamic evidence.
6. Build GPR logic: paralogs for the same complete transporter are OR; required permease/ATPase subunits are AND; incomplete complexes stay disabled with a blank functional GPR.
7. Add accepted reactions first to the full reconstruction. They become simulation-active only after closed-uptake energy/redox tests, media tasks and SBML QA pass.

Reproduce the current queue with:

```bash
PYTHONPATH=src .venv/modeling/bin/python scripts/triage_hx308_transport_complex_gprs.py
```
