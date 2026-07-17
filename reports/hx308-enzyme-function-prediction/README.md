# HX-308 maximum-recall enzyme-function evidence

## Decision

ProteInfer is the preferred local ML candidate generator because it is Apache-2.0, trained on curated Swiss-Prot labels across taxa, accepts variable-length full proteins, and reports thresholded EC probabilities rather than necessarily emitting one EC for every input. DeepECtransformer is useful as an independent method because it can return no neural call and includes a conservative Swiss-Prot-enzyme homology fallback, but its official repository has no explicit LICENSE and its ProtBERT input is truncated to 1,000 residues. Its full neural output is therefore internal-evaluation-only and unsuitable as a release dependency until terms are clarified.

CLEAN is not used as a full-proteome admission source: the official paper/repository provide strong enzyme EC performance, but the DeepECtransformer primary paper explicitly warns that CLEAN assigns EC numbers to non-enzyme inputs. CLEAN-only calls would be confidence 1 and could not create a GPR. Mantis is taxon-agnostic and useful for consensus, but it mostly repeats the completed HX-308 KOfam/eggNOG/Pfam/InterPro layers. PRIAM and EFICAz remain useful historical cross-checks, but their deployable releases/licensing are less reproducible. gapseq is a strong bacterial/archaeal reaction-recall workflow, not a primary eukaryotic GPR caller.

Primary/official sources and frozen versions/licenses are in `config/hx308_enzyme_function_prediction_sources.tsv`. Core sources include the [ProteInfer eLife paper](https://elifesciences.org/articles/80942), [CLEAN Science paper and official code](https://github.com/tttianhao/CLEAN), [DeepECtransformer paper](https://doi.org/10.1038/s41467-023-43216-z), [Mantis paper](https://doi.org/10.1093/gigascience/giab042), [PRIAM paper](https://doi.org/10.1093/nar/gkg847), [EFICAz 2.5 paper](https://doi.org/10.1093/bioinformatics/bts510), and [gapseq paper](https://doi.org/10.1186/s13059-021-02295-1).

## Executed DeepECtransformer homology fallback

The official v1.0 Swiss-Prot-enzyme DIAMOND database was searched against all 9,326 proteins using the method's own ≥50% identity and ≥75% query-coverage rules. This is explicitly a homology fallback, not presented as a neural-network result.

- 428 protein alignments, covering 420 HX-308 genes and 474 EC calls.
- EC→Rhea→KEGG expansion produced 595 evidence rows.
- 63 previously unrepresented, reference-external KEGG reaction candidates were found; these remain candidate-only until chemistry/identity review.
- Four new genes provide confidence-2 draft GPR increments on three already balanced external reactions: `R00293: A6786`, `R00515: A1181`, and `R01836: A4116 or A4994`.
- These are OR isoenzyme proposals, not final curated GPRs. `R01836` remains simulation-disabled because its prior multi-KO complex logic is unresolved.

Detailed outputs are in `deepectransformer-homology/`: raw DIAMOND hits, normalized calls, expanded EC/reaction evidence, the three-reaction GPR increment patch and summary.

## Evidence policy

- ML-only EC prediction: confidence 1; never mutates a GPR.
- EC prediction plus an existing KO–EC match, or EC plus InterPro catalytic evidence and balanced computable chemistry: confidence 2 draft support.
- No EC method may override mass/charge balance, metabolite identity, complex Boolean logic, compartment review or the separate enzyme-constraint readiness audit.
