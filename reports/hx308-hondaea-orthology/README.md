# HX-308 × *Hondaea fermentalgiana* FCC1311 orthology evidence

## Outcome

The complete 9,326-protein HX-308 proteome was compared bidirectionally with
the 11,849-protein public *Hondaea fermentalgiana* FCC1311 UniProt proteome
UP000241890. The result is a conservative near-species evidence layer and an
annotation-only model candidate named `v0.4new-hondaea-evidence`.

Among the 1,648 genes already represented in iHX308, 1,565 (94.96%) have an
unambiguous reciprocal best hit (RBH) in FCC1311 after applying the 0.95
near-best gate in both search directions:

| Evidence class | Model genes | Meaning |
| --- | ---: | --- |
| Full-length sequence-identical RBH | 42 | Protein sequences are exactly identical |
| Strict near-identical RBH | 747 | identity ≥95%; both sequence coverages ≥95% |
| High-confidence RBH | 283 | identity ≥80%; both coverages ≥90% |
| Supported RBH | 315 | identity ≥50%; both coverages ≥70% |
| Partial/divergent RBH | 178 | unique RBH below the supported thresholds |
| Ambiguous near-best/tied | 41 | competing near-best paralogs; not accepted |
| One-way best hit | 42 | reciprocal-best criterion failed; not accepted |

Thus 1,072 model genes (65.05%) have at least high-confidence RBH evidence,
including 789 (47.88%) that are sequence-identical or strict near-identical.

Across the whole HX-308 proteome, 9,214/9,326 proteins have at least one hit
and 8,403/9,326 (90.10%) have an unambiguous RBH. There are 168 full-length
sequence-identical best-hit pairs, of which 160 pass the bidirectional
ambiguity gate. The detailed 9,326-row crosswalk is kept as a reproducible
processed artifact rather than a release-facing claim.

## Model effect

The evidence was written to custom, explicitly homolog-only gene fields such
as `hx308.hondaea_uniprot_homolog`, `hx308.hondaea_orf_homolog`, identity,
coverage, RBH class, reference proteome and taxonomy. FCC1311 accessions were
not written as HX-308 `uniprot`, `ncbiprotein`, `refseq`, `ncbigene`, or
`kegg.genes` accessions.

The output model contains 3,016 reactions, 2,576 metabolites, 1,648 genes and
2,117 GPR-associated reactions. Relative to v0.3new:

- no reaction, metabolite or gene was added or removed;
- no GPR, reaction bound, stoichiometric coefficient or objective changed;
- no swap constraint was added;
- no standard HX-308 public accession was fabricated.

The frozen output is
`data/processed/hx308/hondaea-orthology-v0.1/iHX308-GEM-v0.4new-hondaea-evidence.xml`
(SHA-256 `e4be198b…a020210`).

## MEMOTE interpretation

A single MEMOTE 0.17.0 run returned exactly the v0.3new scores:

| Metric | v0.3new | v0.4new Hondaea evidence | Delta |
| --- | ---: | ---: | ---: |
| Total | 0.913827205791 | 0.913827205791 | 0 |
| Consistency | 0.965156794425 | 0.965156794425 | 0 |
| Metabolite annotation | 0.673533667420 | 0.673533667420 | 0 |
| Reaction annotation | 0.861516357206 | 0.861516357206 | 0 |
| Gene annotation | 0.333333333333 | 0.333333333333 | 0 |
| SBO | 0.997189833239 | 0.997189833239 | 0 |

This unchanged score is expected and desirable. MEMOTE's gene section asks
for target-organism accessions such as UniProt, NCBI Protein, RefSeq or KEGG
Genes. A near-species homolog accession is strong sequence/function evidence,
but relabeling it as HX-308 would make the score higher by making the biology
wrong.

## Admission boundary

The RBH layer strengthens gene identity, functional review and later GPR
curation. It does not alone establish reaction chemistry, compartment,
directionality, enzyme-complex composition or isoenzyme Boolean logic.
Therefore this build does not create new reactions or change GPRs solely from
sequence similarity. Candidate reaction/GPR additions must still pass the
monotonic augmentation gates and manual biochemical review.

## Provenance and reproduction

Reference: *Hondaea fermentalgiana* FCC1311, NCBI Taxonomy 2315210, WGS
BEYU01, UniProt proteome UP000241890, release 2026_02 (2026-06-10), retrieved
2026-07-25. UniProt database
copyrightable elements are available under CC BY 4.0.

```bash
.venv/modeling/bin/python scripts/fetch_hondaea_fermentalgiana_proteome.py \
  --output-root data/external/hx308/hondaea-fermentalgiana

.venv/modeling/bin/python scripts/build_hx308_hondaea_orthology.py \
  --run-search --threads 64
```

The reciprocal search used DIAMOND 2.2.4, `--very-sensitive`,
`--max-target-seqs 25`, E-value ≤1e-5 and a 0.95 near-best bitscore ratio.
Source and model hashes, classification counts, invariants and MEMOTE results
are frozen in `summary.json`.
