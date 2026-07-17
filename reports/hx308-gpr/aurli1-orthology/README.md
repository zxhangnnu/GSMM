# Aurli1–HX-308 orthology evidence

This report maps the complete 14,859-protein JGI Aurli1 catalog to all 9,326 supplied HX-308 proteins. Strict reciprocal best hits (RBH), one-way hits, near-best paralog sets (within 95% of the best bitscore), and unmapped proteins remain separate. RBH is a high-priority GPR candidate, not an accepted GPR.

The full catalog yielded 7,910 RBH, 1,808 one-way mappings, 492 ambiguous near-best sets, and 4,649 proteins without a DIAMOND hit. Among actual reference-model leaves, iCS1079 has 938 RBH / 75 one-way / 32 ambiguous / 29 unmapped, while iCY1170_DHA has 1,013 / 87 / 37 / 33, respectively.

## Lipid-critical interpretation

- PfaA `A1592`, PfaB `A1593`, and PfaC `A1117` each have a high-coverage RBH (`Aurli1_36775`, `Aurli1_140546`, and `Aurli1_141473`). This supports ORF identity, but the old model's Boolean usage does not represent the HX PfaA/PfaB/PfaC architecture and is not copied.
- Type-I FAS `A3492` has a 4,148-aa/4,075-aa high-coverage RBH (`Aurli1_83486`); this does not justify inventing a second FAS subunit.
- ELO/DES substrate specificity still requires motifs, topology, and phylogeny even where RBH exists.
- Hits to `A5946` target the 1,923-aa likely-false fusion at low coverage, not the provisional 439-aa delta5DES split, and cannot validate its GPR.
- TAG/lipolysis and beta-oxidation retain paralog and compartment adjudication requirements.

See `priority_lipid_gene_orthology.tsv` for all 51 configured priority genes and `lipid_leaf_audit.tsv` for reaction-level lipid evidence.

The source repository commit and file hash are recorded in `summary.json`. The repository does not declare a license, so the input is research evidence only and must not be redistributed.

Reproduce from the existing raw alignments with:

```bash
python scripts/map_hx308_aurli1_orthologs.py --skip-search
```

Omit `--skip-search` to rebuild both DIAMOND searches.
