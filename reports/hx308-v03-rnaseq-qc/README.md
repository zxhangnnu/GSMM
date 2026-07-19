# HX-308 v0.3 WT 48 h RNA-seq QC

Two owner-scoped paired-end WT 48 h parallel samples were checked with
FastQC/MultiQC and quantified against a decoy-aware HX-308 CDS plus genome
index with Salmon. Biological versus technical replicate status is not
independently documented, so the analysis reports condition-level expression
and parallel-sample concordance only; it does not perform differential
expression.

- Status: `PASS_WITH_QC_CAVEAT`
- Minimum Salmon mapping rate: 43.10%
- log1p(TPM) Pearson correlation: 0.9971
- Reference transcripts: 9,326
- FASTQ checksums: {'PASS': 4}

Gene-level counts and TPM values remain under `data/processed/` as restricted
project-derived data. Expression is soft reaction evidence only and is not
converted to reaction direction, flux, concentration, or thermodynamic bounds.
The 43%-range decoy-aware mapping rate is retained as a QC caveat; strong
parallel-sample concordance supports condition-level use, while the later
long-read transcriptome may recover missing isoforms or gene structures.
