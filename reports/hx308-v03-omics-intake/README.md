# HX-308 v0.3 48 h omics intake freeze

This checkpoint freezes the project-owner-confirmed wild-type 48 h scope.
Short-read RNA samples `308_48_2` and `308_48_3` are included as two parallel
paired-end libraries. Metabolomics group A (`A1`-`A3`) is included; engineered
groups B and C are excluded from every derivative table.

## Integrity and scope

- FASTQ supplier MD5: 4/4 PASS; independent SHA-256 values are frozen in
  `config/hx308_v03_omics_scope.json`.
- Reference: `HX308_second_generation_annotation_v1` with genome/GFF/CDS/protein SHA-256 locks.
- Metabolomics features: 7,479 unique merged features;
  A-only derivative contains no B/C columns.
- KEGG coverage: 438 feature rows carry a
  KEGG field and 425 distinct KEGG compound
  IDs are retained as candidate GSMM crosswalk evidence.

## Data-quality interpretation

- A1-A3 log1p Pearson correlations are
  0.902-
  0.932.
- 1,789/7,479 features
  have CV > 0.5 across A1-A3.
- The vendor report declares `qc=no`; no dedicated pooled-QC series can be
  audited from the delivered results.
- Intensities are relative and an internal-standard/absolute-concentration
  definition is not documented. They may support presence, relative abundance,
  same-condition relative abundance, candidate mapping, or validation evidence,
  but never reaction/pathway direction, direct concentration, exchange-flux, or
  thermodynamic bounds.
- Exact intensity 1000 occurs as an apparent floor in each A sample and is not
  treated as a measured low concentration.

## Rebuild

```bash
python scripts/audit_hx308_v03_omics.py   --raw-root /path/to/data/raw/hx308/intake
```

Large raw and A-only derivative payloads remain outside Git. Tracked manifests,
hashes, scope tables, and QA summaries are sufficient to audit and rebuild this
checkpoint. Standard RNA-seq counting, strandedness inference, and mapping QC
remain pending because the current runtime has no FastQC/Salmon/STAR toolchain.
No v0.2 model, bound, benchmark, or release artifact is changed here.
