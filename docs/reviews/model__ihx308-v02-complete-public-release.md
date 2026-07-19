# model/ihx308-v02-public-clean complete-model release audit

- Branch: `model/ihx308-v02-public-clean`
- Base release commit: `38aa810b1c51483fd5e49b91c2f1edb35860f818`
- Scope: publish the complete normalized iHX308 v0.2 model bundle and its
  selected public QA evidence under the project owner's distribution decision.
- Status: ready for independent major-commit review

## Included

- Full GENRE, simulation-ready GEM and strict high-confidence layers in SBML,
  JSON and MAT formats;
- model schema, membership/group registries, invariants and SHA-256 manifest;
- selected model QA summaries and simulation-ready MEMOTE scorecard;
- updated benchmark/config hash bindings and public release documentation;
- project-owner decision record classifying iHX308 as an independently curated,
  multi-reference HX308 reconstruction with a distinct gene set.

## Public normalization

Only machine-specific absolute repository path prefixes in XML/JSON annotation
strings were converted to repository-relative paths. Reaction, metabolite and
gene sets, stoichiometry, bounds, objectives and GPRs were not changed. The
normalized simulation-ready SBML SHA-256 is
`47d605465865ca7181bd8b63674f5e8585a491879abb262f83d199f6356354b6`.

## Excluded

- DeepLoc 2.1, TargetP 2.0 and SignalP 6.0i license files, installers, model
  weights, license-holder information and per-protein restricted outputs;
- HX308 protein sequences and restricted raw inputs;
- original reference-model payloads and license files;
- machine-specific absolute paths and private environment inventories.

## Validation evidence

- XML/JSON/MAT semantic equality for each layer: exact reaction, metabolite and
  gene sets, bounds, GPRs and stoichiometry: PASS;
- simulation-ready optimization: `optimal`, objective `0.5662252452`;
- internal model/QA and public aggregate SHA-256 manifests: PASS;
- common-media panel clean rerun: summary and prediction table exact match;
- focused benchmark/media tests: `8 passed`;
- complete retained suite: `137 passed, 4 skipped, 4 subtests passed`;
- standard benchmark clean rerun: all eight published TSVs exact-match and the
  JSON scientific summary exact-matches after normalizing the temporary
  `output_path` field;
- `git diff --check`: PASS;
- final staged-tree restricted-tool filename, sequence/package extension,
  absolute-path, credential, LFS-pointer and MAT-string scans: PASS; largest
  blob `27,882,499` bytes, below GitHub's 100 MB hard limit.

## Declared limitations

The released benchmark remains an in-silico result, not experimental validation,
measured growth rate, titre or yield. Original third-party reference files and
licensed predictor materials are not relicensed or distributed by this release.
