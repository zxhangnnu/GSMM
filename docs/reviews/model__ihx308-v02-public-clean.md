# model/ihx308-v02-public-clean public-release audit

- Branch: `model/ihx308-v02-public-clean`
- Base: `origin/main` at `b47fa90ae056467189ab4030154eb3eb2d1b5c24`
- Scope: remove non-redistributable legacy payloads from the current public
  tree and add the license-safe iHX308 v0.2 benchmark release subset.
- Status: ready for independent major-commit review

## Included

- reusable standard-benchmark and common-media-panel source, configuration and
  synthetic-model tests;
- aggregate v0.2 benchmark, product, growth, nutrient, robustness, production
  envelope and 31-medium predictions;
- exact private canonical model hashes and inventory only;
- pinned public CPU environment, citation, software license, data/documentation
  license and third-party boundary notice;
- risk-based `routine`/`major` commit-review policy and removal of the custom
  10 MiB/Git-LFS requirement.

## Excluded from the current tree

- all v0.1/v0.2 SBML, JSON and MAT model payloads;
- detailed reaction, metabolite, gene, flux, FVA, deletion and reference-model
  crosswalk artifacts, including model-specific GPR/gene/reaction decision
  configuration that could reconstruct adapted content;
- licensed localization software, model weights, archives, license-holder data
  and per-protein prediction outputs;
- HX308/reference protein sequences, GFF alignments, absolute local paths and
  private package/environment records;
- artifact-dependent private tests whose required inputs are intentionally
  withheld. The private archive retains those tests with their exact evidence.

## Validation

- public benchmark tests: `8 passed`;
- complete retained public test suite: `137 passed, 4 skipped, 4 subtests passed`;
- JSON, CFF and conda YAML parse: PASS;
- public aggregate manifest SHA-256 bindings: PASS;
- `git diff --check`: PASS;
- tracked final-tree FASTA/GFF/sequence extension scan: zero;
- tracked final-tree absolute `/data` and `/home` path scan: zero;
- restricted tool/package filename scan: zero payloads;
- no newly added blob approaches the GitHub 100 MB hard limit.

## Declared limitation

The GitHub remote was public before this audit. This branch deletes legacy
payloads from the current tree, but a normal commit cannot purge objects from
existing history. History rewriting and host-side cache cleanup are destructive,
coordinated operations and remain outside this branch until separately approved
by the project owner.

The published benchmark remains an in-silico result. It is not experimental
validation, measured growth rate, titer or yield. Re-running the frozen HX308
results requires an authorized local model whose SHA-256 matches the manifest.
