# iHX308-GEM Stage 1

当前 Stage 1.1 的两个正式用途模型、完整参数表、相关数据表、QA 摘要和重建步骤已经迁移到 [`v0.1/`](v0.1/README.md)。本目录下原有模型和旧 `manifest.json` 仅保留作 Stage 1.0 历史快照，不再是当前 simulation-ready 输入。

The legacy Stage 1.0 snapshot contains three files for distinct delivery roles but only two biological content states. `iHX308-GEM-v0.1.xml` was the primary comprehensive model. `iHX308-GENRE-v0.1-full-reconstruction.xml` was its high-recall alias and had identical formal biological content. `iHX308-GEM-v0.1-high-confidence-subset.xml` is the distinct conservative curated content state.

The two comprehensive XML artifacts exceed 10 MiB and are stored through Git LFS. Install Git LFS before cloning or checking out this bundle. Hashes and byte counts in `manifest.json` describe the materialized SBML files, not their small Git LFS pointer blobs.

This is not a release-accepted biological model: HX-specific biomass composition, several net lipid/degradation tasks, mitochondrial-genome recovery, and remaining reaction/GPR repair rows still require Stage 1 curation. See `manifest.json` and `reports/hx308-stage1-union/` for exact hashes, counts, evidence and limitations.
