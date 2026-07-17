# HX-308 蛋白亚细胞定位、信号肽与跨膜拓扑

## 结论

已对 HX-308 的 **9,326/9,326** 条蛋白完成本地、可复现的全量预测：WoLF PSORT 0.2 提供暂定亚细胞定位，TMbed 1.0.2 提供信号肽、alpha-helical TM 和 beta-barrel TM 拓扑。全量逐蛋白结果位于 `data/processed/hx308/localization/hx308_localization_topology.tsv`，脂质代谢重点表位于 `reports/hx308-localization/key_lipid_proteins.tsv`。

DeepLoc 2.1、TargetP 2.0、SignalP 6.0 和 DeepTMHMM 1.0 没有被静默下载或上传运行：其可携版需要个人/机构接受许可或通过 BioLib 访问，网页端还涉及上传项目蛋白及批次上限。当前结果因此是一个完整的开放本地基线，但 WoLF PSORT 的物种模型较老且存在分类群错配，不能替代这些现代工具在获得授权后的复核。

## 覆盖与全蛋白组结果

| 指标 | 结果 |
| --- | ---: |
| 输入蛋白 | 9,326 |
| WoLF PSORT 最终覆盖 | 9,326/9,326 |
| TMbed 最终覆盖 | 9,326/9,326 |
| TMbed signal peptide | 471（5.05%） |
| 含至少一个 alpha/beta TM segment | 1,855（19.89%） |
| 多跨膜蛋白 | 1,430（15.33%） |
| alpha TM segments | 10,406 |
| beta TM segments | 129 |
| TMbed 超长蛋白分块 | 33 |
| WoLF PSORT fallback 分块蛋白 | 2（A1328、A5005） |
| 含未知残基 `X` 的输入 | 1（A6800） |

WoLF PSORT 的主要预测为 nucleus 2,663、cytosol 2,242、mitochondrion 1,773、plasma membrane 1,310、extracellular 548；其余为组合标签或较小区室。这里使用 `fungi` profile，是因为 standalone 版本没有 stramenopile/thraustochytrid profile；该分类群错配会显著降低区室标签的证据等级。

## 脂质与 PUFA 重点结果

重点表共 380 个候选。类别可以重叠，不应相加为候选总数。

| 类别 | 候选数 |
| --- | ---: |
| PUFA synthase | 3 |
| fatty-acid synthase / fatty-acid biosynthesis | 11 |
| elongase / desaturase | 24 |
| lipid synthesis | 107 |
| lipid degradation | 67 |
| glycerolipid / phospholipid | 276 |
| beta oxidation | 65 |

其中 106 个脂质候选含 TM segment，87 个为多跨膜蛋白，8 个含 TMbed signal peptide。23 个候选的参考注释含 `partial`/`fragment`，已原样保留为 `integrity_flags=reference_annotation_mentions_partial`，没有因完整性疑问被过滤。A3492（4,075 aa，fungal-type FAS2 candidate）采用 TMbed 分块合并，因此只应使用其 TM/SP 有无和坐标，不能使用分块后推断的膜方向。

### PUFA synthase ORF-A/B/C

使用 Thraustochytrium sp. ATCC 26185 的 UniProtKB reviewed ORF-A/B/C 蛋白做 DIAMOND 同源搜索，得到三个全长、同一数量级的强匹配：

| HX-308 | 参考亚基 | identity | query coverage | subject coverage | WoLF | TMbed SP / TM |
| --- | --- | ---: | ---: | ---: | --- | --- |
| A1592 | ORF-A / A0A1B3PEI6 | 85.4% | 100% | 100% | cytosol | no / 0 |
| A1593 | ORF-B / A0A1B3PEI8 | 83.4% | 100% | 100% | cytosol | no / 0 |
| A1117 | ORF-C / A0A1B3PEI9 | 89.0% | 100% | 100% | cytosol | no / 0 |

A1117 是关键补充：原注释没有明确 ORF-C 名称，但它与实验参考 ORF-C 为 89.0% identity、双向 100% coverage，因此作为高置信 ORF-C homolog 纳入。三条亚基均无 TMbed signal peptide 或 TM segment，和胞质型大型 PUFA synthase 复合体相容。

这里的 full coverage 是相对于当前 curated ATCC 26185 蛋白参考的比对覆盖，不能排除 HX-308 的 A1593/A1117 存在 N 端截短；独立基因组回贴审计已恢复出 2,535-aa 和 1,758-aa 候选，其中后者仍有一个单碱基位点需要进一步验证。

这里的“双向 100% coverage”只针对较短的 curated ATCC 26185 参考，不能单独证明 HX-308 基因模型 N 端完整。独立的蛋白回贴/外显子审计已在基因组上为 A1593、A1117 分别恢复 2,535-aa 和 1,758-aa 候选；后者还依赖核实 `Contig13:132498` 的单碱基。因此定位证据支持复合体位于胞质，但不推翻这两个位点的 `likely_truncated_gene_model` 状态。

### 其他可优先复核的脂质节点

- A3492：K00667 / FAS2 fungal-type fatty-acid synthase alpha candidate，4,075 aa；无 TM/SP，WoLF `cytoskeleton` 受分类群错配影响，不宜据此建 compartment GPR。
- A9033：2,323 aa acetyl-CoA carboxylase candidate，WoLF cytosol，无 TM/SP；是脂肪酸合成前体供给的重要候选，不等同于 FAS 本体。
- A1240、A3727、A6239、A6269、A6275、A8671：ELO2/ELO3/PUFA-specific elongase family candidates，均为 7–8-pass TM proteins，拓扑证据与膜结合 elongase 相容。
- A7740：K10256 FAD2 / omega-6 fatty-acid desaturase candidate，5-pass TM，WoLF plasma membrane；应在 ER 定位工具获授权后复核具体膜区室。
- A1724、A7310、A9230、A9299：带 GO/KO acyl-CoA oxidase 与 peroxisome 证据的 beta-oxidation candidates；其中 WoLF 只把 A7310/A9299 直接判为 peroxisome，说明旧定位器不能单独覆盖所有过氧化物酶体靶向信号。
- A7274：K14729 FOX2 multifunctional beta-oxidation candidate；WoLF cytosol，与参考注释的 peroxisomal role 冲突，必须保留为“功能强、定位待复核”的证据状态。

## 方法与长蛋白处理

1. 读取原始蛋白 FASTA，验证唯一 ID、序列非空和字符集；仅移除末端 `*` 并按 60 aa 换行，原始文件保持只读。
2. 对长度大于 4,000 aa 的 33 条蛋白切成最大 4,000 aa、相邻重叠 400 aa 的 TMbed chunks，共 9,371 chunks。
3. 两张 GPU 按总氨基酸数平衡分批运行 TMbed；合并前验证每个 chunk 恰好出现一次且预测序列与输入完全一致。
4. 重叠区域逐位选择离 chunk 边界最远的预测；内部 chunk 的 `S` 被抑制，因为它不是生物学 N 端。分块蛋白的 TM orientation 标为不可靠，但 segment 有无与坐标保留。
5. WoLF PSORT 主任务输出 9,324 条。遗留 parser 未处理 A1328（15,329 aa）和 A5005（26,064 aa）；将这两条切成 11 个不重叠 4,000-aa chunks 后，以 chunk 长度加权合并 compartment scores，恢复到 9,326/9,326。
6. 以现有 GO/KO/KOG/NR/Swiss-Prot 注释筛选脂质候选，并强制加入同源搜索确认的 ORF-A/B/C；`partial`、`fragment` 和未知残基只加 flags，不删除记录。

## 可复现命令

以下命令从仓库根目录运行；工具、模型 revision、许可和 hashes 见 `config/hx308_localization_sources.tsv`。

```bash
conda env create --prefix .venv/localization --file workflow/envs/localization.yml

git clone https://github.com/fmaguire/WoLFPSort \
  data/external/hx308/localization/tools/wolfpsort
git -C data/external/hx308/localization/tools/wolfpsort \
  checkout 23786c0d17738c0ae1ce7e96d8131b551f50141d

.venv/localization/bin/huggingface-cli download \
  Rostlab/prot_t5_xl_half_uniref50-enc \
  --revision 94a6abc029ae13029317b140b7424e012bf8dfbf \
  --local-dir data/external/hx308/localization/models/prot_t5_xl_u50

curl --fail --location --get \
  --data-urlencode 'format=fasta' \
  --data-urlencode 'query=(accession:A0A1B3PEI6 OR accession:A0A1B3PEI8 OR accession:A0A1B3PEI9)' \
  'https://rest.uniprot.org/uniprotkb/stream' \
  --output data/external/hx308/localization/queries/ATCC26185_PUFA_synthase_ABC.fasta

.venv/localization/bin/python scripts/prepare_hx308_localization.py \
  --protein data/raw/hx308/intake/02_genome_annotation/HX.308.pep \
  --sanitized data/interim/hx308/localization/hx308_proteins.sanitized.fasta \
  --chunked data/interim/hx308/localization/hx308_proteins.tmbed_chunks.fasta \
  --chunk-map data/interim/hx308/localization/hx308_tmbed_chunk_map.tsv \
  --summary data/interim/hx308/localization/input_summary.json \
  --max-chunk-length 4000 --overlap 400

diamond makedb \
  --in data/interim/hx308/localization/hx308_proteins.sanitized.fasta \
  --db data/interim/hx308/localization/homology/hx308_proteome

diamond blastp \
  --query data/external/hx308/localization/queries/ATCC26185_PUFA_synthase_ABC.fasta \
  --db data/interim/hx308/localization/homology/hx308_proteome \
  --out data/interim/hx308/localization/homology/pufa_abc_vs_hx308.tsv \
  --max-target-seqs 5 \
  --outfmt 6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qcovhsp scovhsp

data/external/hx308/localization/tools/wolfpsort/bin/runWolfPsortSummary fungi \
  < data/interim/hx308/localization/hx308_proteins.sanitized.fasta \
  > data/interim/hx308/localization/hx308_wolfpsort_fungi.out \
  2> data/interim/hx308/localization/hx308_wolfpsort_fungi.stderr

.venv/localization/bin/python scripts/prepare_wolfpsort_fallback.py \
  --protein data/interim/hx308/localization/hx308_proteins.sanitized.fasta \
  --wolf-output data/interim/hx308/localization/hx308_wolfpsort_fungi.out \
  --chunk-fasta data/interim/hx308/localization/hx308_wolfpsort_fallback_chunks.fasta \
  --chunk-map data/interim/hx308/localization/hx308_wolfpsort_fallback_map.tsv

data/external/hx308/localization/tools/wolfpsort/bin/runWolfPsortSummary fungi \
  < data/interim/hx308/localization/hx308_wolfpsort_fallback_chunks.fasta \
  > data/interim/hx308/localization/hx308_wolfpsort_fallback.out \
  2> data/interim/hx308/localization/hx308_wolfpsort_fallback.stderr

.venv/localization/bin/python scripts/split_hx308_tmbed_batches.py \
  --fasta data/interim/hx308/localization/hx308_proteins.tmbed_chunks.fasta \
  --output-directory data/interim/hx308/localization/tmbed_batches \
  --manifest data/interim/hx308/localization/tmbed_batch_manifest.tsv --batches 2

CUDA_VISIBLE_DEVICES=0 CUBLAS_WORKSPACE_CONFIG=:4096:8 \
  .venv/localization/bin/python -m tmbed predict \
  --fasta data/interim/hx308/localization/tmbed_batches/tmbed_batch_01.fasta \
  --predictions data/interim/hx308/localization/tmbed_batches/tmbed_batch_01.pred \
  --out-format 0 --batch-size 4000 --use-gpu --no-cpu-fallback \
  --model-dir data/external/hx308/localization/models/prot_t5_xl_u50

CUDA_VISIBLE_DEVICES=1 CUBLAS_WORKSPACE_CONFIG=:4096:8 \
  .venv/localization/bin/python -m tmbed predict \
  --fasta data/interim/hx308/localization/tmbed_batches/tmbed_batch_02.fasta \
  --predictions data/interim/hx308/localization/tmbed_batches/tmbed_batch_02.pred \
  --out-format 0 --batch-size 4000 --use-gpu --no-cpu-fallback \
  --model-dir data/external/hx308/localization/models/prot_t5_xl_u50

.venv/localization/bin/python scripts/merge_hx308_tmbed_batches.py \
  --original data/interim/hx308/localization/hx308_proteins.tmbed_chunks.fasta \
  --batch-output data/interim/hx308/localization/tmbed_batches/tmbed_batch_01.pred \
  --batch-output data/interim/hx308/localization/tmbed_batches/tmbed_batch_02.pred \
  --output data/interim/hx308/localization/hx308_tmbed.pred

.venv/localization/bin/python scripts/summarize_hx308_localization.py \
  --protein data/interim/hx308/localization/hx308_proteins.sanitized.fasta \
  --chunk-map data/interim/hx308/localization/hx308_tmbed_chunk_map.tsv \
  --wolf data/interim/hx308/localization/hx308_wolfpsort_fungi.out \
  --wolf-fallback-map data/interim/hx308/localization/hx308_wolfpsort_fallback_map.tsv \
  --wolf-fallback-output data/interim/hx308/localization/hx308_wolfpsort_fallback.out \
  --tmbed data/interim/hx308/localization/hx308_tmbed.pred \
  --annotation data/raw/hx308/intake/02_genome_annotation/Gene.Description.Anotation.xls \
  --output data/processed/hx308/localization/hx308_localization_topology.tsv \
  --lipid-output reports/hx308-localization/key_lipid_proteins.tsv \
  --summary reports/hx308-localization/summary.json
```

## 验证

- WoLF PSORT 官方四序列 `fungi` regression 与仓库 `REGRESSION` 的 summary output 逐字一致。
- TMbed 在四条官方 WoLF test sequences 上完成 GPU smoke test，随后两个全量 GPU batches 均以 exit code 0 结束。
- `python -m unittest tests.test_localization`：6/6 PASS；`python -m unittest discover -s tests`：33/33 PASS。
- 全量不变量审计：9,326 个唯一输入 ID 与 WoLF、TMbed、整合 TSV 的 ID 集完全一致；380 个脂质候选均为输入子集；A1592/A1593/A1117 均存在；TMbed/WoLF 分块 flags 分别为 33/2；23 条 `partial`/`fragment` 证据均保留。
- `py_compile` 通过全部 6 个新增 localization modules/scripts。产物 hashes 已冻结在 `output_manifest.tsv`。

## 许可与解释边界

- WoLF PSORT 本地 `LICENSE` 同时写有 “GPLv3” 和仅限 on-site non-profit academic use 的附加文字。当前仅作内部学术分析；在作者澄清前不把它或其数据当作无条件 GPL 资产再发布。
- TMbed 代码为 Apache-2.0；其 ProtT5 权重来自公开、未 gated 的 Hugging Face revision，但该 revision 的 model card 没有显式 license 字段。权重只保存在 ignored external 目录，不进入 Git，也不主张可再分发。
- DeepLoc/TargetP/SignalP/DeepTMHMM 的“未运行”是明确的许可与数据上传边界，不是技术失败。项目所有者或获授权的机构用户接受相应许可后，应将这些结果作为独立证据列追加，而不是覆盖当前输出。
- WoLF PSORT 是低分辨率、旧模型且分类群错配的定位证据；TMbed 只回答 SP/TM topology，不回答完整亚细胞区室。任何 compartment-specific GPR 都应与 targeting motif、GO/Swiss-Prot、同源蛋白和后续现代工具结果联合裁决。

完整来源、revision、许可、访问日期与本地 hashes 见 `config/hx308_localization_sources.tsv`；产物 hashes 与跟踪策略见 `reports/hx308-localization/output_manifest.tsv`。
