# HX-308 关键脂质基因模型独立审计

## 结论先行

本轮只复核基因模型，不修改供应方 `HX.308.gff`、CDS、蛋白或基因组。五个优先位点的结论为：

| 位点 | 角色 | 分类 | 处置 |
| --- | --- | --- | --- |
| `A1592` | PfaA | `confirmed_complete` | 保留当前 2876-aa 模型 |
| `A1593` | PfaB | `likely_truncated_gene_model` | 当前 2045 aa；采用 2535-aa 候选模型进行结构域和 GPR 审校 |
| `A1117` | PfaC | `likely_truncated_gene_model` | 当前 1502 aa；1758-aa 候选依赖删除 `Contig13:132498` 的一个 `G`，必须读段复核 |
| `A5946` | Δ5 脂肪酸去饱和酶 | `likely_false_fusion` | 从 1923-aa 模型拆出独立 439-aa 候选；保留“罕见真实融合”的待证分支 |
| `A3492` | 单链 type-I FAS | `confirmed_complete` | 不是错误融合；以一个基因承载多个 FAS 域反应 |

完整、可机读的证据和处置意见在 `audit_classification.tsv`。候选坐标和翻译结果分别在
`candidate_models.gff3` 与 `candidate_proteins.faa`。这些文件是审计候选，不是替换后的正式注释。

## 关键证据

### A1593 / PfaB

当前 A1593 与近缘 `Ssc_PfaB` 的比对从参考第 483 位才开始：当前查询覆盖 100%，但参考覆盖只有
81.0%。将参考蛋白回贴到基因组后，在当前起点上游恢复了四个外显子，并把第五个外显子的受体位点
调整到 `994914`。候选模型为：

```text
Contig14:+
992897-993376, 993483-993596, 993678-993882,
994222-994871, 994914-1000454, 1000496-1001113
```

五个内含子均为 `GT-AG`；候选编码区可连续翻译为 2535 aa，无内部终止；与近缘 PfaB 为 98.5%
一致性，查询和参考覆盖均为 100%。它与 A1592 不重叠，二者仍相隔 2207 bp。因此应把 A1593
保留在 PUFA 合酶 GPR 中，同时用候选序列做后续结构域和酶约束计算；正式替换前仍需 RNA-seq
剪接或基因组读段支持。

### A1117 / PfaC

当前 A1117 与近缘 `Ssc_PfaC` 100% 一致，但从参考第 257 位才开始。上游序列可通过三个
`GT-AG` 内含子恢复；唯一障碍是 `Contig13:132498` 的一个额外 `G`。删去该碱基后得到 1758-aa
无内部终止的候选，与参考为 99.9% 一致、接近全长覆盖。候选起点 `132168` 与 A1116 仍相隔
2828 bp。

这提示“缺失 256 aa”主要是基因模型/装配问题，而不是 PfaC 缺失。当前阶段 GPR 仍应保留
`A1117`；但在短读段和独立三代组装确认 `132498` 前，候选蛋白不能进入分子量、`kcat` 或蛋白成本
约束。

### A5946 / Δ5DES

近缘 `Ssc_Δ5DES` 只覆盖当前 A5946 的第 1485–1923 aa，却覆盖参考 99.8%。基因组
`Contig3:3482599-3483918` 负链本身就是完整的 ATG-to-stop 单外显子 ORF，翻译为 439 aa，与
`Ssc_Δ5DES` 100% 一致；Pfam 同时检出 `Cyt-b5` 和 `FA_desaturase`。供应方 NR 命中
`KAG0259277.1` 也只有 456 aa，只覆盖当前长蛋白的 C 端。

因此最合理的工作模型是 `likely_false_fusion`，Δ5DES 使用独立的 439-aa 候选。仍需注意：供应方
长模型在连接处使用了一个合法的负链剪接位点，因此不能仅凭计算完全排除罕见的真实生物学融合；
上游 1484-aa 部分也不能删除，必须作为单独的未解析基因模型继续寻找转录和同源证据。

### A1592 / PfaA 与 A3492 / FAS

A1592 当前蛋白可无移码、无内部终止地 100% 回贴到三个供应方 CDS 外显子；与近缘 PfaA 双向
全覆盖，Pfam 检出 KS/MAT、9 个 ACP、KR 和 DH 区域，支持 `confirmed_complete`。

A3492 当前 4075-aa 蛋白也可完整回贴。NCBI 的 4120-aa 真菌同源蛋白 `CDS12520.1` 覆盖
99.2% 的 A3492；SAT、Fas1/β-like helical、DH、AT、双 ACP、KR、KS 和末端 PPTase 的连续
结构域组合支持它是真实的单链多功能 type-I FAS，而不是把 FAS α/β 错拼在一起。若模型将 FAS
拆成多个机制反应，每条反应的 GPR 都应是 `A3492`，不能虚构 `alpha and beta` 两个基因。

## 对 Stage 1 GPR 的直接约束

1. PUFA 合酶总体关联继续写成 `A1592 and A1593 and A1117`；A1593/A1117 附带基因模型版本和
   证据状态，不能因当前蛋白不全而删除。
2. A1117 的候选序列在读段确认前不能用于酶分子量或催化成本；这不妨碍在基础 GSMM 中保留其
   PfaC 基因关联。
3. Δ5 去饱和反应使用 `A5946_delta5DES_split_candidate` 作为临时证据别名，并保留与原始 A5946
   的可追溯映射；不能把 1923-aa 融合蛋白直接用于酶约束。
4. A3492 是一个多功能蛋白。反应拆分不等于把 GPR 拆成多个不存在的亚基基因。

## InterPro 109.0 复核

InterProScan 5.78-109.0 对三个候选模型共检出 63 行、28 个唯一 signature、17 个唯一 InterPro entry，三个候选均有 InterPro/GO 命中。A1593 修正模型恢复 PfaB-related PANTHER、两套 KS、acyl-transferase superfamily 和 PfaD-like C 端；A1117 修正模型恢复两套 FabA-like DH 和 PfaD-family C 端；A5946 split 同时恢复 Cyt-b5-like 与 fatty-acid desaturase。结果支持候选架构，但不替代 A1117 单碱基和剪接边界的读段验证。机器可读摘要为 `candidate_interpro109_summary.json`，逐命中结果位于可重建的 `data/processed/hx308/annotation/interpro109.0/`。

## 可复现方法

执行命令：

```bash
.venv/modeling/bin/python scripts/audit_hx308_lipid_gene_models.py \
  --miniprot .venv/tools/miniprot-src/miniprot \
  --diamond data/external/hx308/software/diamond-2.2.4/diamond \
  --hmmscan .venv/kofam/bin/hmmscan \
  --cpu 16
```

工作流依次完成：只读载入基因组/GFF/蛋白；提取五个当前蛋白和四个近缘参考；用 miniprot 将当前
及参考蛋白回贴到基因组；按明确坐标构建候选 CDS；验证整除、起止和内部终止；用 DIAMOND 比较
当前/候选覆盖；用 Pfam 38.2 与 HMMER 3.4 复核候选结构域；检查空间邻基因和重叠；最后输出分类、
候选 GFF、蛋白、证据和来源清单。miniprot 原始 GFF 只保留在本地忽略文件中；可追踪的公开派生 GFF
仅保留坐标和九列 feature，移除包含项目蛋白的 `##STA` 及带碱基级 `cs:Z` 的 `##PAF` 注释。
工具版本、输入哈希、来源、许可和访问日期见
`tool-source-manifest.tsv`。

miniprot 版本为 0.18-r281、提交 `81f9b93481cec16622eff339fc998e4f38da344e`，按 MIT 许可从
[官方仓库](https://github.com/lh3/miniprot) 构建；方法论文为
[Li 2023](https://doi.org/10.1093/bioinformatics/btad014)。近缘参考来自 Cheng 等 2025 年文章的
[Supplementary Table S2](https://doi.org/10.1111/1462-2920.70090)，文章补充材料为 CC BY 4.0。

## 限制与下一步验证

- 当前基因组是二代组装，未提供对应原始基因组读段；本审计不能独立确认 A1117 的单碱基更正。
- Table S2 的若干参考本身是基因组预测蛋白，因此“高同源且全覆盖”不是生化功能实验。
- A5946 的拆分和长融合是需要转录证据区分的竞争模型；三代组装、RNA-seq 剪接和 RT-PCR 应共同
  决策。
- A1593/A1117 候选在正式进入主 GFF 前，应分别用短读段、三代组装和转录组交叉确认每个外显子
  边界；确认后再重跑全蛋白 KO、结构域、定位、GPR 和酶约束流程。
- 本轮没有判定去饱和酶底物/双键位置的生化特异性；Δ5 反应赋值仍需系统发育、保守位点、拓扑和
  实验表型证据。

## 文件索引

- `audit_classification.tsv`：五个位点的分类、证据、GPR 处置和限制。
- `candidate_models.gff3`：三个非正式候选模型及 A1117 装配更正标记。
- `candidate_proteins.faa`：候选蛋白，均无内部终止。
- `candidate_pfam_domains.tsv`：候选蛋白的 Pfam 38.2 命中。
- `candidate_interpro109_summary.json`：三个候选的 InterProScan 5.78 / InterPro 109.0 摘要和输入/输出哈希。
- `neighbor_context.tsv`：按基因组坐标计算的邻基因与间隔。
- `evidence/`：可公开的 miniprot 坐标 feature、DIAMOND 和 Pfam 派生证据；含 HX 序列或可重建碱基差异的 miniprot raw GFF 仅本地保留并被 Git 忽略，全部可由脚本重建。
- `tool-source-manifest.tsv`：版本、来源、许可/访问条件、访问日期和哈希。
