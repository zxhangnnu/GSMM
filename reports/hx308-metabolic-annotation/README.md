# HX-308 代谢注释证据基线

## 当前结果

供应方的 `HX.308.AnnoSummary.xls` 实际是 14 列制表符文本。规范化流程覆盖全部 9,326 个基因，输出到本地派生表：

`data/interim/hx308/annotation/hx308_annotation_evidence.tsv`

结构化覆盖如下：

| 证据 | 基因数 | 说明 |
| --- | ---: | --- |
| KO | 1,569 | 1,246 个唯一 KO，可用于后续 KO–reaction 映射 |
| EC | 877 | 674 个唯一 EC；从全部注释文本解析，后续需核对底物与方向 |
| TCDB | 297 | 用于转运蛋白候选，不等于已经确定运输底物和区室 |
| Pfam | 6,721 | 支持蛋白功能/结构域判断，不能单独创建反应 |
| GO | 6,721 | 支持功能分类，不能单独创建反应 |

项目所有者随后提供 `Gene.Description.Anotation.xls`。审计确认它与同一版 GFF 完全一致：9,326 个 ID、染色体、链方向、起止坐标和长度均匹配，且没有重复 ID。新表单独含 3,623 个 KO 基因和 2,204 个唯一 KO；与旧表并集为 3,894 个 KO 基因、2,477 个唯一 KO。两表有 1,156 个基因 KO 完全一致、2,325 个仅新表有 KO、271 个仅旧表有 KO、142 个 KO 不同、5,432 个两表均无 KO。

合并 KO 已进一步与 2026-07-16 访问的 KEGG REST 快照映射：3,894 个 KO 基因中，956 个连接到 1,342 个唯一 KEGG REACTION，涉及 869 个 KO 关联 EC、244 个 module 和 418 个 reference pathway。module 数量仅表示“有成员命中”，不是模块完整性。

## 全蛋白 KOfam 重注释

使用 KOfam `2026-06-01`、KofamScan `1.3.0` 和真核 profile 清单，对全部 9,326 条蛋白进行 16,395 个 profile 的搜索。没有因为基因已有注释而跳过；`A6800` 也参与搜索，但没有获得超过阈值的 KO。

| 指标 | 数量 |
| --- | ---: |
| 超过 KO 自适应阈值的 gene–KO 对 | 2,932 |
| KOfam 有 KO 的基因 | 2,823 |
| KOfam 唯一 KO | 2,355 |
| 两张供应方表均无 KO、由 KOfam 新增的基因 | 617 |
| 与供应方 KO 至少有一个一致命中的基因 | 2,018 |
| 供应方有 KO 但没有 KOfam 阈值命中的基因 | 1,688 |

供应方无 KOfam 阈值命中不能直接解释为供应方错误，可能来自序列分化、KO 没有适用阈值或注释方法差异。三来源合并后共有 4,511 个基因（48.37%）带至少一个 KO、3,085 个唯一 KO。其中 2,023 个 gene–KO 对得到跨来源支持，909 对仅来自 KOfam，2,013 对暂时仅来自供应方；314 个基因的供应方 KO 集与 KOfam KO 集不同，保留为冲突/补充证据。

最终 KO 并集连接到 1,051 个 HX-308 基因、1,491 个唯一 KEGG REACTION、966 个 KO 关联 EC、251 个 module 和 425 个 reference pathway。仍有 4,815 个基因没有 KO；它们继续进入 eggNOG/Swiss-Prot 同源、InterPro/Pfam、TCDB/跨膜和真核亚细胞定位分析，不被预先判定为非代谢基因。

上述数字是 supplier+KOfam 的阶段性映射。eggNOG 完成后已建立新的完整候选并集：7,939 个 gene–KO pairs、5,473 个有 KO 的 genes、4,425 个唯一 KO；其中 1,381 genes 连接 1,867 个唯一 KEGG reactions 和 1,238 个 KO-linked EC。582 个 disjoint-conflict genes 的两侧 KO 均保留并标为 candidate，不自动接受任一侧。后续全代谢重建使用 `hx308_gene_ko_full_evidence.tsv` 与 `hx308_gene_ko_full_kegg_mapping.tsv`，旧表只作可追溯阶段快照。

InterProScan 5.78-109.0 的全蛋白 selected-member-database 扫描已完成：9,326 个输入中 8,788 个至少有成员库命中，7,600 个有 InterPro entry，6,354 个有 GO，累计 93,161 条 matches。538 个未命中蛋白仍进入其他同源、定位、转运和候选审计，不被解释为“无功能”。完整统计与输入/输出 SHA-256 见 `interpro109_all_proteins_summary.json`。

证据等级为：1,668 个 `direct_identifier`、5,325 个 `supporting_annotation`、2,332 个 `unresolved`，以及 1 个 `excluded`。这里的 `direct_identifier` 表示存在 KO、EC、TCDB、P450 或 CAZy 等可计算标识，不表示该基因一定属于代谢网络。

## 建模决定

- `A6800` 因二代组装 contig 边界移码且注释为转座相关蛋白，从首版代谢 GPR 候选中排除；原始记录保留。
- 不把所有 KEGG/EC 命中自动转成反应。下一步同时使用参考模型 GPR 同源关系、KO/EC、底物特异性和区室证据生成带来源等级的候选。
- `supporting_annotation` 和 `unresolved` 基因继续参加蛋白序列同源搜索，避免供应方表格的覆盖差异造成系统性漏注释。
- 参考模型不是注释边界。全部 9,326 条蛋白均进入 KOfam 全库扫描，包括已有 KO 的基因和 `A6800`；超过 KO 自适应阈值的命中与两张供应方表格并列保留，冲突不静默覆盖。`A6800` 的搜索结果只留作证据，不自动进入 GPR。
- 两表 KO 使用并集生成高灵敏度候选；142 个不一致基因在 KOfam、同源、结构域和反应化学审查前不得自动定案。
- KEGG pathway 注释完整保留，包括信号、疾病等非代谢映射；只有明确连接到 KEGG REACTION 或经独立生化证据确认的条目才进入反应候选集。
- 后续再加入 eggNOG/Swiss-Prot、Pfam、TCDB、CAZy、P450 和真核区室定位证据。任何单一数据库都不作为最终 GPR 的唯一来源。

## 重建命令

```bash
python scripts/normalize_hx308_annotation.py \
  --annotation-table data/raw/hx308/intake/02_genome_annotation/HX.308.AnnoSummary.xls \
  --output-tsv data/interim/hx308/annotation/hx308_annotation_evidence.tsv \
  --output-summary reports/hx308-metabolic-annotation/annotation_summary.json \
  --exclude-gene A6800

python scripts/audit_merge_hx308_annotation_tables.py \
  --enhanced-table data/raw/hx308/intake/02_genome_annotation/Gene.Description.Anotation.xls \
  --legacy-evidence data/interim/hx308/annotation/hx308_annotation_evidence.tsv \
  --gff data/raw/hx308/intake/02_genome_annotation/HX.308.gff \
  --output-pairs data/interim/hx308/annotation/hx308_gene_ko_evidence.tsv \
  --output-summary reports/hx308-metabolic-annotation/enhanced_annotation_audit.json

python scripts/fetch_kegg_mapping_snapshot.py --access-date 2026-07-16
python scripts/map_hx308_kos_to_kegg.py \
  --evidence data/interim/hx308/annotation/hx308_gene_ko_evidence.tsv \
  --kegg-dir data/external/hx308/kegg/2026-07-16 \
  --output-tsv data/interim/hx308/annotation/hx308_gene_ko_kegg_mapping.tsv \
  --output-summary reports/hx308-metabolic-annotation/kegg_mapping_summary.json

python scripts/run_hx308_kofam_scan.py \
  --proteins data/raw/hx308/intake/02_genome_annotation/HX.308.pep \
  --exec-annotation data/external/hx308/kofam/software/kofam_scan-1.3.0/exec_annotation \
  --profile data/external/hx308/kofam/2026-06-01/database/profiles/eukaryote.hal \
  --ko-list data/external/hx308/kofam/2026-06-01/ko_list \
  --ruby-bin .venv/kofam/bin --hmmer-bin .venv/kofam/bin \
  --parallel-bin .venv/kofam/bin --cpu 32 \
  --tmp-dir data/interim/hx308/annotation/kofam_tmp \
  --output data/interim/hx308/annotation/hx308_kofam_detail.tsv

python scripts/summarize_hx308_kofam.py \
  --detail-tsv data/interim/hx308/annotation/hx308_kofam_detail.tsv \
  --evidence data/interim/hx308/annotation/hx308_gene_ko_evidence.tsv \
  --exclude-gene A6800 \
  --protein data/raw/hx308/intake/02_genome_annotation/HX.308.pep \
  --profile data/external/hx308/kofam/2026-06-01/database/profiles/eukaryote.hal \
  --ko-list data/external/hx308/kofam/2026-06-01/ko_list \
  --kofam-release 2026-06-01 --kofam-scan-version 1.3.0 \
  --output-tsv data/interim/hx308/annotation/hx308_kofam_accepted.tsv \
  --output-summary reports/hx308-metabolic-annotation/kofam_summary.json

python scripts/merge_hx308_ko_evidence.py \
  --supplier-pairs data/interim/hx308/annotation/hx308_gene_ko_evidence.tsv \
  --kofam-pairs data/interim/hx308/annotation/hx308_kofam_accepted.tsv \
  --output-tsv data/processed/hx308/annotation/hx308_gene_ko_consensus.tsv \
  --output-summary reports/hx308-metabolic-annotation/ko_consensus_summary.json
```

KEGG REST 仅按 KEGG 官方说明用于学术用途，下载脚本限制在每秒不超过 3 次请求。KOfam 数据库与阈值版本单独冻结，避免随 KEGG 更新后结果无法复现。

反应、转运、区室和方向性的后续证据组合及入模门禁见 [`docs/research/hx308-reaction-completion-strategy.md`](../../docs/research/hx308-reaction-completion-strategy.md)。
