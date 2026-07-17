# HX-308 反应化学、方向先验与转运候选资源通道

## 当前结果

本通道把已有全蛋白 KOfam/供应方 KO、EC 和 TCDB 证据连接到可追溯的反应化学资源，但产物仍是候选台账，不是可直接导入 GEM 的反应集合。

| 层 | 结果 | 解释边界 |
| --- | ---: | --- |
| 反应候选 | 3,816 行，1,123 个基因 | 947 行为跨来源 KO + Rhea 化学的 A 级候选；其余需审校 |
| Rhea 化学 | 2,599 行 | 使用 ChEBI 方程；仍需元素、电荷、质子化和区室检查 |
| ModelSEED 交叉映射 | 3,556 行 | 保留 `status` 与原方向字段；不因别名命中自动入模 |
| TCDB | 297 个供应方 accession 全部在快照中精确命中 | 207 个 B 级家族候选、90 个 C 级附件/未充分表征类；底物、耦联和膜仍未定 |
| 脂质/PUFA 专项 | 325 行，308 个基因 | 含 ORF-A/B/C、2 个非 PUFA type I FAS 候选及链延长/去饱和、TAG/磷脂、脂解、β 氧化候选 |

## 资源版本与许可

- Rhea release 141（2026-06-10），CC BY 4.0；下载方程及 EC、KEGG、MetaCyc 和方向 ID 映射。
- ModelSEEDDatabase 最新正式标签 `v1.1.2`；冻结 61 个 reaction TSV。仓库许可证是资源级组合声明，KEGG/MetaCyc 派生字段仍受上游条款限制。
- TCDB 为 2026-07-16 获取的公开 FASTA，服务器 `Last-Modified` 为 2025-08-04。未找到明确开放再分发许可，原始载荷只在 Git 忽略区本地研究使用。
- TranSyT 官方仓库没有 release、没有 LICENSE，线上数据库不暴露可冻结版本；只保存官方 commit `6dca6d1` 的元数据和 README。没有向外部网页上传 HX-308 蛋白。
- MetaCyc 只通过 Rhea 的公开 ID 交叉引用进入台账；没有绕过 BioCyc 登录/许可下载或再分发 bulk 数据。

逐文件大小、SHA-256、URL 和访问日期见 `resource_manifest.tsv`。大数据位于 `data/external/hx308/reaction-resources/`，不进入 Git。

## 脂质与 PUFA 门禁

专项候选不以“必须有 KO 或完整数据库方程”为过滤条件。增强注释中的：

- `A1592`（ORF-A）、`A1593`（ORF-B）、`A1117`（ORF-C）保留为 PUFA synthase/PKS overall complex 的成员；
- 同时保留 KS、acyltransferase、dehydratase 等 mechanistic partial evidence；
- 数据库没有可信的 DHA/EPA 总反应时，不由代码从结构域名称推导 lumped stoichiometry；
- type I FAS 与 PUFA synthase 分开，链延长/去饱和必须保留链长、双键位置、电子供体和区室；
- TAG/磷脂、脂解以及线粒体/过氧化物酶体 β 氧化保持区室特异，不合并为抽象脂肪酸池。

人工审校目标和所需证据见 `config/hx308_lipid_reaction_targets.tsv`。

## 重建

```bash
python scripts/fetch_hx308_reaction_resources.py --access-date 2026-07-16
python scripts/map_hx308_reaction_resources.py
PYTHONPATH=src .venv/localization/bin/pytest -q tests/test_reaction_resource_mapping.py
```

派生候选表：

- `data/processed/hx308/reaction_mapping/hx308_reaction_candidates.tsv`
- `data/processed/hx308/reaction_mapping/hx308_transport_candidates.tsv`
- `data/processed/hx308/reaction_mapping/hx308_lipid_pathway_candidates.tsv`

## 后续限制

1. Rhea/ModelSEED 的方向是数据库先验，不是 HX-308 在给定 pH、离子强度、浓度和区室下的热力学方向；后续必须用条件化热力学与能量循环测试。
2. TCDB 描述文本不等于受控底物映射。需要全蛋白同源、跨膜拓扑、亚细胞定位、复合体亚基和培养表型后才能生成运输反应。
3. TranSyT 运行需可冻结的本地数据库/软件版本，或项目所有者明确批准外部数据提交；本通道未满足前不把其预测当证据。
4. EC/KO 可对应多底物、多方向和旁系同源；A 级也只代表优先人工审校，不代表自动接受。
