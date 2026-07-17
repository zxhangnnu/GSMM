# HX-308 反应、转运和区室补全策略

## 结论

`CELLO/WoLF PSORT + MetaCyc/BioPath + BLASTp/TCDB` 在 2015 年是合理组合，今天仍可作为复现基线，但不应原样作为 HX-308 的主流程。现代流程必须把“尽量全地发现候选”和“高置信地进入模型”分成两层：全部 9,326 条蛋白接受同样的搜索；所有数据库命中进入证据台账；只有化学、区室、方向、GPR 和表型门禁足够的反应进入模型草稿。

## 为什么不能只照搬旧流程

1. CELLO 与 WoLF PSORT 都支持真核定位，但核心分类模型较旧。它们可以提供独立投票，不能单独决定线粒体、过氧化物酶体、内质网、液泡和质膜等区室。
2. BLASTp 命中 TCDB 只能说明转运家族或近缘关系。若不同时检查跨膜拓扑、底物、耦联离子、方向、亚基和所在细胞器，容易把一般 ATPase、伴侣蛋白或宽底物家族误转成具体运输反应。
3. 数据库中记录的默认方向不是培养条件下的实际热力学方向。真实方向还取决于 pH、离子强度、温度和代谢物浓度；同一反应在不同区室也可能不同。
4. “补反应更全”不能靠无约束 gap filling 实现。否则模型会用没有基因或生化证据的反应虚假补通培养表型。

## 推荐的六条并行证据链

| 层 | HX-308 主流程 | 旧方法的角色 | 进入模型的要求 |
| --- | --- | --- | --- |
| 全蛋白功能 | KOfam 全库 + eggNOG/Swiss-Prot 同源 + InterPro/Pfam/PROSITE/SFLD | 旧 Excel 与 BLAST 作为并列来源 | KO/EC/家族与催化位点一致；旁系同源冲突显式保留 |
| 反应化学 | Rhea + MetaCyc + KEGG REACTION + ModelSEED/BiGG/参考模型交叉映射 | BioPath 仅作历史补充 | 代谢物身份、质子化、元素/电荷和化学计量通过审计 |
| 区室 | DeepLoc 2.1 + TargetP 2.0 + SignalP 6.0 + DeepTMHMM；WoLF PSORT/CELLO 第二意见 | 复现旧模型并提供独立投票 | 信号肽/跨膜拓扑/近缘定位/参考模型至少两类证据一致；冲突降级 |
| 转运 | TCDB + TranSyT 思路 + Rhea transport + DeepTMHMM + UniProt reviewed | BLASTp/TCDB 保留为候选生成器 | 明确底物、膜、机制、耦联离子、方向和复合体 GPR；不能只凭 TC 家族名 |
| 方向性 | Rhea/MetaCyc/参考模型先验 + eQuilibrator 3.0 条件化 ΔG + 培养条件 | 数据库默认方向作先验 | 热力学范围、已知生理不可逆性与闭模能量循环检查一致 |
| 网络补洞 | pathway/module completeness + 阳性培养基 + 脂质代谢任务 + 最小加权 gap filling | 自动 gap filling 只作最后一步 | 每个补洞反应记录权重、必要性、基因/非基因证据；能撤销和复现 |

## 证据等级

### A：可直接进入草稿

- HX-308 KO/EC 与 KOfam 或严格同源证据一致；
- Rhea/MetaCyc/高质量参考模型给出一致的底物和化学计量；
- 区室和方向不冲突；
- 对复合体反应，关键催化及必要亚基有支持。

### B：进入候选，需人工审校

- 只有一个可靠功能来源，或供应方与 KOfam KO 不同；
- EC 不完整、同一家族可能有多个底物；
- 区室预测分歧；
- 转运家族明确但底物/耦联机制不清。

### C：不自动进入模型

- 仅 pathway 名、GO 大类或弱局部同源；
- 仅因通路缺口或模型无法生长而需要；
- 反应不守恒、会产生无底物 ATP/NAD(P)H、或缺乏明确代谢物身份；
- TC class 9 或其他未表征运输家族无独立底物证据。

## 对 HX-308 的具体区室集

首版至少区分：胞外、胞质、线粒体、线粒体膜间隙、过氧化物酶体、内质网、Golgi/分泌途径、液泡和质膜。是否单独保留 Golgi、液泡和膜间隙，最终由反应数量、定位证据及代谢任务决定；不能为了少区室而把 β-氧化、脂肪酸延长、膜脂装配和分泌运输混在胞质。

## 转运审校的最小字段

每个转运候选必须记录：HX-308 gene ID、蛋白序列版本、TC family/system、同源蛋白与证据等级、跨膜螺旋数、所在膜、底物及 ChEBI/模型 ID、uniport/symport/antiport/ABC 等机制、H+/Na+/ATP 等耦联、方向先验、Rhea/MetaCyc/TranSyT/参考模型反应 ID、复合体 GPR、是否有培养基/表型支持。

## 来源

- [DeepLoc 2.1](https://services.healthtech.dtu.dk/services/DeepLoc-2.1/)
- [WoLF PSORT](https://wolfpsort.hgc.jp/)
- [InterProScan](https://interproscan-docs.readthedocs.io/en/v5/HowToRun.html)
- [Rhea reaction knowledgebase](https://www.rhea-db.org/)
- [eQuilibrator 3.0](https://doi.org/10.1093/nar/gkab1106)
- [ModelSEED biochemistry database](https://doi.org/10.1093/nar/gkaa746)
- [TCDB 2021 update](https://doi.org/10.1093/nar/gkaa1004)
- [TranSyT](https://doi.org/10.1093/bioinformatics/btad467)
- [MetaCyc/BioCyc](https://metacyc.org/)
