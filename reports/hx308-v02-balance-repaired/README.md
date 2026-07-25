# iHX308 v0.2-balance-repaired

这是保留全部反应的 v0.2 化学修复候选，不是删除反事实。模型未加入 swap
约束，反应、代谢物和基因数保持 `3015 / 2576 / 1648`。

## 配对结果

| 指标 | v0.2 | v0.2-balanced6 删除版 | v0.2-balance-repaired |
| --- | ---: | ---: | ---: |
| 反应 / 代谢物 / 基因 | 3015 / 2576 / 1648 | 3009 / 2576 / 1648 | 3015 / 2576 / 1648 |
| MEMOTE 0.17 | 0.913686685419 | 0.914449919229 | **0.913792499178** |
| MEMOTE mass failures | 7 | 1 | **0** |
| MEMOTE charge failures | 1 | 0 | **0** |
| 目标 6 条形式不平衡 | 6 | 0 | **0** |
| 默认 biomass | 0.566225245247 | 0 | **0.566225245247** |
| 17 项任务 PASS | 17 | 11 | **17** |

修复版的 MEMOTE 比原 v0.2 高 `0.000105813759`，低于删除版
`0.000657420051`；但删除版失去默认生长、4 个培养基生长、biomass
precursor 和 TAG 能力，因此不能用更高的 MEMOTE 取代修复版。修复版的
MEMOTE 质量与电荷失败均为 0。

## 七个 MEMOTE balance failure 如何修复

- `AUR0568`：保留 KEGG R09845 的一水解、一肽产物方程；把 v0.2
  截断的 peptide 泛化式恢复为可计算的 `n=2` 代表式
  `C6H8N3O4R3`。
- `AUR1079`：保留 trimethyllysine、protein 和 water 三类参与物，
  将 KEGG R04313 的泛化聚合物计数归一为一个 protein pool unit 和一分子
  水，避免把同一个 aggregate protein pool 重复计数。
- `AUR1150`：依据 6-lactoyl tetrahydropterin 暴露于空气后非酶氧化为
  sepiapterin 的实验描述，显式写为
  `HC01254 + 0.5 O2 -> sepiapterin + H2O`；反应仍保持 `0,0` 关闭。
- `AUR1161`：把 methyl ester `pcsfcysme` 修正为 KEGG C04748 的
  `C21H35N2O3SR`，相对 C04506 正好增加 `CH2`。
- `AUR2031/AUR2032`：原 8 种脂肪酸权重之和为 1，严格平均脂肪酸为
  `C18.112H30.848O2`，平均 acyl-CoA 为
  `C39.112H61.848N7O17P3S`。为了避开 MEMOTE 0.17 对浮点残差使用
  “必须精确等于 0”的判定，模型把相连的 T66 lipid pseudo-pool 定义为
  125 分子有理数组合池单位，并同步换算 91 条相关反应的 bounds；
  这是单位变换，物理通量容量、GPR、目标函数和可行域不变。
- `tag_te`：该反应原为 `tag[e] -> tag[c]`，两侧遗留的 generic TAG
  都没有分子式，因此 MEMOTE 无法计算而判为失败。两侧现统一采用模型已有
  `tagly[c]` 的精确 125 分子 TAG 组合池公式 `C7167H12193O750` 和相同
  电荷 0；反应式、`0,0` bounds、GPR 和目标函数均未改变。

`TAG_SYNTHESIS` 的模型内 raw flux 因 pool unit 从单分子改为 125 分子而
从 `0.877723048957` 变为 `0.00702178439166`；乘以 125 后的物理等价通量
仍为 `0.877723048958`。报告在
[`task_comparison.tsv`](task_comparison.tsv) 中同时给出 raw 和
physical-equivalent flux，避免把单位变化误写成功能下降。

## 证据和边界

反应定义分别核对了
[KEGG R09845](https://www.kegg.jp/entry/R09845)、
[KEGG R04313](https://www.kegg.jp/entry/R04313)、
[KEGG R11766](https://www.kegg.jp/entry/R11766) 和
[KEGG R04496](https://www.kegg.jp/entry/R04496)；R04496 的电荷状态另与
[Rhea 21672](https://www.rhea-db.org/rhea/21672) 交叉检查。非酶空气氧化
依据已发表的
[Drosophila tetrahydrobiopterin 中间体研究](https://doi.org/10.1016/S0006-291X(84)80171-0)。

详细配对指标见 [`paired_metrics.tsv`](paired_metrics.tsv)，逐任务结果见
[`task_comparison.tsv`](task_comparison.tsv)，哈希和候选状态见
[`manifest.json`](manifest.json)。受许可限制的 SBML、完整 MEMOTE 和逐实体
ledger 仅保存在本地 `data/processed/hx308/v0.2-balance-repaired/`，不复制进
公开报告。该版本已经满足本次科学候选条件，但仍需项目所有者决定是否接受为
正式 v0.2 后继版本。
