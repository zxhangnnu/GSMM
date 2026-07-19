# GSMM

从零构建裂殖壶菌 HX-308 的基因组尺度代谢模型（genome-scale metabolic model, GSMM），进一步建立酶约束模型，并用深度学习补充缺失酶参数。

## 项目目标

1. 整理基因组、注释、培养条件和表型等来源明确的研究数据。
2. 构建、审校并验证 HX-308 的基础 GSMM。
3. 汇总 `kcat`、分子量、酶丰度等参数，建立酶约束模型。
4. 对缺失酶参数进行可追溯的深度学习预测，并保留不确定性与适用范围。
5. 用实验数据、文献证据和基准模型验证模型质量及预测能力。

## 目录

| 路径 | 用途 |
| --- | --- |
| `config/` | 可版本化配置与参数说明 |
| `data/` | 原始、外部、中间及处理后数据；大文件默认不进入 Git |
| `docs/` | 研究记录、协议、决策、治理与验收证据 |
| `models/` | 草稿、审校版和酶约束模型 |
| `notebooks/` | 探索性分析，不作为唯一可复现入口 |
| `references/` | 文献目录、检索记录和来源清单 |
| `reports/` | 图、表和阶段性报告 |
| `scripts/` | 命令行入口及项目自动化脚本 |
| `src/gsmm/` | 可复用的核心代码 |
| `tests/` | 单元、集成及模型质量测试 |
| `workflow/` | 可复现工作流定义 |

## 当前状态

iHX308 v0.2 已完成内部技术构建。Full GENRE 含 4,073 reactions/3,659 metabolites；simulation-ready GEM 含 3,015 reactions/2,576 metabolites/1,648 genes，并通过 17/17 隔离代谢任务、无底物能量循环、SBML round-trip 和网络不变量检查。其 MEMOTE 0.17.0 分数为 `0.913686685419`，相同版本下高于 iVS1191 的 `0.901243475014`。

公开仓库发布可复用的 [标准 benchmark 代码与聚合结果](reports/hx308-v02-standard-benchmark/README.md)、[31 种培养基筛选](reports/hx308-common-media-panel/README.md)、配置、来源登记和固定环境。DHA/EPA 等数值是有限 uptake bounds 下的理论通量，不是实测滴度、生长速率或发酵产量。

v0.2 canonical 模型载荷暂不公开：当前重建包含来自不允许再分发改编内容的参考模型脚手架。公开记录保留模型规模、精确 SHA-256 和验收结论，使拥有合法本地副本的人能够复现 benchmark，但不发布 SBML/JSON/MAT、逐实体 crosswalk、受限定位工具输出、序列或许可证信息。边界见 [公开发布说明](docs/releases/ihx308-v0.2-public-release.md) 和 [模型发布记录](models/hx308/stage1/v0.2-public/README.md)。这项限制与文件大小无关，私有 canonical 模型没有为 10 MiB 阈值删减任何科学信息。

## 协作原则

- GitHub 公开树只保存通过公开发布审查且许可允许再分发的内容。
- `main` 只保存双方验收通过的内容；禁止直接提交或直接推送。
- 每项独立修改使用独立分支；影响模型、数据、代码、科学结论、协议、治理或发布的重大提交必须由独立子智能体复核，小型非实质修正通过自动范围检查后可直接提交。
- 重大提交通过子智能体审查后可以提交和创建 PR；所有分支合并前仍需独立累计验收，且只有项目所有者能够决定是否最终合并。
- 研究数据、模型参数和结论必须保留来源、处理方式及验证证据。

详细流程见 [CONTRIBUTING.md](CONTRIBUTING.md)、[版本控制规范](docs/governance/version-control.md) 和 [Loop Engineering 工作流](docs/governance/loop-engineering.md)。
