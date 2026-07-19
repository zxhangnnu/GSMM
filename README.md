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

完整 v0.2 三层模型已在 [`models/hx308/stage1/v0.2/`](models/hx308/stage1/v0.2/README.md) 公开为 canonical SBML 及 JSON/MAT 互操作格式。项目所有者确认 iHX308 使用不同的 HX308 基因集，综合多个参考模型、公共生化数据库和 HX308 专属证据独立审校，不把单一参考模型原始载荷重新发布。公开前只把本机绝对路径前缀规范化为仓库相对引用，反应、代谢物、基因、化学计量、bounds、目标函数和 GPR 均未变化；三格式语义一致性与 simulation-ready 正生长已重新验证。DeepLoc、TargetP 和 SignalP 的许可证、安装包、权重及持有人信息不进入仓库。详细边界见 [公开发布说明](docs/releases/ihx308-v0.2-public-release.md) 和 [模型发布记录](models/hx308/stage1/v0.2-public/README.md)。

## 协作原则

- GitHub 公开树只保存通过公开发布审查且许可允许再分发的内容。
- `main` 只保存双方验收通过的内容；禁止直接提交或直接推送。
- 每项独立修改使用独立分支；影响模型、数据、代码、科学结论、协议、治理或发布的重大提交必须由独立子智能体复核，小型非实质修正通过自动范围检查后可直接提交。
- 重大提交通过子智能体审查后可以提交和创建 PR；所有分支合并前仍需独立累计验收，且只有项目所有者能够决定是否最终合并。
- 研究数据、模型参数和结论必须保留来源、处理方式及验证证据。

详细流程见 [CONTRIBUTING.md](CONTRIBUTING.md)、[版本控制规范](docs/governance/version-control.md) 和 [Loop Engineering 工作流](docs/governance/loop-engineering.md)。
