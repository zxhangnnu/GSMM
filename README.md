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

`iHX308 v0.2` 的可执行 Stage 1 模型已经完成技术构建与发布门禁。Full GENRE 含 4,073 reactions/3,659 metabolites，其中 3,001 条反应具有非零边界；simulation-ready GEM 含 3,015 reactions/2,576 metabolites，同样有 3,001 条可运行反应；严格 high-confidence 子集保留 15 条反应，不用无证据 gap filling 掩盖能力缺口。过氧化物酶体 C16 β-氧化新增 27 条守恒反应，并复用 3 条已有的完全相同化学，不制造重复反应。27 条新反应均有逐反应 score/status 记录：覆盖率为 `0.65`、终分为 `0.475–0.5125`（C 级），未伪装成 `Supported` 或严格 orphan；所有未达到基因门禁的 transporter/enzyme GPR 均已清空并保持 `applicable/incomplete`，同时排除在 high-confidence 与 ecGEM 酶容量解释之外。

授权的 DeepLoc 2.1、TargetP 2.0 Non-plant 和 SignalP 6.0i Fast/Eukarya 已在仓库外隔离环境中完成 9,326 条冻结蛋白的本地基线运行，DeepLoc Accurate 与 TargetP Long 复核也已进入定位共识和原子证据。SignalP slow_sequential 因未提供相应安装载荷，仅保留为明确的未运行复核分支；Fast 基线不是“未授权”。授权程序、许可证与持有人信息均未进入 Git，序列没有上传外部网站。

simulation-ready 模型内置经审查的 42-exchange `HX308_seed_v2` 默认培养基，可直接优化并得到正 biomass objective（约 `0.566225`）。Full 和 simulation-ready 的 17/17 项隔离代谢任务全部通过，包括两区室 β-氧化的强制逐步通量、禁止旁路、净乙酸输出与 95–100% 碳回收；无底物能量循环、SBML round-trip、三层集合/化学/GPR/bounds 不变量以及活跃普通反应平衡门禁均通过。当前 simulation-ready 的 MEMOTE 0.17.0 总分为 `0.913686685419`，比同版本 MEMOTE 下 iVS1191 的 `0.901243475014` 高 `0.012443210405`。优化仅增加可逐条追溯的精确公共交叉引用、唯一或所有可解析 xref 一致的 MNXref 身份、无损旧命名空间规范化和缺失 SBO 分类；反应、代谢物、基因删除数均为 0，原字符串信息损失为 0，且未改变反应化学、bounds 或 GPR。冲突和歧义映射保持不覆盖，MEMOTE 注释分提高不被解释为新的生物学实验证据。

canonical SBML、派生 JSON/MAT、逐反应 membership/delta/carry-forward 账本、PBOX score/status 账本、12,798 行注释富集账本、任务结果、MEMOTE 结果和正式 v0.1/v0.2/iVS1191 对照统一位于 [`models/hx308/stage1/v0.2/`](models/hx308/stage1/v0.2/README.md) 与 [`reports/hx308-v02-model-qa/`](reports/hx308-v02-model-qa/README.md)。SBML 标注自身只声明 `hx308.version=0.2` 与技术构建完成，最终发布状态以哈希绑定的 manifest 为准。`RELEASE_READY` 表示 v0.2 的化学、拓扑和工程验收完成，不等同于已有 HX308 实测 biomass 组成、产率拟合或酶容量验证；这些仍属于后续版本。

## 协作原则

- GitHub 仓库在项目完成并通过公开发布审查前保持私有。
- `main` 只保存双方验收通过的内容；禁止直接提交或直接推送。
- 每项独立修改使用独立分支；影响模型、数据、代码、科学结论、协议、治理或发布的重大提交必须由独立子智能体复核，小型非实质修正通过自动范围检查后可直接提交。
- 重大提交通过子智能体审查后可以提交和创建 PR；所有分支在准备合并时仍需独立累计验收，且只有项目所有者能够决定是否最终合并。
- 研究数据、模型参数和结论必须保留来源、处理方式及验证证据。

详细流程见 [CONTRIBUTING.md](CONTRIBUTING.md)、[版本控制规范](docs/governance/version-control.md) 和 [Loop Engineering 工作流](docs/governance/loop-engineering.md)。
