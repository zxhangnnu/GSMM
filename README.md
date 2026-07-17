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

HX-308 二代基因组及 9,326 个蛋白的 KOfam、eggNOG、Swiss-Prot、InterPro、WoLF PSORT 和 TMbed 全量证据层已经完成。按照 Nature Protocol 的“基因组注释 → 生化数据库 → 高召回草图 → 人工审校”顺序，当前同步生成三个不混淆的 Stage 1 工件：全面重建草图、关闭高风险反应后的 simulation-ready 草图，以及高置信人工审校子集。

Stage 1.1 已把全面 GENRE 与 simulation-ready GEM 真正分层。化学修复后的 full GENRE 含 4,046 reactions/3,646 metabolites，保留全部候选及逐反应决定；simulation-ready GEM 含 2,988 reactions/2,553 metabolites，只保留已接纳的正式网络。两者均有 1,650 HX genes/2,126 GPR reactions，simulation-ready 中 2,750 条反应有非零默认 bounds，238 条已接纳反应按条件保持关闭。原来的 1,058 条 repair-disabled 反应全部得到唯一裁决：首批确定性标准化 5 条，`ACALD` 识别为标准化后的活跃化学重复，剩余 1,052 条继续留在 full GENRE 修复队列，不再作为正式 simulation-ready/MEMOTE 输入。1,650-gene 正式酶目录中 1,021 个基因暂可进入下一阶段酶参数化，629 个因基因模型、分子量、复合体或定位冲突暂缓。OrthoFinder 和 DeepECtransformer 官方同源 fallback 已作为增量证据实际运行；未执行的工具不写成结果。

两个 Stage 1.1 模型、JSON 互操作格式、完整模型参数、逐反应裁决、数据库交叉核对表、QA 摘要及重建命令统一发布在 [`models/hx308/stage1/v0.1/`](models/hx308/stage1/v0.1/README.md)。

常用 `HX308_seed_v2` 种子培养基作为当前默认生理验证条件；17 项任务仍为 10 PASS、0 FAIL、7 NOT_CONFIGURED，种子培养基生长、DHA/EPA 可达性及无底物能量/还原力负对照均未回归。Stage 1.1 simulation-ready 草图在 MEMOTE 0.17.0 中得分 0.895874（模型 SHA-256 `45b1161c…e51b`；89 passed/118 failed/11 skipped），较旧 alias 模型的 0.708706 明显提高；stoichiometric-consistency 与 charge-balance 已通过，consistency section 为 0.953460，仍有 7 条活跃反应未通过 MEMOTE mass-balance。7 个未配置自定义任务、实测 biomass、TAG/DPA、代表性脂肪酸合成、两区室 β-氧化和净脂肪酸降解仍使总门禁保持 INCOMPLETE，因此当前模型仍是可审计草图，不是已验收发布版。脂质/PUFA 是强制专项审校模块，但不是模型范围边界。

## 协作原则

- GitHub 仓库在项目完成并通过公开发布审查前保持私有。
- `main` 只保存双方验收通过的内容；禁止直接提交或直接推送。
- 每项独立修改使用独立分支；影响模型、数据、代码、科学结论、协议、治理或发布的重大提交必须由独立子智能体复核，小型非实质修正通过自动范围检查后可直接提交。
- 重大提交通过子智能体审查后可以提交和创建 PR；所有分支在准备合并时仍需独立累计验收，且只有项目所有者能够决定是否最终合并。
- 研究数据、模型参数和结论必须保留来源、处理方式及验证证据。

详细流程见 [CONTRIBUTING.md](CONTRIBUTING.md)、[版本控制规范](docs/governance/version-control.md) 和 [Loop Engineering 工作流](docs/governance/loop-engineering.md)。
