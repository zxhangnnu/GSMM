# GSMM 构建后标准基准与跨模型比较协议

## 目的与适用范围

本协议规定每个 simulation-ready GSMM 构建完成后必须执行的固定分析、输出字段和解释边界。它适用于 HX-308 后续版本，也适用于其他物种模型；通过为每个模型提供一份 JSON 配置，将同一分析整合成可比较的 TSV 与 JSON 工件。

本协议不把网络可达性、最优通量或 MEMOTE 分数解释为实验验证。没有实验数据时使用 `NOT_AVAILABLE` 或 `NOT_VALIDATED`，不得用“没有失败”替代“已有验证”。基础 GSMM 与 ecGEM 是不同模型类别；GECKO、蛋白丰度和 `kcat` 检查只在 ecGEM 构建后进入相应扩展门禁。

## 方法依据

核心执行项来自 Thiele 和 Palsson 的 Nature Protocols 重建协议及其 Supplementary Method 1，特别是步骤 38–96 中的目标函数、约束、质量/电荷平衡、dead-end、Type III cycle、biomass precursor、产物分泌、blocked reaction、单基因敲除、reduced cost 和单反应敲除。现代补充采用 MEMOTE、SBML Level 3 FBC、pFBA、FVA、营养源与环境鲁棒性、生产包络以及显式不确定性状态。

来源、DOI、链接、用途和访问日期登记在 [`references/gsmm-postbuild-benchmark-sources.tsv`](../../references/gsmm-postbuild-benchmark-sources.tsv)。主要依据包括：

- Thiele & Palsson, *Nature Protocols* (2010), DOI `10.1038/nprot.2009.203`；
- Lieven et al., *Nature Biotechnology* (2020), DOI `10.1038/s41587-020-0446-y`；
- Olivier et al., SBML FBC v2, DOI `10.1515/jib-2017-0082`；
- Carey et al., community standards, DOI `10.15252/msb.20199235`；
- Biggs et al., reconstruction uncertainty, DOI `10.1016/j.copbio.2021.01.010`。

## 状态语义

| 状态 | 含义 |
| --- | --- |
| `PASS` | 配置所声明的计算检查已完成并满足判据 |
| `WARN` | 检查已完成但存在需要解释的诊断项，不自动否决模型 |
| `FAIL` | 可执行硬检查失败，基准运行不得声明完成 |
| `NOT_AVAILABLE` | 需要的外部或实验数据没有提供 |
| `NOT_VALIDATED` | 有可运行假设，但尚未以物种特异数据校准 |
| `NOT_APPLICABLE` | 不属于当前模型类别，例如基础 GSMM 不执行 ecGEM 容量校准 |

`NOT_AVAILABLE`、`NOT_VALIDATED` 和 `NOT_APPLICABLE` 必须留在结果中，不能删除，也不能换成 `PASS`。

## 固定检查清单

### A. 模型、化学与可交换性

| ID | 检查 | 固定证据 |
| --- | --- | --- |
| `NP40` | 模型可加载，反应、代谢物、基因和区室可枚举 | `benchmark_summary.json`、`annotation_coverage.tsv` |
| `NP41` | biomass objective 唯一明确且在基线条件下可行 | `flux_solutions.tsv` |
| `NP42` | 培养条件全部使用有限、显式 exchange bounds | 配置文件、`growth_conditions.tsv` |
| `NP43` | 普通可判定反应质量与电荷平衡 | `mass_charge_audit.tsv` |
| `NP45/76` | baseline 与 open-exchange 两种上下文的 blocked reactions | `blocked_reactions.tsv` |
| `NP51` | 无底物能量循环和已配置 cycle diagnostics | 模型身份或预期工件 SHA-256 绑定的 energy-cycle QA |
| `MODERN_SBML` | SBML Level 3 FBC、ID、GPR 和 round-trip | 模型身份和预期工件 SHA-256 双重绑定的 SBML QA |
| `MODERN_MEMOTE` | exact-model MEMOTE | 模型身份和预期工件 SHA-256 双重绑定的 metadata |

质量/电荷检查仅对非 boundary、非 biomass/pseudo，且所有参与代谢物都有确定 formula 和 charge 的反应作硬判定；带未定 `R` 基团的 aggregate species 也记录为 `NOT_CHECKABLE`。可判定反应进一步区分 active-bounds 与 zero-bounds，不能用被关闭的反应失败推翻“活跃普通反应平衡”，也不能把关闭状态当作化学修复。

### B. 生物量、维护与代谢任务

| ID | 检查 | 判据 |
| --- | --- | --- |
| `NP60` | 每个 biomass 直接反应物可独立合成 | 每个 demand 最大通量 `>1e-7` |
| `NP_BIOMASS` | 物种特异 biomass 组成 | 有实测或来源清楚的替代数据才可标记 validated |
| `NP_GAM_NGAM` | GAM/NGAM | 有物种特异生长/维护数据拟合后才可标记 validated |
| `MODERN_TASKS` | 物种和项目特异代谢任务 | 任务定义、条件、禁止旁路与模型哈希绑定 |

biomass precursor 可达不等于 biomass 系数准确。HX308 v0.2 的 provisional biomass 和 maintenance 因此保留 `NOT_VALIDATED`。

### C. 稳态解与解空间

| ID | 分析 | 当前固定参数 |
| --- | --- | --- |
| `FBA` | 最大 biomass | 配置的 baseline condition |
| `pFBA` | 在最优生长下最小总通量 | COBRApy `pfba` |
| `FVA-100` | 最优生长处 alternate optima | `fraction_of_optimum=1.0` |
| `FVA-90` | 允许 10% 生长松弛后的通量范围 | `fraction_of_optimum=0.9` |
| `NP89` | reduced costs 与 metabolite shadow prices | baseline FBA dual values |

FVA 每个反应独立求上下界，不表示反应范围之间的相关性。全模型随机 flux sampling、EFM/EFV 和全枚举 alternate optima 不是基础发布硬门禁；当研究问题需要完整解空间分布时另开分析配置，不能把未运行的扩展分析伪装成 FVA 已覆盖。

质量/电荷残差使用 `1e-9` 的化学计量比较容差；所有求解器产生的生长、摄取、demand、产物、active-flux、FVA 含零性和相应 PASS/布尔判定统一使用 `1e-7` 通量阈值。低于或等于该阈值的最优值规范化为计算零，不能在报告中同时显示 `0.0` 和阳性状态。

### D. 必需性与遗传扰动

| 分析 | 范围与分类 |
| --- | --- |
| 单基因敲除 | 配置的每个核心培养条件；生长比 `<0.01` 为 strict essential，`<0.5` 为 severe defect |
| 单反应敲除 | 与单基因相同条件和阈值 |
| 双基因敲除 | 同一反应中共同出现、且单敲生长比均不低于 0.5 的基因对；为控制组合爆炸，默认跳过含超过20个基因的单反应 |
| 产物基因依赖 | 对配置的重点产物单独最大化后执行单基因敲除；产物比 `<0.01` 为 product-essential |

双敲结果是有明确候选空间的 targeted screen，不得表述为全基因组所有二元组合的穷举。没有 CRISPR、转座或敲除实验时，只能报告 predicted essentiality，不能计算 accuracy、precision、recall、specificity 或 MCC。

### E. 培养条件、营养源和鲁棒性

每个模型至少包含一个定义培养条件。固定执行：

1. 所有项目培养基的 positive-growth smoke test；
2. 碳、氮、硫、磷源逐一替换；
3. 主要碳源、氧和氮摄取上限的单参数 robustness curve；
4. 若有实测 growth/no-growth 表型，追加 confusion matrix、accuracy、balanced accuracy、precision、recall、specificity 和 MCC。

为可比较性，HX308 的碳源按 `60 C-mmol`、氮源按 `2 N-mmol`、硫/磷源按 `1 mmol` 元素供给归一。每个阳性结果还必须报告候选 source exchange 的实际摄取通量；只有生长阳性且该来源实际被摄取才标记 `supports_growth`。含碳的氮源可能同时贡献碳，因此只解释为配置培养基下的可利用性预测。摄取上限不是由培养基 `g/L` 自动换算的真实摄取率。

### F. 产物与代谢工程输出

每个重点产物必须声明唯一 metabolite demand 或 secretion exchange、禁止直接摄取相同产物，并在定义培养基中执行：

- 最大理论产物通量；
- `0、0.1、0.25、0.5、0.75、0.9、1.0` 最大生长比例下的最小/最大产物通量；
- 单一已知碳源时的理论 carbon-mol yield；
- 重点产物的 product-essential genes。

生产包络证明的是化学计量可行域。没有实测底物摄取、DCW、产物浓度和时间时，禁止换算或表述为真实 `g/L`、生产强度或发酵时间。含 `R` 基团或无确定分子式的 aggregate TAG 只报告通量，不报告质量或 carbon-mol yield。

### G. 需要外部数据才能完成的验证

以下项目保留在清单中，但没有数据时必须显示 `NOT_AVAILABLE/NOT_VALIDATED`：

- 生长/不生长表型混淆矩阵；
- 基因必需性实验准确率；
- 生长率、底物摄取率、分泌率和通量相关性；
- 物种特异 biomass、GAM 和 NGAM；
- `13C` flux validation；
- ecGEM 的总蛋白池、蛋白丰度、`kcat` 和酶饱和度。

## 标准输出

每次运行生成：

- `benchmark_summary.json`：机器可读汇总和解释状态；
- `run_manifest.json`：模型、配置和每个输出的 SHA-256；
- `checklist.tsv`：本协议每项的状态；
- `annotation_coverage.tsv`、`mass_charge_audit.tsv`、`blocked_reactions.tsv`；
- `growth_conditions.tsv`、`robustness.tsv`、`nutrient_source_screen.tsv`；
- `biomass_precursors.tsv`；
- `gene_essentiality.tsv`、`reaction_essentiality.tsv`、`targeted_double_gene_deletion.tsv`；
- `flux_solutions.tsv`、`shadow_prices.tsv`、`flux_variability.tsv`；
- `product_feasibility.tsv`、`production_envelopes.tsv`、`product_gene_dependencies.tsv`；
- `external_evidence.tsv` 与结果 `README.md`。

所有浮点数按小数点后 7 位规范化；这与默认 LP 求解可行性容差相称，避免把数值基选择造成的亚容差差异伪装成生物学精度。删除分析按稳定 ID 顺序执行，JSON 禁止 `NaN/Infinity`；相同模型、配置和环境的同路径复跑必须产生相同 manifest。配置必须声明预期模型 SHA-256；每项外部 QA 必须声明非空 JSON 数组状态白名单，并通过模型身份字段、预期工件 SHA-256 或二者同时绑定。状态字段必须真实存在，且只按 JSON 标量的值和类型严格匹配（例如布尔 `false` 不等于整数 `0`）；`null`、容器和空字符串不能进入白名单。声明的任一身份/工件哈希、内部状态或文件存在性不符合配置时，均在昂贵分析开始前失败；缺失值不能作为通过。

## HX308 v0.2 运行命令

```bash
PYTHONPATH=src .venv/modeling/bin/python scripts/run_standard_gsmm_benchmark.py \
  --config config/hx308_v02_standard_benchmark.json \
  --output reports/hx308-v02-standard-benchmark
```

## 后续模型复用与比较

1. 复制 JSON 配置，只修改模型路径、预期 SHA-256、biomass、培养条件、营养交换和产物目标。
2. 保持 schema、阈值、FVA fractions、growth fractions 和状态语义不变；如确需改变，升级 schema 并说明比较不可直接等价的字段。
3. 运行标准基准。
4. 将任意多个 summary 聚合：

```bash
PYTHONPATH=src .venv/modeling/bin/python scripts/compare_standard_gsmm_benchmarks.py \
  --summary reports/model-a-standard-benchmark/benchmark_summary.json \
  --summary reports/model-b-standard-benchmark/benchmark_summary.json \
  --output reports/gsmm-standard-benchmark-comparison.tsv
```

跨模型比较表固定包含规模、GPR/formula/charge 覆盖率、baseline growth、open-exchange blocked reactions、必需基因/反应、targeted synthetic lethals、DHA/EPA/TAG 最大通量和实验验证状态。不同模型的绝对通量只有在培养基、uptake bounds、biomass 和单位一致时才能作定量比较。
