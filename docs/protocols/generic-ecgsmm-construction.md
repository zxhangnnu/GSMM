# 非模式物种 ecGSMM 通用构建协议

> 文档状态：通用可执行协议（skill-ready source）
> 适用对象：已经按 Stage 1 协议发布 Simulation-qualified GEM、Evidence-complete reconstruction、冻结蛋白组和目标物种 GPR 的物种
> 阶段目标：在基础 GSMM 上加入酶催化容量和蛋白资源限制，构建可追溯的 enzyme-constrained GSMM（ecGSMM）
> 上游协议：[非模式物种基础 GSMM 通用构建协议](generic-gsmm-reconstruction.md)

## 1. 总体流程

```text
基础 GSMM 与酶映射冻结
→ 多工具 EC 编号复核
→ ecModel 结构构建
→ 分子量与 kcat 多来源参数化
→ 酶容量和总蛋白池约束
→ 实验数据校准与蛋白质组整合
→ 不确定性分析、独立验证与发布
→ 最终 ecGSMM
```

Stage 1 的 Simulation-qualified GEM 回答“哪些反应已满足模拟准入条件、由哪些基因控制、在什么区室发生”；Evidence-complete reconstruction 保留候选和未决证据。ecGSMM 进一步回答“在有限酶资源和催化能力下，这些已准入反应能够运行多快”。不能把 Evidence-complete 中尚未通过的候选直接酶约束化，也不能用放宽蛋白池或批量调大 `kcat` 掩盖基础 GSMM 的网络错误。

### 1.1 方法学依据和实现选择

本协议以 GECKO 3.0 的已发表 Nature Protocols 为主要方法学主线。该协议将 ecModel 建设分为结构扩展、周转参数整合、模型调优、蛋白质组整合和模拟分析五部分，并明确允许在实验动力学不足时引入深度学习预测参数。

实现时应先冻结框架和版本：

- GECKO 3：canonical full ecModel 的首选方法学参考；
- geckopy：需要 Python/SBML 表达及酶约束与其他约束联合分析时的候选；
- ECMpy、sMOMENT/AutoPACMEN：简化或独立对照实现；
- 自定义 Python：只有在小模型上与已发表实现完成语义和数值一致性比较后才能作为生产实现。

不同框架对同工酶、复合体、蛋白池和已测蛋白的表示并不完全相同，不能把参数和约束结构直接混用。每次执行应建立 `ec_framework_registry.tsv`，记录论文、软件版本、commit/release、许可证、运行环境、选用理由和与权威实现的差异。

## 2. 开始条件与输入数据

### 2.1 必须满足的上游条件

- Stage 1 Simulation-qualified GEM 已通过化学、拓扑、培养基、正负表型、能量安全和代谢任务验证；
- Evidence-complete reconstruction 及其候选、冲突和拒绝账本已冻结，可供回查但不直接作为 ecModel 底模；
- canonical SBML、模型版本和 SHA-256 已冻结；
- 目标物种 Protein FASTA 和 gene/protein ID 对照已冻结；
- 正式 GPR 可解析，并区分同工酶、复合体和无基因反应；
- 反应区室已经定义；
- EC、定位和 GPR 的未决项有显式清单。

如果底模在合理培养条件下不能完成基础代谢任务，应先修复 GSMM，不能进入参数校准。

### 2.2 最低必需输入

| 数据 | 最低要求 | 用途 |
| --- | --- | --- |
| Simulation-qualified GEM | canonical SBML、版本、哈希 | 化学计量底模 |
| Evidence-complete reconstruction | canonical 工件、证据账本、版本和哈希 | 回查未决反应和 Stage 1 裁决，不直接施加酶容量 |
| Protein FASTA | 与 GPR gene ID 可映射 | 分子量和序列相似性 |
| GPR | 同工酶/复合体逻辑可解析 | 酶反应映射 |
| EC 与功能证据 | 允许有缺口，但需有状态 | `kcat` 检索和迁移 |
| 反应区室 | 至少对酶促反应定义 | 区室化酶资源 |
| 动力学数据源或预测工具 | 至少可访问实验数据库、亲缘参数或一种可审计预测路线 | 生成 `kcat` 候选 |
| 总蛋白含量 | 实测或带不确定区间的文献估计 | 总蛋白池 |
| 至少一个定量培养条件 | 生长率、底物摄取或产物分泌之一 | 校准和可行性检查 |

### 2.3 推荐和可选数据

| 数据 | 价值 | 优先级 |
| --- | --- | --- |
| 匹配培养条件的总蛋白含量 | 直接定义总蛋白池 | 高 |
| 绝对定量蛋白质组 | 直接限制单酶丰度 | 最高的可选增强 |
| 相对蛋白质组 | 比较条件间酶分配 | 中高，不能直接冒充绝对容量 |
| 底物/氧摄取和产物分泌速率 | 校准交换通量和呼吸 | 高 |
| 酶活或纯化酶动力学 | 修正关键 `kcat` | 高但成本较高 |
| `13C`-MFA | 内部反应组和通量验证 | 高 |
| 亚细胞蛋白质组 | 区室化蛋白池 | 中高 |
| RNA-seq | 缺失蛋白组时提供表达支持 | 中，仅作软证据 |
| 胞内绝对代谢组 | 热力学或条件验证 | 可选，不是 ecGSMM 核心必需 |

## 3. 通用执行规则

1. canonical 基础 GSMM 保持不变；ecGSMM 是其可追溯派生物。
2. 每个酶约束必须追溯到 protein、reaction、GPR、MW、`kcat`、区室和来源。
3. 实测、亲缘迁移、数据库泛化、机器学习预测和默认值必须分级保存。
4. 统一 `kcat` 单位为 `s^-1`，蛋白量和通量基准必须显式记录。
5. 同一个实验观测不能同时用于参数拟合和独立验证。
6. 缺失参数可以使用亲缘迁移、机器学习预测、酶类统计分布或保守默认区间，使模型保持可运行；但必须保留来源类别和不确定性，不产生伪实验值。
7. 参数校准优先调整全局少量参数，不批量放大单酶 `kcat` 追求拟合。
8. 第二阶段发现错误反应、GPR、复合体或区室时，反馈修改基础 GSMM 并更新上游版本。

建议在配置中冻结：

```yaml
base_model_id: <gsmm_id_and_version>
base_model_sha256: <sha256>
protein_set_version: <version>
ec_framework: <gecko3|ecmpy|autopacmen|validated_python>
kcat_unit: 1 / second
protein_pool_basis: gram_protein / gram_dry_weight
default_condition: <condition_id>
```

### 3.1 缺乏动力学或蛋白组数据时如何继续

预测 `kcat`、同源迁移和默认参数都可以用于 ecGSMM。使用顺序和结果解释应遵循：

1. 有目标物种实验值时优先使用实验值；
2. 没有目标物种值时，使用亲缘物种高相似同源酶；
3. 没有合适同源值时，使用相同 EC、底物和方向的数据库分布；
4. 数据库仍缺失时，使用经过适用域检查的 `kcat` 预测模型；
5. 无可靠预测时，使用酶类别统计中位数或保守区间，而不是假装获得精确值。

预测值可以进入正式可运行 ecGSMM，但必须同时满足：

- 保存预测模型、版本、输入序列、底物/反应表示和输出；
- 不覆盖目标物种或更高等级的实验参数；
- 给出置信等级或参数区间；
- 对关键结论进行单参数和全局敏感性分析；
- 报告模型结果由多少实测、亲缘、数据库、预测和默认参数支撑。

没有绝对蛋白质组时，可先建立总蛋白池 ecGSMM：总蛋白含量优先使用匹配条件实测值，其次使用亲缘物种或同类生物的文献区间；未测单酶共享公共蛋白池。没有可靠单点值时，应运行保守、中位和宽松三个参数情景，报告稳定结论和不稳定结论。相对蛋白质组可以分配条件间比例，但必须由总蛋白或少量绝对蛋白锚定后才能转成绝对容量。

这类模型应标记为 `provisional_parameterized` 或等价状态；它仍然可以用于假设生成、瓶颈筛选和实验优先级设计，但不能把预测产率解释成已经完成物种特异实验验证。

## 4. 步骤一：冻结基础 GSMM 与基因—蛋白—反应—区室映射

### 4.1 目标

把基础 GSMM 整理成可以计算蛋白成本和匹配动力学参数的标准酶目录。

### 4.2 操作清单

- [ ] 从模型提取全部反应、GPR、gene 和区室；
- [ ] 将反应分类为 enzymatic、transport、spontaneous、exchange、demand、sink、biomass 等；
- [ ] 将每个 GPR gene 映射到唯一或明确的蛋白序列；
- [ ] 将 GPR 解析为 Boolean AST，而不是仅处理文本字符串；
- [ ] 区分同工酶（`OR`）、必需复合体亚基（`AND`）和多功能蛋白；
- [ ] 导入第一阶段 reaction-level 与 protein-level EC 候选，最终复核留给步骤二；
- [ ] 确定酶催化反应的区室；
- [ ] 标记基因截短、融合、序列缺失、复合体组成未知和定位冲突；
- [ ] 为每个酶反应分配 `ready`、`provisional`、`blocked` 或 `not_applicable`；
- [ ] 将会改变基础模型生物学含义的问题反馈到 GSMM，不在 ecGSMM 中静默修补。

### 4.3 推荐工具

- COBRApy、libSBML：模型、GPR 和注释提取；
- DIAMOND/BLAST：protein ID 和序列核对；
- 自定义脚本：GPR AST、复合体、同工酶和 readiness 分类。

### 4.4 可选组学增强

- 全长转录组和蛋白基因组学：修正序列截短、融合和异构体；
- 蛋白质组：确认代谢酶存在；
- 亚细胞蛋白质组：解决区室冲突；
- 蛋白互作或复合体实验：确认 `AND` 关系和亚基组成。

### 4.5 产出与完成标准

- `enzyme_reaction_mapping.tsv`；
- `enzyme_constraint_readiness.tsv`；
- 每条准备约束的反应都有可追溯 protein、GPR 和区室；
- spontaneous、exchange、demand 等不适用反应不会被强行匹配酶；
- 所有反馈到基础 GSMM 的问题已经版本化处理或明确阻塞。

## 5. 步骤二：多工具 EC 编号复核

### 5.1 目标

第一阶段的 EC 注释可以支持 GSMM 反应和 GPR，但 ecGSMM 需要更精细的 enzyme–reaction–EC 关系来检索 `kcat`。第二阶段应继承全部原始候选和评分，并针对进入酶约束的蛋白重新裁决，不能只取模型中已有的一个 EC 字符串。

### 5.2 操作清单

- [ ] 导入第一阶段 `ec_tool_registry.tsv`、原始候选和综合评分；
- [ ] 按当前公开 benchmark、可运行性和许可证选择多个互补的 EC 工具，冻结版本；
- [ ] 至少覆盖 curated homology、profile/orthology/domain 支持和直接 EC 预测三类证据；
- [ ] 可选支持工具包括 Swiss-Prot 同源、KOfam、eggNOG、InterPro 和 Mantis；直接 EC 预测可包括 PRIAM、EFICAz、CLEAN、DeepEC/DeepECtransformer 或后续经过独立评估的方法；
- [ ] 保存完整 EC、部分 EC、multi-label 和无调用，不用多数投票强制唯一结果；
- [ ] 按全长同源、结构域/催化残基、底物、反应方向、通路、区室和跨工具一致性综合评分；
- [ ] 对共享数据库或训练来源的工具去相关，避免重复增加置信度；
- [ ] 对每个 enzyme–reaction pair 输出最终 EC、备选 EC、分数、等级和裁决原因；
- [ ] exact EC 不足时允许使用 partial EC 检索参数分布，但必须降低 `kcat` 匹配等级；
- [ ] 多功能蛋白可以为不同反应保留不同 EC，不要求 gene–EC 一对一。

建议复用第一阶段的 EC 评分结构，并额外加入反应特异性：

```text
EC_reaction_score =
  stage1_EC_score
  + reaction_substrate_direction_support
  + compartment_and_complex_support
  - reaction_specific_conflicts
```

只有达到预设门槛的完整 EC 才作为 exact `kcat` 检索键；`ambiguous` 或 partial EC 仍可以用于扩大候选搜索，但不得伪装成精确功能验证。

反应和通路上下文只用于一致性检查或候选裁决，不能在缺少序列、结构域或催化证据时单独制造 exact EC。

### 5.3 推荐工具和数据库

- COBRApy、libSBML：模型、GPR 和注释提取；
- UniProt、KEGG、BRENDA：protein/EC 核对；
- eggNOG、KOfam、InterPro：补充功能证据；
- DIAMOND/BLAST：目标蛋白与动力学来源蛋白的相似性；
- 自定义脚本：GPR AST、复合体、同工酶和 readiness 分类。

### 5.4 可选组学增强

- 全长转录组和蛋白基因组学：修正序列截短、融合和异构体；
- 蛋白质组：确认代谢酶存在；
- 亚细胞蛋白质组：解决区室冲突；
- 蛋白互作或复合体实验：确认 `AND` 关系和亚基组成。

蛋白质组和 RNA-seq 支持蛋白/基因存在，但通常不能直接确认高度相近的 EC 底物特异性。靶向底物转化、酶活、基因敲除/互补或纯化蛋白实验可以直接提升 EC 裁决等级。

### 5.5 标准输出表

`enzyme_reaction_mapping.tsv` 至少包含：

```text
gene_id
protein_id
protein_sequence_sha256
reaction_id
reaction_direction
gpr
enzyme_entity_id
isozyme_group
complex_id
subunit_stoichiometry
ec_number
ec_alternatives
ec_score
ec_status
compartment
evidence_level
parameterisation_status
reason
```

### 5.6 完成标准

- EC 由多个互补工具和反应上下文综合裁决，相关工具没有被重复计分；
- EC 或定位缺失不被伪装成已解决；
- EC 候选、分数、工具版本和最终选择可以重复计算。

## 6. 步骤三：构建 ecModel 结构

### 6.1 目标

按照冻结的框架把基础 GSMM 扩展为显式 enzyme usage 结构，同时保持基础反应化学和可追溯 ID 不变。

### 6.2 操作清单

- [ ] 选择 GECKO 3、geckopy、ECMpy、AutoPACMEN 或经验证的自定义实现；
- [ ] 在小模型上验证可逆拆分、同工酶、复合体、共享酶和蛋白池语义；
- [ ] 按框架要求拆分正向与反向催化；
- [ ] 为同工酶建立独立 enzyme usage；
- [ ] 为多亚基复合体建立亚基消耗关系；
- [ ] 一个蛋白催化多个反应时共享有限容量；
- [ ] 保留基础反应到派生反应、酶实体和 usage reaction 的 crosswalk；
- [ ] 明确选择 full ecModel 或简化 pooled/light 表示；计划整合单酶蛋白组时优先 full ecModel；
- [ ] 验证结构扩展没有改变反应化学、培养基和基础代谢任务；
- [ ] 冻结框架版本、solver、容差和构建配置。

### 6.3 可选输入

- 蛋白互作和复合体计量：改进复合体结构；
- 亚细胞蛋白质组：支持区室化 enzyme entity；
- 绝对蛋白质组：帮助决定是否需要 full ecModel，但本步骤暂不施加条件特异上限。

### 6.4 产出与完成标准

- 未参数化的 ecModel 结构；
- `ec_framework_registry.tsv`；
- `base_to_ec_reaction_crosswalk.tsv`；
- `enzyme_usage_registry.tsv`；
- 小模型语义对照与基础任务回归报告；
- 每个派生结构都可追溯到基础 GSMM，未暗中改变化学或 GPR 含义。

## 7. 步骤四：计算蛋白分子量、解析酶复合体并匹配 `kcat`

### 7.1 目标

为每个酶实体建立蛋白质量成本，为每个催化方向匹配具有来源和可信度的 `kcat`。

### 7.2 分子量操作清单

- [ ] 从冻结蛋白序列计算单体分子量；
- [ ] 记录是否使用全长蛋白或已知成熟蛋白序列；
- [ ] 根据亚基计量计算复合体分子量；
- [ ] 无亚基计量时保留未知状态或明确暂定假设；
- [ ] 一个蛋白参与多个反应时复用同一蛋白实体；
- [ ] 检查异常短、异常长和含未知残基蛋白。

推荐工具：Biopython `Bio.SeqUtils.ProtParam`、EMBOSS `pepstats`，或所选 ecModel 框架的 MW 计算模块。

示例：

```python
from Bio.SeqUtils.ProtParam import ProteinAnalysis

mw_da = ProteinAnalysis(sequence.replace("*", "")).molecular_weight()
```

复合体质量按明确的亚基计量计算：

```text
MW_complex = Σ(stoichiometry_i × MW_subunit_i)
```

### 7.3 `kcat` 匹配顺序

按照以下优先级匹配，不能让低等级值覆盖高等级值：

1. 目标物种、相同酶、相同底物和相同反应方向的实测值；
2. 目标物种相同 EC 或明确同工酶实测值；
3. 亲缘物种高相似同源蛋白、相同底物和方向；
4. BRENDA、SABIO-RK 等数据库中相同 EC、底物和方向；
5. 经序列、底物和反应上下文检查的机器学习预测；
6. 经敏感性分析证明不主导结论的酶类默认区间。

### 7.4 `kcat` 多来源候选、模型集成与综合评分

当实验和数据库参数不足时，可以同时运行多个公开、可审计的 `kcat` 预测模型。工具应依据当时的独立 benchmark、目标物种/酶类适用性、底物输入能力、许可证和可重复运行性选择，而不是永久写死一个“SOTA”名称。

建议候选来源包括：

- BRENDA、SABIO-RK 等实验数据库；
- 亲缘物种高相似同源酶迁移；
- TurNuP、DLKcat、UniKP、CatPred 或后续经过独立评估的预测模型；
- 按 EC/酶类建立的经验分布和保守默认区间。

对每个 enzyme–reaction–direction 建立候选集合，并保存：来源类型、工具/数据库版本、来源蛋白、序列相似性、EC、底物、方向、温度、pH、原始值、统一值、预测适用域和不确定性。

综合评分可以采用以下结构：

```text
kcat_score =
  w1 × experimental_evidence
  + w2 × target_source_sequence_similarity
  + w3 × EC_specificity
  + w4 × substrate_and_direction_match
  + w5 × taxonomy_and_condition_match
  + w6 × independent_model_agreement
  - applicability_and_conflict_penalties
```

权重应在看到最终表型拟合前冻结，并通过已知动力学数据或留出 benchmark 校准。多个预测模型使用相近训练集时必须归入相关证据组，不能把它们的相同偏差当成多份独立支持。

蛋白组、交换通量和 `13C`-MFA 用于校准或验证整合后的酶容量，不应在同一数据拆分中同时参与 `kcat` 候选打分和独立验证。

最终参数选择规则：

1. 高等级实验值优先，不被模型预测覆盖；
2. 来源和条件足够匹配时选择最高等级候选，并保留其他值；
3. 多个同等级、可比较的预测值可在对数尺度做证据加权中位数/分位区间，不直接算术平均；
4. 模型分歧较大时扩大不确定区间，运行保守/中位/宽松情景；
5. 只有一个低可信预测时仍可用于模型，但标记 `predicted_single_model_low_confidence`；
6. 缺少可用预测时使用酶类统计区间，并将该反应列为优先实验对象。

### 7.5 `kcat` 操作清单

- [ ] 区分 `kcat`、specific activity、`Vmax`、`Km` 和 catalytic efficiency；
- [ ] 统一为 `s^-1`，保存原始单位和换算公式；
- [ ] 保存来源物种、蛋白 accession、EC、底物、方向、温度、pH 和文献；
- [ ] 计算来源蛋白与目标蛋白的序列 identity、coverage 和相似性；
- [ ] 对正向和反向反应分别匹配参数；
- [ ] 对泛化 EC 和底物不一致降级；
- [ ] 多个可用值时保存全部候选和最终选择规则；
- [ ] 对预测值保存模型名称、版本、输入和适用域信息；
- [ ] 将共享训练集或数据库的预测模型归为相关证据组；
- [ ] 保存多模型综合方法、权重、最终点估计和不确定区间；
- [ ] 为每个参数分配来源类别、证据等级和不确定区间。

### 7.6 推荐数据库、工具和模型

- 实验数据库：BRENDA、SABIO-RK；
- 蛋白信息：UniProt；
- 相似性：DIAMOND、BLAST；
- 框架工具：GECKO 参数匹配工具或项目内可复现脚本；
- 可选预测：TurNuP、DLKcat、UniKP、CatPred 或经过验证的后续模型。

机器学习预测可以用于补缺并进入可运行模型，但不覆盖目标物种实测值；必须检查模型版本、训练集或适用域相似性、底物表示和预测不确定性。

### 7.7 可选实验和组学增强

- 关键酶纯化和动力学测定；
- 粗酶液 specific activity；
- 温度、pH 和盐度匹配的酶活实验；
- 蛋白复合体亚基计量测定。

绝对定量蛋白质组不能直接测量 `kcat`，但可以检验某个预测 `kcat` 是否会要求不可能的酶量；`13C`-MFA、底物摄取和生长数据可以验证整条反应容量是否合理。只有匹配底物和条件的酶动力学实验才能直接验证具体 `kcat`。

### 7.8 产出

- `protein_molecular_weights.tsv`；
- `enzyme_complexes.tsv`；
- `kcat_candidates.tsv`；
- `kcat_selected.tsv`；
- `kcat_tool_registry.tsv`；
- `kcat_model_consensus.tsv`；
- `parameter_provenance.tsv`；
- 参数覆盖率和证据等级报告。

### 7.9 完成标准

- 每个 MW 和 `kcat` 有单位、来源、版本和选择理由；
- 同工酶、复合体和反应方向没有被合并成一个模糊参数；
- 预测和默认参数可从结果中单独筛选；
- 多模型一致性按独立性和适用域计分，没有简单多数投票或盲目算术平均；
- 无实验参数时可使用带来源标签的预测值或区间假设，使模型保持可运行，但不能把它们登记为实验值。

## 8. 步骤五：建立酶容量和总蛋白池约束

### 8.1 目标

将反应通量与酶量连接，并限制细胞可用于代谢的总蛋白资源。

### 8.2 数学关系

单个酶催化反应的基本约束为：

```text
v_j ≤ kcat_j × E_j
```

总蛋白池的常见表达为：

```text
Σ(MW_i × E_i) ≤ P_metabolic
```

其中 `P_metabolic` 必须说明是实测代谢蛋白质量、总蛋白乘可分配比例，还是带不确定区间的临时估计。

### 8.3 操作清单

- [ ] 将步骤四的 MW 和 `kcat` 写入步骤三冻结的 ecModel 结构；
- [ ] 核对正反方向、同工酶、复合体和共享酶的参数使用；
- [ ] 为没有单酶测量的酶建立总蛋白池或未测酶池；
- [ ] 设置总蛋白含量、代谢酶比例和平均饱和度；
- [ ] 保持原始 GSMM reaction ID 与 ecModel 派生反应的 crosswalk；
- [ ] 检查质量、时间和干重单位是否一致；
- [ ] 检查添加约束前后，在无限蛋白条件下是否能够恢复基础 GSMM 能力；
- [ ] 不为 spontaneous、exchange、demand 或 biomass 反应虚构酶成本。

### 8.4 蛋白池参数来源

优先顺序为：匹配培养条件的总蛋白实测值、亲缘物种或同类生物的文献区间、带宽范围的临时估计。总蛋白、代谢酶比例和饱和度必须分别保存，不能把三者压成无法解释的单一拟合常数。

### 8.5 可选增强

- 按胞质、线粒体、过氧化物酶体等建立区室蛋白池；
- 为膜蛋白建立独立膜面积或膜蛋白池约束；
- 为分泌蛋白、核糖体或物种特异蛋白成本建立额外层；
- 预留绝对蛋白质组单酶上限接口；具体条件数据在步骤六整合。

这些增强需要相应实验或可靠文献支持；没有数据时不应增加过多自由参数。

### 8.6 产出

- 初始 ecGSMM；
- `enzyme_usage_registry.tsv`；
- `base_to_ec_reaction_crosswalk.tsv`；
- `protein_pool_config.yaml`；
- 构建日志、软件环境和模型 manifest。

### 8.7 完成标准

- 每条酶容量约束可追溯到蛋白、MW 和 `kcat`；
- 同工酶、复合体和多功能蛋白的资源使用符合所选框架语义；
- 单位检查通过；
- 放宽酶资源后可恢复基础 GSMM 的相应可行域；
- 添加酶约束没有暗中改变原始反应化学。

## 9. 步骤六：实验数据校准与蛋白质组整合

### 9.1 目标

先用有限、独立且有单位的生理数据校准 global ecGSMM，再按条件整合可用蛋白质组，形成不覆盖通用模型的条件特异层。

### 9.2 校准前的数据整理

每个观测必须记录：条件、培养基、时间点、重复、单位、gDW 基准、均值、误差和是否用于校准或验证。

最低推荐观测：

- 生长速率；
- 主要底物摄取速率；
- 主要产物分泌速率；
- 总蛋白含量或带范围的可靠估计。

### 9.3 操作清单

- [ ] 先按独立培养批次或条件划分 calibration 和 validation；
- [ ] 将培养基和交换速率映射到模型；
- [ ] 设置总蛋白含量和可分配给代谢酶的比例；
- [ ] 对未测酶设置公共蛋白池和合理不确定区间；
- [ ] 检查模型是否在实测生长率下可行；
- [ ] 识别造成不可行或异常限制的低可信参数；
- [ ] 优先调整蛋白比例、平均饱和度等少量全局参数；
- [ ] 只有在独立证据支持时调整单个 `kcat`；
- [ ] 保存原始值、调整值、原因和影响；
- [ ] 对多个条件联合校准，避免只拟合单一条件；
- [ ] 有绝对蛋白质组时，为实测酶设置带测量误差的上下界，其余酶继续进入未测蛋白池；
- [ ] 相对蛋白质组只有在总蛋白或绝对尺度锚定后才转换为容量；
- [ ] 为每个条件模型保存与 global ecGSMM 的差异，不永久删除低表达反应；
- [ ] 不把同一实验拆成伪独立校准集和验证集。

### 9.4 推荐工具

- COBRApy、所选 ecModel 框架的求解与校准函数；
- SciPy/Optuna 等可用于受控优化，但必须冻结目标函数和搜索范围；
- FVA、采样和参数敏感性脚本；
- 表型、蛋白组和交换通量的标准化处理脚本。

### 9.5 可选组学增强

- 绝对定量蛋白质组：直接限制单酶，最能提高条件特异 ecGSMM 精度；
- 相对蛋白质组：用于条件间比例变化，需锚定总蛋白或绝对尺度；
- 胞外定量代谢组：形成底物和产物交换速率；
- `13C`-MFA：按反应组和置信区间校准或留作独立验证；
- 酶活数据：修正全局敏感且低可信的关键酶；
- 发酵时间序列：后续建立阶段模型或动态 ecGSMM。

RNA-seq 不能直接转换为酶浓度；没有蛋白质组时只能作为表达支持或条件权重。

### 9.6 产出

- `experimental_conditions.tsv`；
- `calibration_validation_split.tsv`；
- `parameter_adjustments.tsv`；
- 校准后的 ecGSMM；
- 可选条件特异 proteomics ecGSMM；
- 校准拟合和残差报告。

### 9.7 完成标准

- 校准和验证数据来源独立或角色明确；
- 所有定量值有单位和误差；
- 参数调整数量受控且理由可追溯；
- 模型不是依靠少数无限放大的 `kcat` 才可行；
- 已测蛋白和未测蛋白池的资源没有重复计算；
- 无匹配实验数据时，模型明确标记为 provisional ecGSMM。

## 10. 步骤七：不确定性分析、独立验证与发布

### 10.1 目标

证明酶约束在结构、数值和生物学上合理，并量化参数不确定性和相对基础 GSMM 的改进。

### 10.2 结构和数值验证

- [ ] canonical ecModel 能稳定保存和重建；
- [ ] base GSMM 与 ecGSMM 反应 crosswalk 完整；
- [ ] 所有酶、复合体、MW、`kcat` 和蛋白池单位一致；
- [ ] 约束矩阵无未连接酶变量和重复消耗；
- [ ] 无限蛋白条件下的恢复测试通过；
- [ ] 求解状态、容差和 solver 版本被记录；
- [ ] 基础 GSMM 的能量安全和关键代谢任务仍然通过。

### 10.3 生物学验证

- [ ] 比较基础 GSMM 与 ecGSMM 的最大生长率；
- [ ] 比较底物摄取、氧气需求和产物分泌；
- [ ] 检查总蛋白池和主要酶的使用比例；
- [ ] 检查是否有单个低可信酶异常控制全局结果；
- [ ] 用未参与校准的培养条件验证生长和交换；
- [ ] 有数据时比较绝对蛋白丰度、酶使用量和 `13C` 内部通量；
- [ ] 有基因扰动数据时比较生长或产物表型；
- [ ] 报告模型不能解释的条件和观测。

### 10.4 敏感性和不确定性

至少分析：

- 总蛋白含量；
- 可分配代谢酶比例；
- 平均酶饱和度；
- 低可信和机器学习预测 `kcat`；
- 复合体亚基计量；
- 条件特异生物量和交换边界。

应报告结论在合理参数区间内是否稳定，而不是只报告一组最优参数。

### 10.5 建议版本层次

1. `ecGSMM-global`：总蛋白池约束，允许大量酶使用数据库或预测参数；
2. `ecGSMM-proteomics`：可选，加入条件匹配的绝对蛋白组；
3. `ecGSMM-condition-*`：可选，为多个培养阶段或环境建立条件模型；
4. `dynamic-ecGSMM`：可选，仅在有足够时间序列时建立。

### 10.6 发布产物

- canonical ecGSMM 和可重建脚本；
- 基础 GSMM 版本与哈希；
- `enzyme_reaction_mapping.tsv`；
- MW、复合体和 `kcat` 全部参数表；
- 蛋白池和条件配置；
- 参数来源、证据等级和缺失覆盖报告；
- 校准、独立验证和敏感性报告；
- 软件、数据库、预测模型、许可证和输入输出 manifest。

### 10.7 完成标准

- 每个酶约束都能追到目标蛋白和参数来源；
- 实测、数据库、亲缘迁移、机器学习和默认参数覆盖率分别报告；
- 至少一个未参与校准的数据集完成验证，或明确声明尚无独立验证；
- 关键结论通过参数敏感性和不确定性检查；
- ecGSMM 的改进不以破坏基础 GSMM 的化学和任务为代价；
- 所有失败案例、低可信参数和适用范围被保留。

## 11. 可供智能体执行的最终检查清单

- [ ] 基础 GSMM、蛋白组、GPR、区室和哈希已冻结；
- [ ] 全部反应完成酶适用性分类；
- [ ] gene–protein–reaction–EC–compartment 映射可追溯；
- [ ] EC 使用多个互补工具生成候选，并完成去相关综合评分与反应特异裁决；
- [ ] GPR 已解析为同工酶和复合体结构；
- [ ] MW、亚基计量和异常蛋白已检查；
- [ ] `kcat` 按物种、蛋白、底物、方向和条件分级匹配；
- [ ] 缺失 `kcat` 使用多个适用模型生成候选，并保存共识值和不确定区间；
- [ ] 所有单位和换算可复核；
- [ ] 机器学习预测值和默认值没有覆盖实验值；
- [ ] 已选择单一 canonical ecModel 框架；
- [ ] ecModel 结构通过小模型语义对照，base-to-ec crosswalk 完整；
- [ ] 酶容量、同工酶、复合体和蛋白池语义正确；
- [ ] 总蛋白含量和代谢酶比例有来源或不确定区间；
- [ ] 校准集与验证集角色分开；
- [ ] 参数调整保留原值、理由和影响；
- [ ] 基础代谢任务、能量安全和无限蛋白恢复测试通过；
- [ ] 生长、交换、蛋白或内部通量完成独立验证；
- [ ] 总蛋白、饱和度和低可信 `kcat` 完成敏感性分析；
- [ ] 最终模型、参数、脚本、环境和 manifest 能重复构建；
- [ ] 所有未决项、失败条件和适用范围均被报告。

## 12. 未来沉淀为 Skill 时的模块边界

本协议可以直接拆为七个独立 skill/workflow 模块：

```text
ec-map
  输入：基础 GSMM + protein set
  输出：enzyme_reaction_mapping.tsv

ec-ecnumber
  输入：enzyme mapping + EC tools/evidence
  输出：reaction-specific EC consensus

ec-structure
  输入：基础 GSMM + enzyme mapping + framework config
  输出：unparameterized ecModel structure + crosswalk

ec-kinetics
  输入：ecModel structure + sequences + kinetic databases/models
  输出：MW + complexes + selected kcat + uncertainty

ec-pool
  输入：ecModel structure + enzyme parameters + protein pool config
  输出：initial ecGSMM

ec-calibrate-omics
  输入：initial ecGSMM + calibration observations + optional proteomics
  输出：global/condition ecGSMM + adjustment ledger

ec-validate
  输入：calibrated ecGSMM + independent observations
  输出：validation + sensitivity + release bundle
```

每个模块都应支持仅执行检查、从断点恢复和在缺少可选组学时以 `PASS_WITH_DECLARED_GAPS` 结束；只有缺少基础 GSMM、蛋白序列、GPR 或无法构建任何蛋白资源边界时才应阻塞整个第二阶段。

## 13. 主要方法文献

执行时应保存论文版本、软件 release/commit、许可证和访问日期；下列文献构成本协议的方法学基线：

1. Sánchez et al. GECKO 原始方法，*Molecular Systems Biology* (2017), [doi:10.15252/msb.20167411](https://doi.org/10.15252/msb.20167411)。
2. Domenzain et al. GECKO 2.0 与系统发育/EC 层级 `kcat` 匹配，*Nature Communications* (2022), [doi:10.1038/s41467-022-31421-1](https://doi.org/10.1038/s41467-022-31421-1)。
3. Chen et al. GECKO Toolbox 3.0 完整重建协议，*Nature Protocols* (2024), [doi:10.1038/s41596-023-00931-7](https://doi.org/10.1038/s41596-023-00931-7)。
4. Carrasco Muriel et al. geckopy 3.0 的 SBML/Python 实现，*Microbiology Spectrum* (2023), [doi:10.1128/spectrum.01705-23](https://doi.org/10.1128/spectrum.01705-23)。
5. Mao et al. ECMpy，*Biomolecules* (2022), [doi:10.3390/biom12010065](https://doi.org/10.3390/biom12010065)。
6. Bekiaris and Klamt. sMOMENT/AutoPACMEN，*BMC Bioinformatics* (2020), [doi:10.1186/s12859-019-3329-9](https://doi.org/10.1186/s12859-019-3329-9)。
7. Yu et al. CLEAN EC 预测，*Science* (2023), [doi:10.1126/science.adf2465](https://doi.org/10.1126/science.adf2465)。
8. Kim et al. DeepECtransformer，*Nature Communications* (2023), [doi:10.1038/s41467-023-43216-z](https://doi.org/10.1038/s41467-023-43216-z)。
9. Davoudi et al. EC-Bench，*Bioinformatics Advances* (2026), [doi:10.1093/bioadv/vbag004](https://doi.org/10.1093/bioadv/vbag004)。
10. Li et al. DLKcat，*Nature Catalysis* (2022), [doi:10.1038/s41929-022-00798-z](https://doi.org/10.1038/s41929-022-00798-z)。
11. Kroll et al. TurNuP，*Nature Communications* (2023), [doi:10.1038/s41467-023-39840-4](https://doi.org/10.1038/s41467-023-39840-4)。
12. Yu et al. UniKP，*Nature Communications* (2023), [doi:10.1038/s41467-023-44113-1](https://doi.org/10.1038/s41467-023-44113-1)。
13. Boorla and Maranas. CatPred 与预测不确定性，*Nature Communications* (2025), [doi:10.1038/s41467-025-57215-9](https://doi.org/10.1038/s41467-025-57215-9)。

访问日期：2026-07-20。新工具只有在许可证允许、能够本地或授权运行，并完成与上述基线的统一 benchmark 后，才能替换 canonical 方法或进入多模型共识。
