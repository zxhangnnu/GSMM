# Stage 1 GSMM 对比构建与消融实验执行协议

> 用途：一次性完成 Stage 1 GSMM 构建创新所需的传统基线、现代对照、完整方法、消融模型和 benchmark
>
> 主方法协议：[`generic-gsmm-reconstruction.md`](generic-gsmm-reconstruction.md)
>
> 当前工程基线：`iHX308 v0.2`
>
> 本协议只规定比较实验、计算复用和执行治理，不把尚未运行的结果写成既成事实

## 1. 给新对话的任务定义

新对话接到本文件后，应把任务理解为：

> 从冻结的目标物种输入和已有原子证据出发，一次性构建 Stage 1 方法验证所需的传统单模板模型、传统多模板模型、候选池匹配对照、完整新方法模型、逐步累积模型和 full-minus-one 消融模型；所有可比较模型共享预注册输入、验证集和运行环境。现有 HX308 注释与预测结果优先按哈希复用，只有协议要求的属性缺失、输入或适用域改变、旧运行不完整，或预注册 benchmark 证明新运行会产生实质增益时才允许重跑。完成全部模型、验证、统计、表格和审计产物，但不得上传 GitHub。

实际执行前必须：

1. 阅读 `AGENTS.md`、`README.md`、`CONTRIBUTING.md`、`docs/governance/version-control.md`；
2. 完整阅读 Stage 1 主协议和本文件；
3. 执行 `git status --short --branch`，保护用户已有修改；
4. 从 `main` 新建独立 `loop/` 或 `model/` 分支，不在本文档分支直接构建模型；
5. 冻结输入、验证数据角色、软件环境和资源快照；
6. 先生成执行计划和差异清单，再启动昂贵任务；
7. 不推送、不创建 PR、不公开仓库。

## 2. 本次比较要回答的科学问题

主要问题不是“哪个模型 MEMOTE 更高”，而是：

1. 传统“单模板转移—生长导向 gap filling—人工修复”在目标非模式物种上会引入哪些实体和表型错误？
2. 简单增加模板数量或采用多数共识，能否解决这些错误？
3. 目标功能专家参考、`template × subsystem × attribute` 能力矩阵、来源去相关、实体属性准入、正负表型和联合安全组装分别贡献了什么？
4. 完整方法能否在减少人工裁决的同时，提高反应、GPR、区室和表型预测的可靠性？
5. 冻结的 calibration profile 能否迁移到未参与方法开发的物种，而不是只适配 HX308？
6. 完整流程能否在一组裂殖壶菌基因组上稳定、快速、可重放地生成模型？

预注册主要终点：

- 实体/属性层面的 precision、recall、MCC 和 AUPRC；
- 阴性生长条件 false-positive rate；
- 阳性条件 recall；
- held-out 必需基因和目标通路预测；
- 无底物 ATP/NAD(P)H 生成和其他网络安全失败数；
- 人工裁决条目数、人工时间和 gap-filled reactions 数。

MEMOTE 总分、模型规模和 blocked-reaction 比例属于重要次要终点，不能单独证明生物学正确性。

## 3. 比较对象和数据角色

### 3.1 物种队列

| 队列 | 角色 | 允许用途 | 禁止用途 |
| --- | --- | --- | --- |
| calibration species | 学习 profile、能力矩阵和组装参数 | 内层训练、阈值选择、敏感性 | 不能同时作为外层泛化证据 |
| outer holdout species | 完整流程外部验证 | 只在方法冻结后评价 | 不得参与工具、证据组、阈值、OOD selector、\(W\) 或 \(\lambda\) 选择 |
| HX308 | 主要应用和前瞻实验验证 | 完整模型矩阵、已有/新增实验 | 不能冒充完全盲外部物种；v0.2 人工结果不能训练后再作为独立真值 |
| 解脂耶氏酵母 | 可选严格外部产油真核验证 | 若选用，应运行完整核心模型矩阵 | 其模型祖先、标签和表型必须退出全部方法开发 |
| NCBI 裂殖壶菌扩展队列 | 通用性和规模演示 | 完整方法、传统代表基线、运行成本和形式质量 | 标签不足时不能声称生物学预测优于其他方法 |

### 3.2 证据角色互斥

每条实验、数据库或人工证据必须在 `evidence_role_registry.tsv` 中只有一个角色：

- `candidate_generation`；
- `threshold_training`；
- `override_or_curation`；
- `heldout_validation`。

同一条记录不能既参与入模又用于证明模型预测正确。HX308 v0.2 的人工裁决可以作为工程比较对象和误差案例，但不能在新方法吸收这些决定后再作为独立验证真值。

## 4. 冻结输入和公平比较原则

### 4.1 所有可归因模型共享的内容

除真实端到端传统基线 `B01/B02` 外，其他用于方法归因的模型必须共享：

- 完全相同的 genome、GFF/GTF、CDS、protein 和 ID map；
- 完全相同的参考模型快照和化学 crosswalk；
- 完全相同的原子注释结果快照；
- 完全相同的冻结候选反应超集；
- 完全相同的 biomass 组成、培养基边界和 exchange 命名；
- 完全相同的 solver、容差、随机种子和停止条件；
- 完全相同的正负表型训练集；
- 完全相同且不可见的 held-out validation 集；
- 完全相同的 QA 和统计代码。

这里“共享”指共享同一不可变物理快照和哈希，不代表每个 arm 可以看见全部字段或候选。`B04–B07` 通过 feature mask 只看 core reference 候选，`C01/F00` 才看目标专家新增候选；只使用阳性表型的 arm 同样看不到已冻结的阴性表型内容。模型之间只能通过 `comparison_model_registry.tsv` 中声明的 component switch 和 feature mask 产生差异。

`B01/B02` 只强制共享冻结的目标物种 genome/gene/protein 输入、软件环境、solver 数值容差和统一验证 harness；它们保留传统流程原生的单模板候选范围与模板 biomass。`B03` 才是共享完整候选池、biomass 和培养基的传统算法归因对照。端到端流程差异与算法选择差异必须分开报告。

`comparison_model_registry.tsv` 至少包含：

- `species_id`、`variant_id`、`parent_variant_id` 和 `alias_of`；
- 候选全集、biomass、培养基、原子证据和 benchmark release 的哈希；
- reference set、competence tensor、profile、来源依赖图、assembly policy 和 solver release；
- 每个 component switch、feature mask、随机种子和 alternative-solution index；
- `build_required`、`validation_required`、`release_eligible` 和 `invalid_for_release`；
- 构建状态、失败原因、模型哈希和统一验证完成状态。

每个 variant 还必须生成机器可读的 `evidence_view.yaml`。它只声明该 arm 可以看见共享 Evidence Store 中的哪些字段，不复制或重算证据。这样可以审计 `B01/B02` 是否真的看不到能力矩阵、负表型和 v0.2 人工决定，也可以证明消融模型只移除了登记的单一组件。

### 4.2 两类传统比较必须同时保留

1. **真实流程对照**：尽量忠实复现常见传统文章从单模板到最终 GSMM 的端到端流程，允许使用模板 biomass 和较窄候选来源；
2. **候选池匹配对照**：使用与完整方法相同的候选池、biomass 和培养基，但采用传统的全局打分和顺序 gap filling。

第一类反映现实工作流差异，第二类隔离“候选覆盖”与“选择/组装算法”的贡献。不能只放一个明显较弱的传统模型作为稻草人对照。

### 4.3 冻结两类参考集合

在任何目标模型构建或 benchmark 结果可见前，将参考模型登记为两个不重叠的用途集合：

- `core_reference_set`：只依据系统发育关系、通用形式质量、物种域适用性和可无损导入性选择的亲缘/通用高质量模型；
- `goal_expert_reference_set`：在用户目标和重点代谢模块冻结后，额外检索并通过外部证据证明在相应子系统或属性上具有专长的模型；它不替换 core，而是作为可消融的新增来源。

同一物理模型可以具有多个事实标签，但在本次累积实验中只能有一个集合角色；若某模型在 core 冻结时已经入选，不能再作为“新增专家”重复计算。`reference_role_registry.tsv` 必须记录集合、选择依据、目标结果不可见声明、模型祖先、可用属性和哈希。

- `B01/B02` 从 `core_reference_set` 中按各自预注册规则选择一个模板；
- `B04–B07` 只读取 `core_reference_set`；
- `C01` 才在 `B04` 基础上首次加入 `goal_expert_reference_set`；
- `F00` 读取两者，`D01` 只读取 core；
- `B03/B08` 可读取两者形成的完整候选全集，但不能读取能力张量或专家路由权重，因此用于隔离候选广度和选择算法。

## 5. 最传统单模板 GSMM 构建流程

### 5.1 `B01_traditional_nearest_template_e2e`

该模型必须作为最传统、最容易理解的基线。步骤固定如下。

仓库现有 `data/processed/hx308/model/conventional_external_draft/` 不能直接冒充 `B01`：它以 three-model union 为输入，还包含 curated reaction patch、Rhea/ModelSEED 化学处理和安全禁用，且没有执行传统 gap filling。它只能标记为 `historical_enhanced_conventional_artifact`。`B01` 必须从冻结原始注释重新组装，但底层注释预测仍按第 9 节复用。

#### 步骤 1：冻结目标输入

- 使用与完整方法相同版本的 genome、gene model 和 protein；
- 只允许最基本的输入一致性修复；
- 不根据最终目标通路结果修改 gene model。

#### 步骤 2：选择最近缘且可无损导入的单一模板

- 在目标结果不可见时，按系统发育距离选择最近缘模板，同时要求 SBML 可无损导入；
- HX308 已登记的 `iCY1170_DHA` 存在格式阻塞：只有能在不改变模型内容的前提下完成可审计无损修复时才可使用，否则按预注册 fallback 使用最近缘且通过导入门禁的 `iVS1191`；
- 不能看到构建结果后在 `iCY1170_DHA` 和 `iVS1191` 之间切换；
- 不按中心代谢、脂质、PUFA、运输等不同通路切换模板；
- 不使用 `template × subsystem × attribute` 能力矩阵；
- 不因为某模板能产生预期 DHA/FAS/PKS 结果而选择它。

#### 步骤 3：传统同源转移

- 使用 DIAMOND/BLAST RBH 或传统同源阈值，将模板 gene–reaction associations 映射到目标基因；
- 迁移命中的模板反应和可直接替换的 GPR；
- 全模型使用统一同源规则，不按模板、通路或属性学习阈值；
- 模板区室、方向和反应表示默认随模板迁移，只做明显格式冲突修复。

#### 步骤 4：标准功能注释补充

- 使用冻结的 supplier annotation、KO/EC 和常规数据库映射补充模板未覆盖反应；
- 对已有 HX308 结果只读取允许字段，不重新运行 KOfam、eggNOG、InterPro、Swiss-Prot 搜索；
- 普通 KO/EC 命中可以生成反应候选，但不使用新方法的来源去相关、属性级准入或通路能力权重；
- 不使用目标功能专家模板路由。

#### 步骤 5：传统 biomass 和培养基

- 真实端到端版本使用所选模板 biomass，做目标物种已知组成的最小必要替换；
- 使用一个阳性生长培养基恢复 biomass；
- 阴性培养基不参与 gap filling；
- 目标脂质组成不能作为反应存在性的反向筛选条件。

#### 步骤 6：标准 gap filling

- 目标函数为以最少新增反应恢复阳性培养基生长；
- 候选优先来自模板或通用反应库；
- 不使用负表型、目标物种无生长条件、能力矩阵或多属性风险；
- 不执行完整方法的联合多目标选择；
- 每条 gap-fill 反应仍必须记录来源，不能匿名加入。

#### 步骤 7：最低限度人工和形式 QA

- 删除完全重复反应和非法 ID；
- 修复无法导入 SBML 的格式错误；
- 检查 biomass 可行、明显质量/电荷错误和无底物能量生成；
- 人工只处理预注册时长内的致命错误，不能无限人工打磨至接近完整方法；
- 记录人工条目数和用时。

#### 步骤 8：冻结输出

输出一个 canonical simulation-ready SBML、构建日志、gap-fill ledger、人工决定表和完整 QA。不得把完整方法事后发现的错误返回 `B01` 修复。

### 5.2 传统 feature mask

`B01` 禁止读取：

- 目标功能专家模板的通路路由决定；
- `template × subsystem × attribute` 能力矩阵；
- calibration profile、OOD selector 和层级权重；
- 来源依赖图和去相关权重；
- 多工具区室 consensus 的最终裁决；
- strong-evidence override 决定；
- negative phenotype constraints；
- 完整方法联合组装结果；
- HX308 v0.2 最终人工 reaction/GPR membership。

原始工具输出可以保存在共享证据仓库，但传统构建器必须通过 feature mask 看不到这些字段。

### 5.3 `B02_traditional_best_quality_template_e2e`

使用与 `B01` 完全相同的传统步骤，唯一差异是单模板不按亲缘最近选择，而按目标物种外部的 SBML 可读性、形式 QA、GPR 完整性和基本 MEMOTE 分项选择全局最高质量模板。模板评分和 tie-break 必须在结果不可见时冻结。

同时保留 `B01` 与 `B02`，用于区分“传统流程本身的问题”和“最近缘模板碰巧质量较差”。若 `B01` 与 `B02` 最终选中同一模板，只构建一次并登记 alias。

## 6. 一次性模型矩阵

### 6.1 冻结比较对象

| ID | 模型 | 是否重建 | 作用 |
| --- | --- | --- | --- |
| `FZ00_hx308_v01` | 冻结早期 HX308 模型 | 否；只重放 QA | 历史起点 |
| `FZ01_hx308_v02_manual` | 当前 iHX308 v0.2 simulation-ready | 否；只重放相同验证 | 高质量人工证据裁决工程基线 |

`FZ01` 不能追溯性改写为新方法结果。

### 6.2 传统与现代基线

| ID | 模板/候选 | 选择规则 | 组装 | 主要比较目的 |
| --- | --- | --- | --- | --- |
| `B01_traditional_nearest_template_e2e` | 最近缘可导入单模板＋常规注释 | 统一同源/KO/EC 规则 | 阳性生长最小反应数 gap filling | 最传统亲缘模板流程 |
| `B02_traditional_best_quality_template_e2e` | 全局形式质量最高单模板＋常规注释 | 同 `B01` | 同 `B01` | 排除“最近缘模板质量差”解释 |
| `B03_traditional_candidate_matched` | 与完整方法相同候选池/biomass/培养基 | 单一全局分数，无属性准入 | 阳性生长顺序 gap filling | 隔离候选覆盖与新选择算法 |
| `B04_naive_multireference_union` | `core_reference_set` | 标准化后直接并集和简单冲突合并 | 阳性表型 pGF | 最朴素多模板 |
| `B05_global_multireference_priority` | `core_reference_set` | 一个模板全局质量权重或全局排序 | 顺序合并与 gap filling | 对照 MetaDraft/RAVEN 式全局多模板 |
| `B06_max_homology_transfer` | `core_reference_set` | 模板专属同源阈值；重复反应取最高同源/GPR | 顺序 gap filling | 对照近期多模板最大同源策略 |
| `B07_support_count_consensus` | `core_reference_set` | 按支持模型数/简单多数共识，不校正模型祖先 | 最小可行通路补全 | 对照多模型共识方法 |
| `B08_flat_evidence_pgf` | 相同候选池和扁平证据分 | 不用能力张量或实体传播 | 多阳性培养基 evidence-weighted pGF | 防止只与过时流程比较 |

表中的 pGF 指 phenotype-guided gap filling。`B04/B08` 可以使用预注册阳性表型恢复可行性，但不能读取 held-out 阴性表型；只有明确包含正负表型约束的后续组件才获得对应训练集视图。

### 6.3 累积组件模型

累积模型回答“逐步增加方法组件后，错误在哪里下降”，但结果受组件顺序影响，因此必须与第 6.4 节的 full-minus-one 同时报告。

| ID | 在上一步基础上新增 | 仍然缺少 |
| --- | --- | --- |
| `C01_goal_expert_references` | 在 `B04` 候选广度上增加目标功能专家参考集合 | 学习型通路能力、实体准入、联合组装 |
| `C02_pathway_competence` | `template × subsystem` 能力 \(W_{t,p}\) | attribute 维、实体传播、来源去相关、联合组装 |
| `C03_pathway_attribute_competence` | 扩展为 `template × subsystem × attribute` 的 \(W_{t,p,a}\) | 完整实体传播、来源去相关、联合组装 |
| `C04_dependency_corrected` | 模型祖先、数据库和工具来源依赖校正 | 完整实体传播/profile 和安全组装 |
| `C05_entity_propagation_profiles` | 独立证据组、gene→protein/complex→GPR→reaction 传播和逐属性 profile | 正负表型硬约束和联合组装 |
| `C06_constrained_sequential` | 化学、区室、GPR、能量与正负表型约束 | 联合多目标组装；仍为顺序 gap filling |
| `F00_full_joint_method` | 完整多目标联合组装和近最优解集合 | 无 |

### 6.4 Full-minus-one 消融

除被移除组件外，每个消融必须与 `F00` 完全相同。

| ID | 唯一移除项 | 替代方式 | 要检验的创新点 |
| --- | --- | --- | --- |
| `D01_no_goal_expert_references` | 目标功能专家参考 | 只保留亲缘和通用高质量参考 | 目标驱动参考检索的增益 |
| `D02_no_competence_matrix` | \(W_{t,p,a}\) | 使用模板全局质量权重 | 通路×属性能力学习的增益 |
| `D03_no_attribute_dimension` | \(W_{t,p,a}\) 的 attribute 维 | 保留 \(W_{t,p}\) | 同一通路的 reaction/GPR/direction/compartment 是否需要不同专家 |
| `D04_no_source_dependency` | 来源去相关 | 每个来源独立等权计票 | 防止共同祖先重复计票的作用 |
| `D05_flat_reaction_evidence` | 实体级不确定性传播 | 下游只使用扁平 reaction score | gene/protein/complex/GPR 传播的作用 |
| `D06_single_localizer` | 多机制区室证据 | 只采用预注册单一最佳定位工具 | 多工具独立机制组的作用 |
| `D07_no_attribute_profiles` | 逐属性 profile | 单一全局经验分数/阈值 | 分实体、分属性准入的作用 |
| `D08_no_negative_phenotypes` | 阴性培养基和不可利用条件 | 只保留阳性生长约束 | 抑制 false-positive phenotype 的作用 |
| `D09_sequential_gapfill` | 联合多目标组装 | 草图后顺序最小 gap filling | 联合优化相对传统补洞的作用 |
| `D10_no_energy_gate` | 无底物能量生成硬约束 | 只在隔离 benchmark 副本关闭该门禁 | 能量安全门禁的作用；永不作为 release candidate |
| `D11_no_function_coverage` | 功能覆盖目标 \(C(x)\) | 令其为零 | 只追求可靠/精简是否损失真实召回 |
| `D12_no_gap_size_cost` | gap-fill 和网络规模代价 | 令相应代价为零 | 限制无支持反应和旁路的作用 |
| `D13_no_override` | strong evidence override | 关闭 override | 仅在 `F00` 实际触发 override 时检验其必要性 |

若 calibration profile 尚未达到 `externally_validated`，`D07` 不能被包装成“校准阈值消融”；必须先完成 calibration release，或把比较如实命名为“attribute-specific rule profile versus one global heuristic”。质量/电荷、唯一化学身份和基本 SBML 门禁不得关闭来人为制造坏模型。

### 6.5 不做全因子爆炸

不运行全部 \(2^n\) 组合。方法归因使用：

- 8 个基线；
- 7 个累积/完整模型；
- 最多 13 个 full-minus-one；
- 2 个冻结历史对象。

相同配置若在表中承担两个解释角色，只构建一次并在 registry 中建立 alias，不复制 SBML。

## 7. 各队列需要运行哪些模型

| 队列 | 必须运行 |
| --- | --- |
| HX308 | 第 6 节全部模型和全部验证 |
| 严格外部物种 | `B01`、`B04`、`B08`、`C02–C05`、`F00`、`D02–D09`；`D10` 只运行隔离安全诊断 |
| 至少一个具有适用目标模块和独立标签的严格外部物种 | 在上一行基础上增加 `C01`、`C06`、`D01`、`D11`、`D12`；`D13` 仅在 `F00` 实际触发 override 时运行 |
| calibration species | 内层所需 `B03–B08`、`C02–C06` 和 `F00`，用于训练/选择；不报告为外层性能 |
| NCBI 裂殖壶菌扩展队列 | `B01`、`B04`、`B08`、`F00`；只有具有独立标签的物种才增加完整消融 |

扩展队列的主要目标是通用性、稳定性、运行时间和形式质量。没有可靠生物标签时，不为增加图表数量运行无法解释的全套消融。

若无法获得上一表所要求的“创新完整”严格外部物种，则目标专家参考、功能覆盖目标和 gap-size cost 的贡献只能报告为 HX308 工程观察；第 16 节对应结论不得上升为可迁移的 Stage 1 方法学证据。

### 7.1 条件性外部工具基线

为避免只和自定义弱基线比较，可在适用时加入 RAVEN/MetaDraft、CarveFungi、GEMsembler、AlphaGEM 或其他公开 reconstruction/gap-filling 工具的冻结版本。只有同时满足以下条件才进入正式 benchmark：

- 对目标物种、真核结构和所需区室适用；
- 代码、模型、数据库和许可证可获得；
- 能冻结完整版本和参数；
- 可以获得完整输出而非网页摘要或残缺工件；
- 不依赖不可获得的私有训练数据；
- 对其输出运行与所有自建模型完全相同的 QA；
- 不能把别人物种的已发表成品模型直接冒充“重新构建目标物种”的结果。

无法公平运行时应记录 `not_applicable` 或 `blocked_external_dependency`，不能用非等价替代品凑数。

## 8. Benchmark 体系

### 8.1 Benchmark 不能等同于一个已发表模型

单一已发表 GSMM、MEMOTE 总分或当前 iHX308 v0.2 都不能单独作为“正确答案”。Benchmark 必须分层：

| Benchmark ID | 评价对象 | 主要真值 | 不能如何使用 |
| --- | --- | --- | --- |
| `BM01_entity_attribute_gold` | reaction、enzyme、substrate、GPR、metabolite、direction、compartment | 目标物种直接实验、带证据的人工审校记录、实验表征的一对一同源并通过属性边界检查 | 一个蛋白的酶家族正确不能自动证明底物、区室或 GPR |
| `BM02_entity_attribute_silver` | 标签较稀缺的实体属性 | 多个独立高质量来源一致、独立模型与数据库共识 | 不能与 gold 混合后只报告一个总分 |
| `BM03_phenotype` | 生长、不生长、底物利用、摄取/分泌、必需基因 | 未参与构建的目标物种实验或严格外部物种实验 | 用于 gap filling 的条件不能再次作为 held-out |
| `BM04_network_safety` | 质量、电荷、能量、区室、方向和边界安全 | 可机器判定的守恒规则、closed-uptake tests 和预注册任务 | MEMOTE 通过不能覆盖独立能量安全失败 |
| `BM05_masked_recovery` | 方法找回已知反应/GPR/通路的能力 | 从高质量独立模型或实验网络中隐藏的已知实体 | 只证明受控恢复能力，不能替代目标物种生物真值 |
| `BM06_decoy_rejection` | 拒绝错误候选的能力 | 错底物同工酶、错误亚基、错误区室、模板特异反应、反向方向和不可能细胞器 decoys | decoy 必须生物学合理，不能只用容易排除的随机反应 |
| `BM07_efficiency_reproducibility` | 自动化和规模化 | wall time、CPU/GPU、内存、缓存、人工工时、重放一致性 | 速度快不能抵消生物或安全质量下降 |

### 8.2 Gold benchmark 的逐属性标签

`BM01` 不给整个反应一个模糊的“正确/错误”标签，而是分别记录：

- `gene_structure_correct`；
- `enzyme_family_correct`；
- `substrate_scope_correct`；
- `reaction_exists_in_species`；
- `metabolite_identity_correct`；
- `gpr_boolean_correct`；
- `complex_subunits_complete`；
- `compartment_correct`；
- `direction_correct_under_scope`；
- `transport_substrate_membrane_direction_correct`。

每个属性必须有 `positive`、`negative`、`unknown` 三态。缺少证据是 `unknown`，不能当作 negative。标签表至少记录来源、实验类型、物种/菌株、证据日期、适用属性、适用区室/底物、模型祖先、复核者和 evidence role。

### 8.3 必须建立的困难负例

方法的 precision 不能只靠容易的正例证明。每个主要属性都要有困难负例：

- 同一家族但底物、链长、辅因子或区域选择性不同的 paralog；
- 缺少必需 `AND` 亚基的复合体；
- 有信号肽但目标区室不兼容的蛋白；
- 有跨膜结构但底物和方向未知的 transporter；
- 化学平衡但目标物种没有证据的模板特异反应；
- 来自叶绿体、类囊体或其他目标物种不存在细胞器的反应；
- 方向相反会制造 ATP/NAD(P)H 的反应；
- 能恢复阳性生长但会造成已知阴性条件假生长的 gap-fill 反应；
- 名称相似但立体化学、链长或载体不同的代谢物。

### 8.4 Benchmark 来源优先级

优先顺序为：

1. 目标物种/菌株直接实验；
2. 未参与构建的目标物种人工审校资料；
3. 实验表征的一对一同源，且逐属性满足 identity、双向 coverage、关键位点、底物和区室边界；
4. 与测试模型无祖先关系的高质量外部模型及其原始实验来源；
5. 多个独立数据库或模型共识，只进入 silver；
6. masked recovery 和 decoy，只作为控制实验。

已发表模型中的 reaction membership 本身不是 gold truth。若该模型同时是模板、能力矩阵训练来源或候选生成来源，其实体不能再不加隔离地充当 held-out benchmark。

### 8.5 数据划分

Benchmark 必须同时实施：

- leave-one-species-out；
- 数据允许时 leave-one-clade-out；
- model-ancestry holdout；
- database/tool-training-source 去重；
- temporal holdout；
- nested validation：内层选择 profile/\(W\)/组装参数，外层只评价。

开发 benchmark 应尽量覆盖不少于 6 个相互独立物种、3 个谱系和 3 个模型祖先家族；最终数量必须由可获得的逐属性真值和预注册精度要求决定，不能靠同一物种的反应行数凑样本。若独立物种不足以支持外层验证，阈值只能保持 rule-based/provisional，不能宣称跨物种参数已经验证。

HX308 v0.2 暴露的问题可以用于定义方法需要防止的错误类别，但 v0.2 的最终人工决定不能作为完全盲外层标签。HX308 的主要生物学证明应来自冻结方法后的 held-out 或前瞻实验。

### 8.6 Benchmark 冻结产物

```text
benchmarks/
  benchmark_registry.tsv
  entity_attribute_gold.tsv
  entity_attribute_silver.tsv
  phenotype_positive_negative.tsv
  gene_essentiality.tsv
  network_safety_tasks.yaml
  masked_recovery_cases.tsv
  decoy_candidates.tsv
  split_registry.tsv
  model_ancestry_exclusions.tsv
  benchmark_manifest.json
```

所有 variant 必须读取同一 benchmark release。Stage F 构建任务不得读取 held-out 表；只有 Stage G 验证任务获得只读访问。

## 9. 已有注释和预测结果的复用

### 9.1 先建立复用裁决表

任何工具运行前生成 `annotation_reuse_decisions.tsv`，每个 `target × tool × release × attribute` 只能使用以下状态：

| 状态 | 含义 | 允许动作 |
| --- | --- | --- |
| `reuse_exact` | 输入、版本、参数、覆盖和原始字段完全兼容 | 直接读取，不重跑 |
| `reparse_only` | 原始结果有效，仅新 schema/证据组发生变化 | 重新规范化或聚合，不运行预测工具 |
| `rerun_missing_subset` | 只有部分序列、模式或字段缺失 | 只补缺失部分 |
| `rerun_incompatible` | 输入哈希、物种模式、工具模型或关键参数不兼容 | 重跑受影响范围 |
| `new_required_tool` | 主协议要求的新属性无法由现有工具覆盖 | 先给出增益和成本依据，再运行一次 |
| `not_applicable` | 工具不适用于当前物种/属性 | 不运行，不伪造零分 |

### 9.2 HX308 当前优先复用对象

下列结果已经存在，默认从 `reuse_exact` 或 `reparse_only` 开始审计：

- 冻结的 9,326 条 protein、genome/GFF/CDS 和 ID map；
- supplier annotation 规范化结果；
- KOfam `2026-06-01` / KofamScan `1.3.0` 全蛋白结果；
- eggNOG 全蛋白注释与 KO/EC/功能 evidence；
- Swiss-Prot 全长同源和 partial/fusion 审计；
- InterProScan `5.78-109.0` 全蛋白结果；
- DeepLoc `2.1` Fast/Accurate；
- TargetP `2.0` Non-plant/Long；
- SignalP `6.0i` Fast/Eukarya；
- WoLF PSORT `0.2`；
- TMbed `1.0.2`；
- OrthoFinder/RBH 和已有 GPR 候选账本；
- 参考模型冻结库、模型谱系、crosswalk 和 QA；
- 代谢物身份、反应化学、定位冲突和 v0.2 原子证据账本；
- 已绑定模型哈希的 metabolic tasks、能量安全和 MEMOTE 工件。

这些条目是“复用候选”，不是无条件通过。新对话必须逐项核对 manifest、输入哈希、覆盖率、原始字段、许可证边界和新 profile 的兼容版本。

特别注意：

- eggNOG 只能采用 `eggnog_v2_1_15_ram_final/run_manifest.json` 对应的完成输出；旧的未完成 run 不能作为 canonical；
- DeepECtransformer 当前存在的是 Swiss-Prot enzyme homology fallback，不能写成 neural prediction；
- ProteInfer/CLEAN/Mantis/PRIAM/EFICAz/gapseq 不因“工具越多越好”自动补跑，只有缺失必要属性、独立 benchmark 增益、许可证/provenance 和 profile 预注册同时通过时才可成为新来源；
- WoLF PSORT 的 fungi/taxon 适用性问题通过降权和 OOD 处理，不通过重复运行同一工具解决；
- v0.2 的 raw atomic source records 可以复用，但 v0.2 最终 score、人工 reaction/GPR 决定和 membership 必须通过 evidence-role mask 与新方法隔离。

### 9.3 只有以下情况允许重跑

1. genome、gene model、protein 或 entity map 哈希改变；
2. 旧结果没有原始 score/coverage/mode，无法进入新证据接口；
3. 旧运行失败、不完整、只覆盖子集，或把 `not_run` 错写成阴性；
4. 工具使用了错误的真核/原核、plant/non-plant、区室或序列模式；
5. 新协议新增了无法由任何现有结果提供的必要属性；
6. 工具/数据库新版本通过预注册 benchmark 显示会对主要终点产生实质变化；
7. calibration profile 明确要求不兼容的 tool release；
8. 原始文件、版本、参数、许可证或 provenance 无法核验。

“工具更新了”“希望结果更好”“当前结果与预期通路不符”均不是重跑理由。

允许重跑的机器原因码只能来自：

```text
INPUT_HASH_CHANGED
RAW_MISSING_OR_CORRUPT
INCOMPLETE_COVERAGE
INVALID_OLD_MODE
REQUIRED_RAW_FIELD_ABSENT
PREREGISTERED_NEW_SOURCE
BENCHMARKED_MAJOR_RELEASE_GAIN
LICENSE_STATE_CHANGED
```

OrthoFinder 等依赖完整输入集合的工具不能使用 `rerun_missing_subset`；参考集合变化时应建立新的冻结全集合 run，保留旧 run 而不是原位覆盖。

### 9.4 重跑最小化

- 只需新 schema 时执行 `reparse_only`；
- 只缺少 6,091 条 forced-review 序列时，不重跑全部 9,326 条；
- 只缺某个工具模式时，只运行该模式；
- 同一蛋白序列在多个物种/菌株完全相同时，可按 sequence hash 复用序列级结果；
- 外物种不能复制 HX308 的注释结论，只能复用相同序列的原始工具结果或共享冻结 profile；
- 缓存必须拆为三层，不能因只修改阈值就让昂贵预测全部失效：

```text
prediction_key =
  H(input sequence/set + entity map/taxon mode
    + tool/container/model/weights + database + complete parameters + chunk policy)

normalization_key =
  H(prediction_key + parser commit + output schema + crosswalk release)

decision_key =
  H(normalization keys + frozen profile + competence tensor
    + assembly policy + ablation feature mask)
```

修改 profile、阈值或消融 mask 只失效 decision 层；修改 parser 只失效 normalization 层；只有 prediction key 改变才允许重跑预测。

## 10. 一次性执行 DAG

```text
Stage A  输入、证据角色、outer split、held-out benchmark release 和硬件冻结
  ↓
Stage B  注释复用审计与缺口计划
  ↓
Stage C  只补跑必要的缺失工具；生成共享原子证据快照
  ↓
Stage D  在 calibration species 上构建能力矩阵、profile 和 OOD selector
  ↓
Stage E  冻结所有 variant config、feature mask 和 solver；验证 held-out 不可见性
  ↓
Stage F  并行构建 B/C/F/D 全部模型；v0.1/v0.2 只重放
  ↓
Stage G  用同一验证 harness 并行运行形式、生物和安全验证
  ↓
Stage H  统计、近最优解稳定性、人工成本和资源成本汇总
  ↓
Stage I  生成 benchmark 表格、图、最终比较/消融结论文件和可追溯 manifest
```

外层物种、split、truth item ID 和 held-out benchmark release 必须在 Stage A、任何 profile/\(W\)/OOD selector 或组装参数学习之前冻结。Stage D 无权读取 held-out 内容；Stage E 只检查访问控制、feature mask 和 benchmark hash，不重新选择数据划分。预测工具按 `species × frozen input release` 只运行或复用一次，产生共享、不可变的 Evidence Store；模型只在 `method arm × ablation mask × seed/alternative solution` 维度扇出。任何 arm 都不得拥有私有注释结果。Stage F 启动后不得根据中间结果改变阈值、feature mask 或模型定义。任何协议修改都必须产生新的 comparison release，并完整重放受影响模型。

## 11. 资源拉满但不击穿服务器

### 11.1 当前服务器快照

本协议编写时的只读快照为：

- 128 logical CPUs / 64 physical cores；
- 125 GiB RAM，约 110 GiB available；
- 8 GiB swap；
- 2 × NVIDIA RTX 4090，每张 24,564 MiB；
- `/data` 约 15 TiB，总可用空间约 8.6 TiB。

实际运行必须重新生成 `resource_snapshot.json`，不能假定硬件和空闲量未变化。

### 11.2 动态安全预算

默认只为操作系统、监控和突发峰值保留极小安全余量：

\[
\mathrm{CPU}_{use}
=
\min
\left(
\left\lfloor0.94N_{\mathrm{logical}}\right\rfloor,
N_{\mathrm{logical}}-2
\right)
\]

\[
\mathrm{RAM}_{use}
=
\min
\left(
0.90\,\mathrm{MemTotal},
\mathrm{MemAvailable}
-
\max(10\ \mathrm{GiB},0.08\,\mathrm{MemTotal})
\right)
\]

\[
\mathrm{VRAM}_{use,g}
=
\mathrm{VRAMFree}_{g}
-
\max(2\ \mathrm{GiB},0.08\,\mathrm{VRAMTotal}_{g})
\]

当前快照建议初始上限：

- CPU：最多 120 threads，保留 8 threads；
- RAM：所有本任务并发进程合计不超过约 100 GiB；
- GPU：两张卡同时使用，每张任务预算不超过约 21.5–22 GiB；
- 磁盘：至少保留 `max(100 GiB, 2% filesystem size)`，临时文件必须登记并可重建。

### 11.3 调度规则

1. 所有任务先做小批量 pilot，测量 peak RAM/VRAM、吞吐和 I/O；
2. CPU 工具用 5–10 分钟 shard pilot 比较 64/96/120 threads；单任务在 64 threads 后不再扩展时，以多个 shard 占满剩余 token，而不是强塞 120 threads；
3. 根据 pilot 生成 `resource_budget.yaml`，不得凭 CPU 数盲目并发；
4. 采用全局 token scheduler；每个 job 明确声明 `cpu_threads`、`ram_gib`、`gpu_id`、`vram_gib`、`scratch_gib` 和 file-descriptor 预算；
5. CPU 任务按“threads + peak RAM”双资源装箱，总线程和总内存同时不超预算；
6. GPU 初始每卡一个大型任务；以 5% 序列 pilot 选择 batch size，CUDA OOM 后 batch 减半，最多重试 3 次并从未完成 shard 恢复；
7. 显式设置 `OMP_NUM_THREADS`、`MKL_NUM_THREADS`、`OPENBLAS_NUM_THREADS`，防止每个子任务再次创建全核线程；
8. 模型 variant 在共享证据冻结后并行构建；MEMOTE、任务验证和统计也按模型并行；
9. 同一数据库使用共享只读路径和 OS page cache，不为每个 arm 复制一份数据库；
10. 每个长任务必须支持 checkpoint/resume，不因单批失败重跑全部；
11. 监控 CPU load、RSS、available RAM、swap、GPU memory/temperature/utilization、磁盘、inode 和 file descriptors；
12. 当前若 `ulimit -n` 仍为 1024，必须限制同时打开的 shard/数据库句柄；不能用数千小文件盲目并发；
13. 达到软门槛时只暂停本任务的新 job，不终止用户其他进程。

暂停新任务的默认软门槛：

- RAM 使用达到预算的 95%；
- 任一 GPU 显存达到预算的 95%；
- swap 使用超过 75%；
- 可用磁盘低于保留线；
- 连续 5 分钟系统 load 超过本任务 CPU 配额并伴随内存或 I/O 压力。

每 30 秒采样一次资源。若 `MemAvailable` 低于保留线或连续两个窗口出现 swap-in 增长，停止派发并要求正在运行的本任务 checkpoint；`MemAvailable < 5 GiB` 时进入紧急保护，停止本任务中 RSS 最大且可恢复的 job。发生 OOM、CUDA OOM 或系统级 kill 时，该批结果作废，降低 batch/concurrency 后从 checkpoint 恢复；不得通过关闭验证或丢弃证据来省资源。

### 11.4 分阶段并发建议

| 阶段 | 单任务初始资源 | 并发策略 |
| --- | --- | --- |
| preflight/hash/license/cache audit | 8–16 CPU、16 GiB | 必须最先完成 |
| 必要的新注释/缺失补跑 | pilot 决定 | KOfam/InterPro/DIAMOND/OrthoFinder 不得各自同时宣称全机；由 token scheduler 填满 120 CPU/100 GiB |
| normalization/evidence/candidate universe | 按来源分 shard | 汇总后一次冻结 candidate-universe hash |
| 普通 COBRA/FBA model arm | 2–4 CPU、3–6 GiB | 可从约 16 个并发起步，根据 RSS 扩缩 |
| MILP joint assembly | 8–16 CPU、8–24 GiB | 先 pilot，再由 RAM token 决定并发 |
| MEMOTE | 4 CPU、6 GiB | 可从 12 个模型并发起步 |
| FBA/FVA/task/essentiality | 2 CPU、2–4 GiB | 按模型与条件分片并行 |

所有输出先写入 run UUID 目录或 `*.partial`。只有 expected ID 集合、行数、schema、外键和哈希全部通过后，才原子 rename 并写 `_SUCCESS.json`；没有 `_SUCCESS` 的目录不能作为缓存。每个 shard 必须证明 entity exactly once，无静默遗漏或重复。

每个 task manifest 至少记录：stage/arm/task ID、完整 argv、cwd、Git commit 和 dirty-tree hash、环境/容器/可执行文件、输入 hash/行数、数据库/模型/weights release/hash/license/access date、全部参数和 seed、申请与峰值 CPU/RSS/VRAM/scratch、host/GPU/driver/CUDA、起止时间、退出码、retry/resume parent、输出路径/行数/schema/hash，以及 cache hit 和 reuse reason。

## 12. 统一验证矩阵

### 12.1 形式—计算质量

每个模型至少报告：

- reactions、metabolites、genes、compartments；
- GPR coverage、Boolean validity、orphan/incomplete GPR；
- metabolite formula/charge/identifier coverage；
- 普通生化反应质量和电荷平衡；
- duplicate、dead-end、blocked 和 disconnected components；
- SBML Level 3 FBC round-trip；
- MEMOTE 总分和全部分项；
- biomass 可行性、FVA 和 solver 状态；
- gap-filled reactions 数及来源。

Blocked reactions 不能被简单删除，必须按必要性、证据和条件解释。

### 12.2 网络安全

- closed-uptake ATP、GTP、NADH、NADPH、FADH2 和 biomass；
- thermodynamically impossible energy-generating cycles；
- 无来源碳、氮、硫、磷和关键辅因子；
- 非法跨膜/跨区室捷径；
- 方向、质子和电荷耦联冲突；
- `D10` no-energy-gate 隔离诊断新增的每类错误。

### 12.3 生物—预测质量

- held-out positive/negative growth；
- 碳源、氮源和不可利用底物；
- held-out gene essentiality；
- 反应存在、GPR、复合体、区室和方向真值；
- 摄取/分泌；
- 脂质、TAG、FAS、PFA/PKS、延长/去饱和和 β-氧化任务；
- 目标产物、目标通路代表性产物和关键前体的可达性与合理通量范围；
- 目标模块和最差子系统分别报告，不只给宏平均。

### 12.4 方法与工程成本

- wall time、CPU-hours、GPU-hours；
- peak RAM、peak VRAM、临时和最终磁盘；
- cache hit rate 和避免重跑的工具数；
- 自动接受、candidate、deferred、manual accept/reject 数；
- 人工复核时间和每类冲突数量；
- 近最优模型集合大小和反应选择稳定性；
- 相对 v0.2 的一致、纠正和新增决定。

## 13. 统计分析和成功判据

### 13.1 统计单位

- 反应、GPR、基因和培养条件分别统计；
- bootstrap 和置信区间按独立物种、模型家族或实验条件分层；
- 不把同一物种数千条相关反应当作数千个独立物种；
- 外层物种性能只报告一次，不用于选择模型。

### 13.2 配对比较

所有方法归因比较使用同一 truth item 的配对结果：

- `F00` vs `B01–B08`；
- `F00` vs 每个适用的 `D01–D13`；
- 累积模型相邻步骤；
- `F00` vs `FZ01 v0.2`，但明确后者是人工工程基线。

报告 effect size、bootstrap 95% CI 和多重比较校正。不能只报告“分数提高”而不报告哪些实体和表型发生变化。

### 13.3 完整方法成功条件

只有同时满足以下条件，才能声称完整方法优于传统流程：

1. 至少一个严格外部物种上的预注册主要终点改善；
2. HX308 的 held-out/前瞻验证改善或达到 v0.2 水平且显著减少人工；
3. negative phenotype false-positive rate 不恶化；
4. 不新增能量、质量、电荷、区室或 GPR 安全失败；
5. 改善不能仅由更大候选池、不同 biomass 或更多人工解释；
6. `D02–D09` 以及涉及联合目标主张时的 `D11/D12` 中，至少有与核心创新一致的可解释退化，并在创新完整的严格外部物种上复现相应方向；
7. 阈值邻域和近最优模型集合中主要结论稳定。

若完整方法只提高 MEMOTE 而没有改善实体或表型预测，不能宣称科学方法优越。

## 14. 标准产物

模型层产物按 variant 类型登记，不能为满足目录形式而伪造文件：

| Variant 类型 | `evidence_complete.xml` | `simulation_qualified.xml` | 说明 |
| --- | --- | --- | --- |
| `B01/B02` 传统端到端 | `not_applicable` | `required` | 传统流程只定义一个 canonical simulation-ready 输出 |
| `B03–B08`、`C01–C06`、`F00`、`D01–D13` | `required` | `required` | 两层均由同一 arm 的证据与组装决定产生；`D10` 必须标记 `invalid_for_release` |
| `FZ00/FZ01` 冻结历史对象 | `alias` 或 `not_applicable` | `alias` | 不重建、不复制；registry 指向既有 canonical 路径和哈希，只生成本轮验证结果 |
| 条件性外部工具 | `not_applicable`，除非工具原生提供 | `required` 的规范化验证副本 | 同时保留工具原始输出及哈希，不把单层输出伪装为本方法两层 |

每个模型目录的 manifest 必须对两层分别使用 `required`、`alias` 或 `not_applicable`，并在 required 时校验文件哈希，在 alias 时校验目标路径和目标哈希。

```text
stage1-comparison/
  comparison_run_manifest.json
  inputs/
    frozen_input_manifest.tsv
    evidence_role_registry.tsv
    heldout_validation_registry.tsv
    reference_role_registry.tsv
  benchmarks/
    benchmark_registry.tsv
    entity_attribute_gold.tsv
    entity_attribute_silver.tsv
    phenotype_positive_negative.tsv
    network_safety_tasks.yaml
    masked_recovery_cases.tsv
    decoy_candidates.tsv
    split_registry.tsv
    benchmark_manifest.json
  reuse/
    annotation_reuse_decisions.tsv
    annotation_gap_plan.tsv
    evidence_cache_manifest.tsv
  resources/
    resource_snapshot.json
    resource_budget.yaml
    resource_usage_long.tsv
  calibration/
    calibration_release_manifest.json
    profile_selection_policy.yaml
    template_subsystem_attribute_competence.tsv
  variants/
    comparison_model_registry.tsv
    feature_masks/
      <variant_id>.yaml
    evidence_views/
      <variant_id>.yaml
    build_status.tsv
  models/
    model_aliases.tsv
    <species>/<variant_id>/
      evidence_complete.xml        # 仅当 manifest 标为 required
      simulation_qualified.xml     # 仅当 manifest 标为 required
      manifest.json
      gapfill_ledger.tsv
      manual_intervention_ledger.tsv
      near_optimal_ensemble.tsv
  validation/
    formal_quality_long.tsv
    safety_failures.tsv
    entity_truth_metrics.tsv
    phenotype_predictions.tsv
    gene_essentiality_metrics.tsv
    target_module_metrics.tsv
  analysis/
    ablation_metrics_long.tsv
    paired_comparisons.tsv
    confidence_intervals.tsv
    changed_entity_ledger.tsv
  summary/
    tables/
    figures/
    methods_manifest.json
    stage1-model-comparison-and-ablation-conclusions.md
  manifest.json
  _SUCCESS.json
```

`comparison_run_manifest.json` 绑定本轮唯一 comparison release、预注册模型矩阵和 held-out benchmark；根目录只有在 expected variants、统一验证、统计表和哈希全部齐全后才写 `_SUCCESS.json`。所有模型和表格必须绑定输入、证据、配置、代码、环境和输出哈希。失败模型也保留日志和失败状态，不能从结果表静默删除，整轮状态保持 `INCOMPLETE`。

`summary/stage1-model-comparison-and-ablation-conclusions.md` 是最终独立分析交付，不能只是图表目录或自动生成的“胜负排名”。它必须按预注册 contrast 汇总 `F00` 对 `B01–B08`、相邻累积模型、`F00` 对每个适用消融、`F00` 对 v0.2 人工基线以及严格外部物种的效应量、95% CI、校正后显著性、失败案例和资源/人工成本；逐条对照第 16 节说明哪些实验支持目标 Stage 1 结论、哪些仅部分支持、哪些不支持或因 benchmark 不足无法判断。结论必须同时满足实体/表型正确性和网络安全，不能由 MEMOTE、模型规模或单个 HX308 结果单独推出。

## 15. 新对话的执行顺序和停止条件

新对话首先交付以下内容，确认无阻塞后持续执行，不需要为常规步骤逐项等待：

1. `reuse audit`：已有工件、哈希、兼容性和需要补跑的最小列表；
2. `comparison registry`：所有模型 ID、component switch、feature mask 和 alias；
3. `data-role freeze`：训练、override、held-out 和 HX308/v0.2 角色；
4. `resource plan`：当前硬件快照、pilot 和并发预算；
5. `execution DAG`：依赖、预计成本、checkpoint 和重放命令。

完成全部构建与验证后，必须最后生成 `summary/stage1-model-comparison-and-ablation-conclusions.md`，把不同模型比较、尤其是消融实验收束为可审计的 Stage 1 方法学结论；该文件未完成时，本轮不得写根目录 `_SUCCESS.json`。

必须暂停并向项目所有者报告的情形：

- 目标 genome/proteome 或关键 ID map 与 v0.2 冻结输入不一致；
- 无法建立不泄漏的 calibration/outer holdout 划分；
- 传统模板选择规则会使用目标结果；
- 关键工具许可证或原始结果不可核验；
- calibration profile 尚不存在，却被要求宣称为已外部校准；
- 候选池、biomass、培养基或验证集无法在可归因模型间对齐；
- 资源预算仍出现重复 OOM/系统 kill；
- 需要删除或覆盖用户原始数据；
- 需要上传 GitHub、公开数据或扩大授权范围。

## 16. Stage 1 创新点—实验—benchmark 对照表

| 待证明的 Stage 1 创新 | 必须比较的模型 | 核心 benchmark | 支持创新所需的结果 |
| --- | --- | --- | --- |
| 目标功能感知的多参考选择有价值 | `B04/B05`、`C01`、`D01`、`F00` | held-out target subsystem reactions/GPR/compartments；通路完整性 | 加入功能专家参考后目标模块 recall 提升，且非目标模块 precision 和网络安全不下降 |
| `template × subsystem × attribute` 优于全局模板排序 | `B05/B06`、`C02/C03`、`D02/D03`、`F00` | 外层物种的逐通路、逐属性真值；model-ancestry holdout | \(W\) 在未见物种上提高 pathway-level MCC/AUPRC，而不是只在 HX308 上产生预期通路 |
| 来源去相关避免共同祖先重复计票 | `C03/C04`、`D04`、`F00` | 已知共享祖先模型簇、数据库衍生关系、冲突实体集 | 去相关后假阳性和过度自信下降，独立证据支持的真阳性保留 |
| 实体传播和分属性准入优于扁平全局分数 | `C04/C05`、`D05/D07`、`F00` | enzyme family、substrate、GPR、metabolite identity、direction、compartment 分层真值 | 关键高风险属性 precision 提升；不能只用宏平均掩盖 transport/compartment 退化 |
| 多机制区室证据优于单一定位器 | `D06` 对 `F00` | 实验定位、独立区室真值和定位冲突集 | compartment macro-F1/MCC 改善，错误跨区室能力下降 |
| 正负表型共同约束优于只恢复生长 | `C05/C06`、`D08`、`F00` | 完全 held-out 的生长/不生长、可利用/不可利用底物 | negative-condition FPR 明显降低，同时 positive-condition recall 保持 |
| 联合安全组装优于顺序 gap filling | `B03/B08`、`C06`、`D09/D11/D12`、`F00` | gap-fill truth、unsupported additions、近最优解稳定性、目标任务 | 更少低证据补全、更高反应选择稳定性和相当或更好的功能覆盖 |
| 能量门禁阻止伪解 | `D10` 对 `F00` | 无底物 ATP/NAD(P)H、方向和质子耦联 | no-energy-gate 隔离副本出现可分类错误；`F00` 无对应安全失败 |
| 冻结 profile 可以跨物种复用 | calibration、outer holdout 和 `F00` | leave-one-species/clade/model-ancestry-out；OOD diagnostics | in-domain 外层物种达到预注册性能；borderline/OOD 正确降级，不现场重调 |
| 自动方法可达到人工 v0.2 的质量并降低人工成本 | `FZ01` 对 `F00` | 相同 QA、held-out/前瞻真值、manual intervention ledger | `F00` 达到或超过 v0.2 的生物/安全表现，并减少人工决定数或工时 |
| 方法可规模化 | 扩展队列中的 `B01`、`B04`、`B08`、`F00` | 成功率、运行时间、cache hit、形式质量、可用标签 | `F00` 在适用域内稳定完成，无系统性质量退化，并显著摊薄一次校准成本 |

这张表是实验范围的最终约束。没有对应 benchmark 的模型差异只能作为工程观察，不能被解释为 Stage 1 方法学创新。
