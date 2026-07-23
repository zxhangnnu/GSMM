# Stage 1：非模式物种证据约束 GSMM 通用构建协议

> 文档状态：方法学重构版，作为后续实现、skill、模型重建和论文 Methods 的唯一 Stage 1 主协议
>
> 适用对象：缺少高质量现成模型或物种特异实验数据的非模式物种；核心方法通用，重点通路和参考模型由用户研究目标驱动
>
> 阶段目标：从基因组和蛋白组出发，构建既满足形式—计算有效性、又具有物种特异生物—预测有效性的基础 genome-scale metabolic model（GSMM）
>
> 阶段边界：不加入蛋白分子量、`kcat`、酶丰度、总蛋白池、动态表达或温度容量约束；这些内容进入后续 ecGSMM 和条件模型
>
> 正式交付：`Evidence-complete reconstruction` 与 `Simulation-qualified GEM` 两个模型层，不再维护第三个独立 high-confidence 模型
>
> 方法学验证伴随协议：[`stage1-comparative-build-and-ablation.md`](stage1-comparative-build-and-ablation.md)，集中规定 Stage 1 所需的传统/现代基线、完整方法、消融模型和 benchmark；旧论文大纲不作为该执行协议的输入

## 1. Stage 1 要解决的科学问题

非模式物种 GSMM 的主要困难不只是“注释不够多”，而是多个来源的不确定性会沿重建过程逐级传播：

```text
基因结构和蛋白序列不确定
        ↓
基因—酶功能和底物特异性不确定
        ↓
Boolean GPR、反应身份、方向和区室不确定
        ↓
草图同时包含缺失反应与错误反应
        ↓
传统 gap filling 只恢复可行性或生长
        ↓
模型可以运行，但可能通过错误旁路运行
        ↓
必需基因、营养利用和改造靶点产生假阳性或假阴性
```

传统的“注释或参考模型 → draft → gap filling → 逐步人工修复”能够产生可用模型，但存在三个方法学局限：

1. 误差校正主要发生在网络组装之后，错误注释和错误模板内容可能已经进入模型；
2. 即使使用多个模板，模板通常被统一合并、全局排序或人工指定角色，很少量化不同模板在不同通路和不同模型属性上的可靠度；
3. gap filling 优化的通常是最小反应数、目标可行性或已知阳性表型，而不是物种特异反应真实性，因而可能牺牲负表型特异性。

本协议检验以下方法学假设：

> 参考模型的可靠性不是一个全局常数，而是随代谢子系统和模型属性变化。若在外部物种上学习 `template × subsystem × attribute` 的能力，并将目标物种的独立证据沿 gene → protein/enzyme → Boolean GPR → reaction/compartment 传播，再在化学、区室、方向、能量安全和正负表型约束下联合组装网络，就能同时提高形式质量、实体正确性和未见表型预测能力。

## 2. 两层模型质量不能混为一个分数

### 2.1 第一层：形式—计算有效性

这一层回答：

> 模型是否能够被标准软件读取，反应是否在形式上合理，注释是否规范，网络是否可计算、可交换和可复现？

主要检查：

- SBML Level 3 FBC 合规和 round-trip；
- 反应化学计量、质量和电荷；
- 注释、标识符和 SBO 覆盖；
- 重复、dead-end、blocked、orphan 和计量循环；
- biomass、维护能、交换边界和代谢任务；
- 无底物 ATP、NADH、NADPH、质子梯度或其他能量生成；
- 数值稳定性和求解状态。

MEMOTE 是这一层的重要标准工具，但总分不是物种特异生物学正确率。MEMOTE 会报告多类结构、注释和网络问题；其默认总分主要由一致性和注释部分组成，一些特异性测试并不进入默认总分，而且没有物种实验数据时无法判断反应是否真的属于目标物种。

### 2.2 第二层：物种特异生物—预测有效性

这一层回答：

> 模型中的基因、蛋白、酶、GPR、代谢物、反应、方向和区室是否真正适用于目标物种，并且模型能否预测未参与重建的数据？

高 MEMOTE 模型仍可能存在：

- 质量和电荷平衡、但目标物种实际不存在的反应；
- 注释完整、但底物或脂肪酸链长特异性错误的酶—反应映射；
- 把复合体 `A AND B` 错写成同工酶 `A OR B`；
- 反应存在但被放入错误区室；
- 过宽可逆性、错误运输或模板物种特异旁路；
- 无基因证据的 gap-filled 反应；
- 通过不真实通路完成生长、biomass 或目标产物任务；
- 对不生长培养基、非必需基因或不可分泌产物产生假阳性。

因此，本协议不以“提高 MEMOTE 总分”为优化终点。MEMOTE 分项和网络安全指标属于必要的形式评价；实体正确率、通路正确率和独立表型预测属于不可替代的第二评价层。

## 3. 方法创新边界

以下做法已有明确先例，不能单独作为创新主张：

- 使用一个或多个参考 GEM；
- 为不同模板设置不同同源阈值；
- 人工选择功能更相近的模板；
- 合并不同工具产生的 draft；
- 根据模型支持数建立反应共识；
- 证据加权或概率化 gap filling；
- 多培养基、正负生长表型或 Pareto gap filling；
- 人工检查质量/电荷、区室、方向和能量循环。

本协议真正需要实现和验证的是以下组合：

1. **通路和属性自适应的模板能力模型**：在外部物种上学习每个参考模型对不同代谢子系统及不同属性的可靠度，而不是由研究者直接规定“某模板最好”。

2. **来源依赖校正**：同一祖先模型的不同版本、共享同一数据库或同一自动流程的模型不是独立证据，必须建立来源谱系并降低重复支持。

3. **实体级证据传播**：不把多个工具压成不可解释的人工总分，而是保留 gene、protein/enzyme、complex/GPR、metabolite、reaction、direction 和 compartment 的原子证据、独立证据组、冲突和校准概率。

4. **联合安全组装**：以化学身份、质量/电荷、区室、Boolean GPR、方向、能量安全及高可信正负表型为硬约束，对证据支持、功能覆盖、受限 gap filling、不可解释阻塞和网络规模进行分层或 Pareto 优化。

5. **严格外部验证**：通过 leave-one-species-out、leave-one-clade-out 和模型谱系留出证明能力矩阵能迁移到未见物种，而不是把 HX308 的人工经验重新包装成算法。

在完成系统检索和验证前，论文中只允许使用：

> 据现有文献检索，尚未发现一种真核 GSMM 重建方法能够通过外物种或外谱系验证，学习 `template × subsystem × attribute` 的条件可靠性，同时校正模型和数据库谱系依赖，并在同一网络组装问题中联合处理化学、区室、Boolean GPR、方向、能量安全及正负表型约束。

不得使用“首次多模板”“首次多证据”“首次多目标 gap filling”或“首次正负表型约束”等宽泛表述。

## 4. 两个正式模型层

### 4.1 Evidence-complete reconstruction

中文建议名：**证据完整重建**。

用途：

- 保存所有可追溯的生物学知识和待检验假设；
- 保留 supported、candidate、conflicted、unresolved 和 rejected 的裁决记录；
- 允许保存尚未进入模拟层的候选反应、候选 GPR、候选区室和替代方向；
- 作为后续证据更新、模型版本演化和实验设计的知识库。

它追求证据完整和可审计，不要求每个候选在当前培养条件下携带通量。

### 4.2 Simulation-qualified GEM

中文建议名：**模拟合格模型**。

用途：

- 只纳入或激活满足明确准入条件的反应表示；
- 用于 FBA/FVA、培养基表型、必需基因和后续 ecGSMM；
- 不允许用身份歧义、错误复合体、任意运输、无证据方向放宽或无限制 gap filling 恢复生长。

两层必须满足：

\[
\mathcal{R}_{\mathrm{simulation}}
\subseteq
\mathcal{R}_{\mathrm{evidence}}
\]

实体置信度通过逐实体账本表达，不再发布第三个独立 high-confidence 模型。若需要查看高可信内容，应由证据阈值从账本动态生成视图，避免三个模型人工维护而漂移。

## 5. 最低输入、推荐输入和范围外数据

### 5.1 最低必需输入

| 数据 | 最低要求 | 用途 |
| --- | --- | --- |
| Genome FASTA | 明确 assembly、菌株和来源 | 坐标和序列基础 |
| GFF3/GTF | 推荐提供；缺失时必须生成 | gene/transcript/CDS 结构 |
| Protein FASTA | 推荐提供；缺失时由结构注释生成 | 功能、定位、同源和 GPR |
| CDS FASTA | 推荐提供；可由 genome + GFF 提取 | 翻译一致性和 gene model 审计 |
| 物种和菌株信息 | 学名、菌株、培养背景 | 参考范围和文献证据 |
| 至少一个阳性培养条件 | 配方或可靠文献条件 | 生长和代谢任务 |
| 至少一个负对照条件 | 无碳/无氮/已知不能利用底物等 | 防止假阳性能力 |
| 科学目标 | 目标产物；若无特定产物，则说明目标表型或预测任务 | 确定重点代谢模块和参考模型检索范围 |

### 5.2 物种—产物顺序判定（开始重建前必须完成）

协议不把“产油型”“抗生素型”等例子预先写成固定分支，也不要求用户自己列出参考模型。未来执行 skill 必须按以下顺序与用户交互：

1. 用户先提供目标物种和菌株；执行智能体核验 taxonomy、基因组版本和细胞结构，并首先判定真核或原核；
2. 执行智能体再询问用户希望研究或生产什么；用户可以给出具体产物，也可以给出生长、底物利用、营养互作等无单一产品的目标；
3. 对具体产物，执行智能体检索并提出其化学类别、生物合成路线和可能涉及的关键子系统，由用户确认科学含义；不得要求用户预先掌握完整通路；
4. 结合真核/原核背景、目标产物类别和关键子系统，形成参考模型检索计划；
5. 继续确认需要预测的表型，例如生长、基因必需性、改造靶点、培养基或产率；
6. 登记已有的阳性、阴性和定量实验，以及不应进入模型的能力、区室或模板特异模块。

用户只需确认物种、目标产物/表型及科学优先级；执行智能体负责完成产物分类、通路解析、模型检索和候选质检。交互结果保存为：

- `project_scope_decision.yaml`；
- `target_product_route.yaml`；
- `reference_model_search_plan.tsv`。

参考模型不是用户的最低输入。执行智能体完成上述判定后，再按三种证据角色检索：

| 角色 | 选择目的 | 示例 |
| --- | --- | --- |
| 亲缘锚点 | 提供目标物种可能具有的反应、同源和区室 | 同属、同科或相邻谱系高质量模型 |
| 通用质量锚点 | 提供模式生物中高质量的核心代谢、化学、GPR 和区室表示 | 与目标细胞结构兼容的高质量模式生物 GEM |
| 目标功能专家 | 强化与目标产物类别直接相关的代谢模块 | 精细脂质、BGC/PKS/NRPS、芳香族降解等经过相应模块验证的模型 |

下列仅用于说明检索逻辑，不是预设的固定分支：

- 用户目标为产油、DHA 或其他 PUFA 时，重点检索产油微生物、精细脂质、FAS、PKS/PFA、延长/去饱和、TAG、脂滴和 β-氧化描述较好的模型；
- 用户目标为细菌抗生素或天然产物时，重点检索具有高质量 BGC、聚酮合酶、非核糖体肽、前体、辅因子和耐受/外排表示的模型；
- 用户只需要通用生长、营养利用和必需性时，优先选择亲缘模型与模式生物高质量模型，不为扩大范围而加入不相关专家模板。

物种—产物判定只决定检索范围和优先评估模块，不直接赋予模板高权重。具体权重仍由外部 benchmark、模板质量、目标物种证据和来源依赖校正决定。

### 5.3 推荐的低成本、通用增强数据

| 数据 | 主要用途 | 说明 |
| --- | --- | --- |
| 生长曲线和细胞干重 | 生长任务与定量误差 | 优先于复杂组学 |
| 多碳源/氮源利用 | 正负表型与运输验证 | 可用小规模培养板完成 |
| 底物消耗和主要产物浓度 | 交换方向、产率和分泌验证 | 必须有单位、时间和培养基基准 |
| 总脂和脂肪酸组成 | 产油物种 biomass 与脂质任务 | 不要求全脂质组 |
| 已有 RNA-seq | gene model、表达支持和冲突复核 | 不直接等同于通量 |
| 已有蛋白质组 | 蛋白存在和 GPR 支持 | 相对丰度不直接定义容量 |
| 少量靶向基因扰动 | 必需性或目标通路验证 | 在具备遗传工具时采用 |
| 关键酶或定位实验 | 解决高影响冲突 | 只针对少量候选 |

### 5.4 Stage 1 范围外

以下数据不是 Stage 1 构建或验收要求：

- `13C`-MFA 或大规模同位素示踪；
- 绝对定量蛋白质组和全局酶活；
- 大规模蛋白互作组；
- 全套亚细胞代谢组；
- `kcat`、蛋白池和酶容量；
- 温度、时间和发酵阶段动态通量模型。

这些数据成本较高、跨物种可获得性有限，不应成为通用 GSMM 重建的前置条件。已有相关数据可以在后续阶段独立使用，但不得把其缺失写成 Stage 1 未完成。

## 6. 统一证据模型

### 6.1 证据对象

每个结论必须对应以下一种或多种对象：

```text
gene structure
  → protein identity
  → enzyme function and substrate specificity
  → enzyme complex / Boolean GPR
  → metabolite chemical identity
  → reaction stoichiometry and existence
  → reaction direction
  → subcellular compartment
  → transport relation
  → network phenotype
```

不得用上游对象的正确性替代下游对象。例如：

- 正确 EC 不保证具体底物反应正确；
- 蛋白存在不保证其在目标条件下承担该反应；
- 反应在模板中存在不保证目标物种具有该反应；
- 合法区室标签不保证定位预测正确；
- 能完成生长不保证生长路径真实。

### 6.2 原子证据字段

每条原子证据至少保存：

- `entity_type`、`entity_id`、`attribute`、`claim`；
- `source_type`、`source_id`、`source_version`、`source_family`；
- `method`、`method_version`、`database_or_training_release`；
- 原始分数、阈值、覆盖度、identity、e-value 或概率；
- `run_status` 与 `observation_status`；
- `independence_group`；
- `supports`、`conflicts` 或 `not_informative`；
- 适用物种、通路、区室和条件；
- 文件 SHA-256、访问日期、许可证；
- 最终裁决、理由、复核者和日期。

`not_run`、`no_hit`、`not_applicable`、`conflict` 和 `rejected` 是不同状态，不得用零分混合。

### 6.3 独立证据组准入原则

默认不采用简单多数投票。一个属性进入正式模型，通常需要：

1. 至少两个方法原理、数据库来源或训练来源不同的证据组一致；
2. 没有触发化学、区室、GPR、方向或网络安全硬冲突；
3. 每个证据组达到预先冻结的最低质量阈值；
4. 相关来源经过降权，不把同一祖先信息重复计数。

以下强证据可以在记录理由后替代“两组一致”：

- 目标物种直接实验；
- 人工审校数据库中实验表征的一对一同源，且关键位点、结构域和底物范围保守；
- 与目标物种同菌株的高质量已发表证据。

单一自动工具、单一模板或单一数据库命中只能生成 candidate，不能独立形成 simulation-qualified 结论。

不同实体不能机械使用同一个证据数。默认规则由 `entity_attribute_profile.yaml` 冻结，目标物种的实际应用决定另存为 `entity_attribute_application.yaml`：

| 对象/属性 | 常规独立证据组合 | 不能被投票覆盖的冲突 |
| --- | --- | --- |
| gene structure | 原始/重建结构注释，加 CDS 翻译、转录或亲缘蛋白中的至少一类正交支持 | 坐标越界、frame 错误、大范围版本错配 |
| protein/enzyme function | 人工审校同源、KO/profile、domain/active-site、专门功能模型中至少两类独立支持 | 关键位点缺失、完整底物范围冲突、严重截短 |
| substrate-specific reaction | enzyme 证据、精确反应数据库、模板通路和目标物种表型中的至少两类支持 | 代谢物身份或化学计量冲突 |
| Boolean GPR | target gene/orthology、复合体组成和物种适用性证据；每个必需 `AND` 亚基逐一通过 | 必需亚基缺失、`AND/OR` 语义冲突 |
| metabolite identity | 唯一结构身份优先；仅有 cross-reference 时才要求至少两个独立化学来源一致 | 立体化学、链长、载体或结构冲突 |
| compartment | 至少两个独立定位证据组一致，或一项直接实验/强同源定位 | 信号肽、跨膜拓扑或目标物种细胞结构冲突 |
| direction | curated direction、热力学、培养条件和高能力模板中的至少两类支持 | 已知不可逆方向或能量安全冲突 |
| transport | transporter family、膜/区室拓扑、底物与方向三个必要维度全部通过；复合体和表型作为附加证据 | 底物未定、膜方向或区室拓扑冲突 |

### 6.4 属性准入函数

对实体 \(e\) 的属性 \(a\)，先在每个来源依赖组内聚合相关工具，避免把同一生物信息重复计票：

\[
\bar{s}_{g,e,a}
=
\operatorname{Aggregate}
\left(
\{s_{i,e,a}:i\in g\}
\right)
\]

对每个独立组定义是否达到该组阈值：

\[
z_{g,e,a}
=
\mathbf{1}
\left(
\bar{s}_{g,e,a}\ge\tau_{g,a}
\right)
\]

将“独立组数量”和“加权支持强度”分开，避免 \(k\) 与 \(\omega\) 的尺度混淆：

\[
m_{e,a}
=
\sum_{g\in\mathcal G^{\mathrm{avail}}_{e,a}}
z_{g,e,a},
\qquad
Q_{e,a}
=
\frac{
\sum_{g\in\mathcal G^{\mathrm{avail}}_{e,a}}
\omega_{g,a}\bar{s}_{g,e,a}
}{
\sum_{g\in\mathcal G^{\mathrm{avail}}_{e,a}}
\omega_{g,a}
}
\]

上式只在 \(\sum_g\omega_{g,a}>0\) 时定义；否则 \(Q_{e,a}=\mathrm{not\_estimable}\)，禁止 `auto_accept`。

对 count-and-score 型属性，常规自动准入可写为：

\[
A_{e,a}
=
\mathbf{1}
\left(
m_{e,a}\ge k^{\min}_{e,a}
\right)
\mathbf{1}
\left(
Q_{e,a}\ge\kappa_{e,a}
\right)
\prod_{h\in\mathcal{H}_{e,a}}
\mathbf{1}(h=\mathrm{pass})
\]

其中：

- \(\mathcal G^{\mathrm{avail}}\)：实际完成并对该属性有信息的独立证据组；
- \(m_{e,a}\)：达到各自组阈值的独立组数量；
- \(k^{\min}_{e,a}\)：最低独立组数量，只具有 count 单位；
- \(\omega_{g,a}\)：根据来源质量和相关性校正的权重；
- \(\tau_{g,a}\)：该证据组的最低质量阈值；
- \(Q_{e,a}\)：归一化加权支持强度，权重整体缩放不会改变其数值；
- \(\kappa_{e,a}\)：加权支持 operating threshold；
- \(\mathcal{H}_{e,a}\)：不能由总分覆盖的硬约束。

对常规区室预测，\(k^{\min}_{e,a}\) 可配置为两个独立机制组；对直接实验定位，允许通过显式 `strong_evidence_override` 绕过证据数量要求。override 永远不能绕过硬约束，且必须记录依据，不能由智能体为满足预期通路临时触发。

\(k^{\min}\)、\(\tau\)、\(\kappa\) 和 \(\omega\) 优先从外部 benchmark 学习。数据不足时采用 `decision_mode=boolean_rule`，只执行预注册组通过规则、必要维度和硬约束，不计算伪精确 \(Q\)；状态标记为 `rule_based_unvalidated`。transport 的三个必要维度、复合体 `AND` 亚基和唯一化学身份属于 conjunction，不参与任意 \(k\) 搜索。若 \(\mathcal G^{\mathrm{avail}}\) 为空、分母为零或必要维度未完成，结果必须为 `deferred`/`not_estimable`，不能把“未运行”当作零分或阴性证据。

### 6.5 来源依赖校正

建立 `source_dependency_graph.tsv`，至少记录：

- 模型版本继承关系；
- 共同祖先模型；
- 共享反应数据库；
- 共享基因注释或同源流程；
- 同一工具的不同版本；
- 同一训练集或模型家族。

若多个来源属于同一依赖组，其总支持不得线性累加。可采用相关性矩阵、层级贝叶斯模型或保守的组内最大值来得到第 6.4 节的 \(\bar{s}_{g,e,a}\)、\(m_{e,a}\) 和归一化 \(Q_{e,a}\)。旧实现若需要保留 `S_ind` 兼容字段，必须定义为 `S_ind=Q`，只能作为归一化诊断量，不能与 count 单位的 \(k^{\min}\) 比较。若尚无足够数据学习 \(\omega_g\)，采用 `decision_mode=boolean_rule`，并标记 `threshold_validation_status=rule_based_unvalidated`、`score_calibration_status=not_probabilistic`。

### 6.6 工具输出如何进入公式

工具必须为某个明确角色服务，不能因为“常见”或“较新”就加入流程。每个工具都要登记角色，但不是每个工具都进入证据评分：

1. 输入和结构质控工具进入 `input_validity`、适用域或硬冲突；
2. 候选生成工具只扩大候选池；
3. 实体证据工具才进入 \(s\)、\(\bar s\)、\(m\)、\(Q\) 或 \(E\)；
4. 化学、区室拓扑和网络安全工具可进入硬约束 \(\mathcal H\)；
5. MEMOTE、表型和其他验证工具进入质量或 held-out 指标，不形成实体支持票。

只有能够对实体 \(e\) 的属性 \(a\) 产生支持、冲突或不确定性观察的输出，才转换为证据接口：

\[
s_{i,e,a}
=
\operatorname{Calibrate}_{i,a}
\left(
\operatorname{raw}_{i,e,a},
\operatorname{coverage}_{i,e},
\operatorname{applicability}_{i,e}
\right)
\]

其中 `raw` 保留工具原分数，`coverage` 表示全长/局部覆盖，`applicability` 表示物种、序列长度、亚细胞结构和训练域是否适用。只有经过外部 benchmark 概率校准时，\(s_{i,e,a}\) 才能解释为概率；否则只能是冻结规则分，并标记 `score_calibration_status=not_probabilistic`。不同工具的原始 score、e-value 或概率不得直接相加。

| 工具或证据来源 | 原始输出 | 进入的实体属性/变量 | 公式中的角色 | 不能支持的结论 |
| --- | --- | --- | --- | --- |
| seqkit、gffread、AGAT | FASTA/GFF 统计、ID/Parent、CDS 重提取和翻译一致性 | `input_validity`、`gene_structure` | 形成结构 \(s_{i,e,a}\)；文件错配、frame/翻译错误进入 \(\mathcal H\) | 不能直接证明酶功能 |
| RepeatModeler/RepeatMasker | repeat family、mask 坐标和比例 | `repeat_context`、结构注释适用域 | 进入 `applicability`，高影响 repeat/gene 冲突进入 \(\mathcal H\) | repeat mask 本身不是基因或酶证据 |
| Bakta、Prokka、PGAP | 原核 gene/CDS 坐标、蛋白和初始功能 | `gene_structure`、候选 `protein_function` | 与翻译、同源和其他来源去相关后进入 \(s\)、\(m\)、\(Q\) | 同源数据库派生功能不能视为独立实验 |
| BRAKER3、MAKER、AUGUSTUS、原始 GFF、RNA-seq/全长转录本 | 坐标、剪接、CDS、翻译、转录和亲缘蛋白支持 | `gene_structure` | 去相关后进入 \(m\)、\(Q\)、\(A_{e,a}\)；结构硬错误进入 \(\mathcal H\) | 多个共享证据的 gene callers 不是多个独立组 |
| BUSCO | lineage marker 的 complete/duplicated/fragmented/missing 统计和实体命中 | `annotation_completeness`、候选结构异常 | 作为输入适用域和验证指标；具体 marker 命中只辅助相应 gene structure \(s\) | 单个 BUSCO 总分不能决定整体重注释或酶功能 |
| KOfam、eggNOG、Mantis、OrthoFinder | KO/profile/orthology 命中 | `protein_function`、部分 `enzyme_function` | 独立组内聚合后进入 \(m\) 与 \(Q\) | 不能单独确定精确底物反应 |
| DIAMOND/BLAST RBH、Swiss-Prot 和实验酶参考集 | 双向/单向同源、identity、coverage、实验功能和位点保守 | `orthology`、`protein_function`、`enzyme_function`、`substrate_scope` | \(s_{i,e,a}\)；强一对一实验同源可触发显式 override；模板 RBH 进入迁移证据 \(E\) | 不能无条件迁移模板区室和 GPR |
| InterProScan 的 InterPro/Pfam、催化位点和结构/Foldseek | domain、active site、fold match | `enzyme_function`、`complex_subunit` | 与同源/EC 工具去相关后进入 \(m\) 与 \(Q\) | 只有结构域不能激活完整反应 |
| PRIAM、EFICAz、CLEAN、DeepEC/DeepECtransformer | EC 候选及模型分数 | `enzyme_function`、EC 层级 | 经适用域和 benchmark 校准后形成 \(s_{i,e,a}\) | 共享训练集的模型不能算多个独立组 |
| antiSMASH、fungiSMASH、DeepBGC、PRISM | cluster 边界、domain、BGC/产物类别和候选酶 | `gene_cluster_membership`、候选 `enzyme_function` 和目标路线覆盖 | 经物种适用域和来源去相关后进入 \(s\)、\(m\)、\(Q\) 与 \(C(x)\) 的候选覆盖；不直接进入正式反应 | BGC 命中不能证明平衡反应、方向或最终 GPR |
| TCDB/TransportDB、TMbed 和定位证据 | family、跨膜拓扑、定位 | `transport_relation`、`compartment` | 独立组通过状态进入 \(m/Q\)，必要维度和冲突进入运输硬约束 | family 命中不能单独确定底物和方向 |
| DeepLoc、TargetP、SignalP、WoLF PSORT、直接定位实验 | 标签、概率、信号肽和区室 | `compartment` | 去相关后形成 \(m/Q\)；直接实验可触发属性特异 override | 两个相关模型不能伪装成两份独立证据 |
| ChEBI、Rhea、MetaNetX、KEGG、BiGG 和结构标识 | 结构、公式、电荷、反应式和 cross-reference | `metabolite_identity`、`stoichiometry`、`reaction_identity` | \(s_{i,e,a}\)；身份/平衡冲突进入 \(\mathcal H\) | 名称相同不能证明化学身份相同 |
| eQuilibrator、人工审校方向和培养条件 | \(\Delta_rG\)、方向和条件范围 | `direction` | 方向 \(s_{i,e,a}\) 与硬冲突 | 标准条件估计不能替代条件特异 TFA |
| RAVEN、CarveMe、ModelSEED、gapseq、AlphaGEM | 草图反应、候选 GPR、区室、方向和来源 | 各候选 `reaction_*` 属性 | 作为独立候选源进入 \(E_{r,a}\)，并按工具谱系去相关 | 自动草图不能直接成为 Simulation-qualified GEM |
| 参考模型及统一 QA | 属性是否存在 \(I_{t,r,a}\)、模型质量、谱系 | \(\widetilde W_{t,r,a}I_{t,r,a}\) | 进入候选属性证据 \(E_{r,a}\) | MEMOTE 高分不能直接变成反应真实性 |
| KEGG、MetaCyc、Rhea、MetaNetX 的通路映射与 Escher/Cytoscape | pathway membership、覆盖、断点和网络视图 | `pathway_membership`、功能覆盖和 gap 诊断 | 进入软归属 \(q_{r,p}\)、\(C(x)\)、\(B_u(x)\) 和复核优先级 | 数据库/可视化中的通路不能自动证明目标物种具有该反应 |
| BOFdat 与目标物种组成数据 | biomass 组分、系数和不确定性 | `biomass_composition` | 进入 biomass 方程、任务约束 \(\mathcal H\) 和敏感性验证 | 默认组成不能替代目标物种来源 |
| 生长/不生长、必需性、底物和产物实验 | 阳性、阴性和定量表型 | \(S^{phenotype}\)、组装约束和独立验证 | 正负表型硬约束、目标函数或 held-out metric | 同一数据不能同时调参又宣称独立验证 |
| COBRApy、libSBML、MEMOTE 和自定义安全测试 | 可行性、格式、平衡、blocked、循环和任务 | \(\mathcal H\)、\(C(x)\)、\(B_u(x)\) 及形式质量指标 | 约束组装和验收 | 不能产生基因/酶/反应的生物证据 |

每次运行输出 `tool_to_evidence_map.tsv`，逐项记录：

- 工具和版本；
- 读取的原始字段；
- 目标 `entity_type` 和 `attribute`；
- `independence_group`；
- score 转换和校准文件；
- 进入 \(s\)、\(\bar{s}\)、\(m\)、\(Q\)、\(A\)、\(W\)、\(E\)、\(\mathcal H\) 或验证指标中的哪一项；旧工件的 `S_ind` 只能作为 `Q` 的兼容别名，不是新 schema 主字段；
- 未覆盖属性和失败回退。

工具选择遵循“先复用、后补缺”：

1. 上次 HX308 构建已经运行、原始输出可追溯、版本和适用域合格的工具优先复用；
2. 现有工具若已覆盖所需属性且具有足够独立性，不因追求工具数量重复运行同类方法；
3. 只有属性缺失、证据组高度相关、工具不适用于目标物种，或外部 benchmark 明确显示必要增益时才引入新工具；
4. 新工具必须先登记版本、许可证、训练来源、适用域和 benchmark，再进入正式公式；
5. 工具失败或无命中保持显式状态，不能通过换工具直到得到期望答案来选择性报告。

### 6.7 阈值状态、外部校准和敏感性分析

#### 当前项目状态

本节区分三件不能混写的内容：

1. **阈值设计原则**：第 6.3–6.6 节定义的 \(k^{\min}\)、\(\tau\)、\(\kappa\)、\(\omega\)、必要维度、硬约束和 override 结构；
2. **现有 HX308 v0.2 工程规则**：为候选排序、人工复核和已冻结工程构建服务的离散分数与经验边界；
3. **新方法的已验证参数**：必须通过目标物种外部数据学习并在留出物种验证后才能获得；是否具有概率含义另行校准和标记。

在首次实现本协议时，不得假定第 3 类参数已经存在。当前 HX308 v0.2 使用的主要工程规则包括：

| 项目 | 现有规则 | 允许的解释 |
| --- | --- | --- |
| gene 证据权重 | evolution `0.30`；structure/function/mechanism 各 `0.20`；context `0.10` | HX308 v0.2 人工冻结权重 |
| reaction 证据权重 | species `0.35`；phylogeny/pathway 各 `0.20`；reference `0.15`；mechanism `0.10` | HX308 v0.2 人工冻结权重 |
| 离散证据分 | `0/0.25/0.50/0.75/1.00` | 有序规则分，不是校准概率 |
| 等级边界 | A：score/coverage 均不低于 `0.80`；B：均不低于 `0.65`；C：score 不低于 `0.45` | 候选分层和人工复核 |
| 独立组 | 建议支持通常要求至少两个 score 不低于 `0.50` 的可用独立组 | 不是任意两个工具投票 |
| PBOX 特例 | score 不低于 `0.45`、coverage 不低于 `0.65`、至少两个独立组；严格 orphan 阈值 `0.75` | 仅为显式 Candidate 拓扑补全；不验证 GPR，不进入 ecGSMM 酶解释 |

这些值分别冻结在 [`hx308_v02_evidence_scoring_policy.tsv`](../../config/hx308_v02_evidence_scoring_policy.tsv) 和 [`hx308_v02_peroxisomal_activation_policy.tsv`](../../config/hx308_v02_peroxisomal_activation_policy.tsv)。现有校准记录的独立正例、负例和留出例均为零，状态为 `not_performed_no_independent_labels`，见 [`evidence_score_calibration.tsv`](../../reports/hx308-v02-evidence/evidence_score_calibration.tsv)。因此：

\[
0.65 \ne 65\%\text{ correct probability},
\qquad
0.80 \ne 80\%\text{ correct probability}
\]

现有值最多标记为 `threshold_validation_status=rule_based_unvalidated` 和 `score_calibration_status=not_probabilistic`，可以作为新实现的对照和候选队列起点，但不能直接称为新方法的通用阈值，也不能用于证明新方法已经完成统计校准。

#### 阈值和裁决状态

“阈值规则有没有在外部物种上验证”和“分数能不能解释为概率”是两件不同的事，必须使用两个正交字段，不能用一个 `calibrated` 混写。

| `threshold_validation_status` | 含义 |
| --- | --- |
| `rule_based_unvalidated` | 按预注册生物学规则冻结，但尚未通过独立外层物种验证 |
| `externally_validated` | 全流程在目标物种外开发，并在物种/谱系留出数据上达到预注册性能 |
| `provisional_ood_transfer` | 来源 profile 已冻结，但当前目标位于边界或域外，只能保守迁移 |
| `not_estimable` | 缺少适用数据，不能给出可靠自动阈值 |

| `score_calibration_status` | 含义 |
| --- | --- |
| `not_probabilistic` | 分数只是有序规则分、相对支持或 operating score，不能解释为正确概率 |
| `probability_calibrated` | score–label 关系在独立外层数据上完成概率校准，并报告 calibration curve、Brier/ECE 和适用范围 |

\(\tau\) 和 \(\kappa\) 是 operating thresholds；即便一条阈值规则已 `externally_validated`，也不表示 `0.80` 等于 80% 正确概率。只有 `score_calibration_status=probability_calibrated` 时，模型输出概率才可在声明的适用域内按概率解释。

来源 profile 的验证状态与目标物种的应用状态也必须分开保存，例如 `source_profile_validation_status=externally_validated`、`target_applied_validation_status=provisional_ood_transfer`。每个实体—属性还必须给出机器可执行的 `decision_status`：

- `auto_accept`；
- `candidate`；
- `deferred`；
- `manual_accept`；
- `manual_reject`；
- `strong_override`；
- `rejected_hard_conflict`。

`strong_evidence_override` 是属性特异的准入路径，不是阈值状态。它只能由 allowlist 中的目标物种直接实验、同菌株高质量证据或实验表征的一对一同源触发，并记录实验类型、identity、双向 coverage、关键位点、底物范围、区室、适用边界和复核者。它只可绕过 `evidence_count`，永远不能绕过化学、区室、GPR、能量安全等硬约束；一对一实验同源对酶家族的强支持不能自动覆盖底物特异性、区室或复合体 GPR。自动工具不得触发 override。

#### 无外部校准时的初始保守规则

首次实现但尚无 benchmark 时，优先使用布尔准入和等权独立组，不把人工小数包装成概率：

| 属性 | `rule_based_unvalidated` 初始规则 |
| --- | --- |
| gene structure | 一个可追溯结构注释路径，加 CDS 翻译、转录证据或亲缘蛋白中的至少一类正交支持；坐标、frame 或版本硬冲突直接失败 |
| protein/enzyme family | 至少两个独立机制组支持，或一个符合 allowlist 的实验表征一对一同源 |
| substrate-specific reaction | 已准入的酶家族证据，加底物/链长/辅因子/催化位点中的特异证据；普通 EC 或家族命中不能单独准入 |
| Boolean GPR | 每个必需 `AND` 亚基分别通过；`OR` 只用于已证明催化同一反应且区室一致的同工酶 |
| metabolite identity | 优先采用唯一结构身份；只有 cross-reference 时至少需要两个独立化学来源一致，立体化学、链长和载体冲突不能投票解决 |
| compartment | 常规自动结论至少需要两个独立机制组兼容，或一项 allowed strong evidence；全序列定位、N 端靶向/信号肽、膜拓扑、直接实验/审校同源分别分组 |
| direction | curated direction 加热力学/培养条件中的至少一类正交支持，或直接反应证据；能量安全冲突直接失败 |
| transport | 必须同时解决 transporter family、膜/区室拓扑和底物/方向；这三项是必要维度，不是任意两票 |

DeepLoc 与 WoLF PSORT 等全序列定位器可以保留为不同观察，但若训练来源或输出高度相关，应先在“全序列定位”组内聚合。TargetP/SignalP 属于 N 端靶向和信号机制，TMbed 属于膜拓扑；它们不能被机械解释成“四个工具中两个相同即通过”。

#### 外部标签和数据划分

校准集必须按属性分别建立正例和负例：

- gene structure：经转录本、蛋白或人工审校支持的正确与错误 gene model；
- enzyme/substrate：实验表征的同源功能、底物范围和明确阴性功能；
- GPR：已知同工酶、复合体和缺失亚基；
- metabolite/reaction：结构、计量、方向和物种存在性真值；
- compartment/transport：实验定位、审校定位、底物和膜拓扑；
- phenotype：未参与候选生成的生长/不生长、必需性、摄取和分泌。

数据划分必须同时实施：

1. leave-one-species-out；
2. 数据允许时的 leave-one-clade-out；
3. model-ancestry holdout；
4. 工具训练集或数据库衍生关系去重；
5. nested validation：内层选择 \(k^{\min}\)、\(\tau\)、\(\kappa\)、\(\omega\) 和超参数，外层只报告性能。

外层留出必须包住完整方法开发，而不只是最后的阈值拟合。一个 outer-test species 及其模型祖先、数据库衍生记录和表型不能参与：

- 工具或注释源的比较与筛选；
- 证据组、必要维度和硬约束 schema 的数据驱动修改；
- template × subsystem × attribute 能力矩阵 \(W\)；
- profile/OOD selector 的特征、距离、边界、优先级或 tie-break；
- score calibration、\(P_r\)、功能覆盖 \(f_{p,r}\)；
- 组装 \(\lambda\)、Pareto tie-break 或消融后方法选择。

每条标签或证据必须在 `evidence_role_registry.tsv` 中只登记一个角色：

| `evidence_role` | 允许用途 |
| --- | --- |
| `candidate_generation` | 生成候选，不用于证明最终方法性能 |
| `threshold_training` | 内层训练阈值、权重或 calibration mapping |
| `override_or_curation` | 对明确属性进行人工/强证据裁决 |
| `heldout_validation` | 仅在所有规则冻结后评价性能 |

同一实验记录不能跨角色重复使用。用于 override 的直接实验不能再作为 held-out validation；override 必须逐属性登记，不能从“酶家族已验证”外推到底物、区室或 GPR。

HX308 v0.2 暴露的问题已经参与了方法问题定义，因此 HX308 应被称为“方法开发后的目标应用与前瞻实验验证”，不能冒充完全盲的 outer species。它的最终反应、人工裁决和实验表型不得参与阈值选择。阈值、代码、参考快照和哈希必须在第一次运行完整 HX308 新方法之前冻结。真正的跨物种泛化结论必须来自完全未参与方法设计的物种或时间冻结后的新证据；若选择解脂耶氏酵母作为外部验证，其所有模型版本、模型祖先、标签和表型也必须退出工具选择、阈值/权重训练、\(W\)、OOD selector 和组装参数选择。

#### 一次校准、多物种复用和适用域

阈值校准是 calibration release 级任务，不是每个目标物种都重新执行的任务。未来 skill 应提供一组版本化 profile：

1. `global_core`：跨物种稳定的化学身份、质量/电荷、GPR 语义和能量安全规则；
2. `domain`：真核、原核及必要的细胞结构差异；
3. `clade_or_tool_domain`：仅在外部 benchmark 证明需要时，为特定谱系、蛋白类型或工具适用域增加部分池化修正；
4. `attribute`：enzyme family、substrate specificity、compartment、transport 等属性各自的阈值；
5. `pathway_risk`：只调整错误代价和验证强度，不因为用户想得到某条目标通路而降低证据阈值。

可使用层级校准表达共享与差异：

\[
\operatorname{link}
\left(
\theta_{g,a,d,c}
\right)
=
\mu_{g,a}
+
u_{a,d}
+
v_{g,a,c},
\]

其中 \(g\) 是独立证据组或工具域，\(a\) 是属性，\(d\) 是真核/原核或细胞结构域，\(c\) 是有足够数据支持的谱系/工具适用域修正。对限制在 \([0,1]\) 的概率或 score mapping 使用 logit link；对正权重使用 log link，对归一化组权重使用 softmax；\(k^{\min}\) 是离散 count 参数，必须单独选择，不能放进连续层级回归。数据稀疏时，\(u\) 和 \(v\) 向全局或 domain profile 收缩；只有独立物种数达到预注册下限时才允许谱系修正，不能把同一物种中的数千条反应行当作数千个独立样本，更不能为单个目标物种自由拟合。

一个新目标物种的正常 skill 路径是：

```text
物种和菌株核验
  ↓
真核/原核、细胞结构和目标属性判定
  ↓
preflight compatibility：排除硬不兼容 profile，冻结候选 profile 和工具计划
  ↓
运行 profile-independent baseline tools 与候选 profile 所需工具的并集，优先读取缓存
  ↓
post-evidence OOD：计算 score/no-hit/domain/conflict 分布漂移
  ↓
选择一个已冻结 profile 和 release
  ↓
不重新搜索 k_min、τ、κ、ω，直接应用冻结参数
```

preflight 先用 taxonomy、真核/原核、细胞结构、细胞器集合和工具版本做硬兼容检查；真核/原核不得跨域复用 enzyme、compartment 或 transport 阈值，`global_core` 只能共享质量/电荷平衡、GPR 语义、能量安全等结构不变量。不兼容 profile 在统计 OOD 前直接排除。随后运行与阈值无关的 baseline 注释工具，或候选 profiles 所需工具并集，再比较蛋白长度/结构域分布、工具 score、no-hit/冲突比例、训练标签覆盖和相对于 calibration species 的分布漂移。

profile selector 自身也属于需要冻结和外部验证的方法组件。其特征定义与预处理、缺失值策略、距离函数、OOD 边界、profile 优先级、tie-break、`borderline_action`、`out_of_domain_action`、`fallback_profile_id`、`auto_accept_allowed` 和 `manual_review_policy` 必须写入 `profile_selection_policy.yaml`，通过 `profile_selection_policy.schema.json` 验证，绑定 release 与参数哈希，并在 outer species 上验证。没有预注册且适用的 fallback 时，域外实体只能进入 `candidate`/`deferred`，不得自动准入。不能使用目标物种的 accepted reaction 数、模型能否生长、MEMOTE 分数、产物可达性或是否得到预期生物学结果来选择 profile。

输出：

- `calibration_release_manifest.json`；
- `calibration_profile_registry.tsv`；
- `profile_selection_policy.yaml`；
- `profile_selection_policy.schema.json`；
- `profile_applicability.tsv`；
- `profile_selection_decision.tsv`；
- `ood_diagnostics.tsv`。

只有 `in_domain` 才能按来源 profile 的 `externally_validated` 含义应用。`borderline` 必须把 `target_applied_validation_status` 降为 `provisional_ood_transfer`，并把 `target_applied_score_calibration_status` 默认降为 `not_probabilistic`，提高人工复核比例并单独报告敏感性；`out_of_domain` 必须执行 selector 中预注册的 rule-based fallback，或保持 `not_estimable + deferred`，不得自动准入，也不能使用目标物种最终结果现场调参。`source_profile_validation_status` 和 `source_score_calibration_status` 必须原样保留，不能因为迁移降级而覆盖来源状态；只有独立 target-domain 概率校准已预先存在时，边界/域外目标才可保留概率含义。

新物种本身不触发完整再校准。只有达到 `calibration_release_manifest.json` 中预注册的 `min_new_independent_species`、`min_consistent_ood_failures`，或触发明确的 tool/database/schema incompatibility rule 时，才离线训练新的 calibration release；这些门槛可以按 profile 不同，但不能在看到结果后再决定。新 release 必须：

1. 增加版本号，不能静默覆盖旧 profile；
2. 重放全部历史 calibration/holdout species；
3. 比较新旧 profile 的实体变化和预测性能；
4. 通过外部留出与敏感性验收；
5. 冻结后才供后续目标物种调用。

当前新物种产生的标签只能进入下一次 calibration release，不能在同一次运行中回写当前 profile 或 selector。这样昂贵的多物种标注和 benchmark 只在版本发布时完成一次，成本由后续所有物种摊销。每个新物种仍需运行自身的序列、功能、定位和模型证据工具，但基于已保存证据表进行 profile 选择和阈值应用通常是轻量计算，不应重新搜索全部阈值。

未来 skill 必须把两种运行模式分开：

| 模式 | 何时运行 | 允许的计算 | 禁止事项 |
| --- | --- | --- | --- |
| `apply_frozen_profile` | 每个新物种 | 运行目标物种必需注释工具；从缓存证据生成 OOD 特征；选择冻结 profile；一次性应用规则 | 不搜索 \(k^{\min}/\tau/\kappa/\omega\)，不以生长、MEMOTE 或目标产物结果挑 profile |
| `build_calibration_release` | 维护者显式启动新版本 | 多物种 nested benchmark、层级估计、selector 训练、敏感性和历史重放 | 不覆盖旧 release，不使用当前待评价物种的 held-out 结果反向优化当前 release |

`build_calibration_release` 只能由上述预注册触发器启动。manifest 还必须记录 parent release、训练/留出物种、代码、容器、参数和输入索引哈希。单个新物种表现不好不能触发现场重调。所有原子证据按 `input_artifact_hashes + entity_map_hash + tool/container/model_release + database_release + parameters_hash + evidence_schema_release` 缓存；若这些键未变化，profile 更新只重算证据聚合、OOD 和裁决，不重复运行昂贵工具。跨物种复用的核心是 calibration profile，不是把一个物种的原始注释结果复制给另一个物种；缓存主要避免相同输入、相同蛋白或相同中间工件重复计算。

#### \(k^{\min}\)、\(\tau\)、\(\kappa\) 和 \(\omega\) 的选择

只对 count-and-score 型属性比较最低独立组数：

\[
k^{\min}_{a}\in\{1,2,3\}
\]

transport 的 transporter family/膜拓扑/底物方向、复合体 `AND` 亚基和唯一化学身份属于 required conjunction，不能用 \(k^{\min}\) 搜索替代。工具或证据组阈值 \(\tau_{g,a}\) 应从该工具的原始 score–label 关系选择，不能让所有工具共享一个 `0.65`；归一化加权支持使用独立的 \(\kappa_a\)。可根据错误代价预注册 operating point，例如：

\[
\max_{\tau,\kappa,k^{\min}}\operatorname{Recall}
\quad
\text{s.t.}
\quad
\operatorname{Precision}\ge P_{\min,a},
\quad
\operatorname{FPR}\le F_{\max,a}
\]

或者在预注册约束下最大化 MCC。\(P_{\min,a}\) 和 \(F_{\max,a}\) 必须按属性风险决定；底物特异性、transport、Boolean GPR 和定位敏感反应通常应比酶家族候选采用更严格的假阳性限制。

权重至少比较：

1. 独立组等权；
2. HX308 v0.2 经验权重，仅作为基线；
3. 在训练物种中学习的非负权重或层级模型；
4. 来源相关性校正前后。

在 \(Q\) 中，权重必须归一化为和为 1，或使用对整体缩放不变的显式分母；不得把权重和再与 count 单位的 \(k^{\min}\) 比较。只有学习权重在外层留出物种上稳定改善预注册指标时才采用；只有模型输出是概率时才同时要求改善概率校准度。若与等权无显著差异，应选择更简单、可解释的等权方案。不得因为学习权重使 HX308 结果更符合预期而采用。`decision_mode=boolean_rule` 时不计算 \(Q\)，也不伪造 \(\omega\) 或 \(\kappa\)。

#### 敏感性、消融和校准验收

阈值报告至少包括：

- 对 count-and-score 型属性执行 \(k^{\min}=1/2/3\) 的独立组消融；
- 每个候选 \(\tau\) 附近的阈值曲线；对旧 `0.65/0.80` 边界可额外报告 `0.55–0.80` 的工程敏感性，但不能用该扫描选择 HX308 最优结果；
- \(\kappa\) 的 operating-point 敏感性；
- 等权、旧经验权重和外部学习权重比较；
- 来源去相关开/关；
- hard constraints 开/关；关闭硬约束只能在隔离 benchmark 副本中量化其作用，任何 hard-off 模型均不得成为 release candidate；
- strong override 开/关及逐项影响；
- profile selector 特征、OOD 边界和 fallback 的预注册敏感性；
- accepted/candidate/rejected 数量和变化实体；
- precision、recall、MCC、AUPRC 和 bootstrap 置信区间；仅对概率输出报告 Brier score、ECE 和 calibration curve；
- 按中心代谢、目标通路、区室、transport 和最差子系统分层结果；
- 正负表型和必需基因的 held-out 性能。

一个阈值版本只有同时满足以下条件才能标记 `threshold_validation_status=externally_validated`：

1. 独立正负标签数量和覆盖范围已报告；
2. 从工具/证据组设计、profile selector、能力矩阵到组装参数的完整流程无物种、模型祖先和工具训练来源泄漏；
3. 外层留出性能达到预注册标准；
4. 主要结论在合理阈值邻域内稳定，或不稳定性被显式报告；
5. 阈值文件、profile selector、训练数据索引、代码、环境和结果哈希全部冻结。

只有在另行满足外层 calibration curve、Brier/ECE 和预注册概率校准标准时，才把 `score_calibration_status` 标记为 `probability_calibrated`；否则即使 operating threshold 已外部验证，也必须保持 `not_probabilistic`。

#### 组装超参数

在缺少外部训练物种时，不先拍值设置 \(\alpha,\lambda_g,\lambda_b,\lambda_f,\lambda_s\)。初版采用分层或 Pareto 顺序：

\[
\text{化学、区室、GPR 和能量硬约束}
\succ
\text{高可信正负表型}
\succ
\text{实体证据}
\succ
\text{最少低可信补全}
\succ
\text{最小网络}
\]

只有在外部训练物种中完成敏感性分析并在留出物种验证后，才允许把上述目标标量化。所有标量权重必须进入 `assembly_objectives_and_parameters.yaml`，分别记录 `parameter_validation_status`、是否具有概率含义、适用范围和冻结哈希。

#### `entity_attribute_profile.yaml` 与应用决定的最低字段

profile 定义与目标物种应用决定必须分层保存。每个 attribute profile 至少记录：

```yaml
schema_version: "1.0"
profile_id: eukaryotic_non_plastid_rule_v1
profile_release: "1.0.0"
attribute_id: compartment
decision_mode: boolean_rule
threshold_validation_status: rule_based_unvalidated
score_calibration_status: not_probabilistic
applicability_scope: eukaryotic_non_plastid_proteins
allowed_domains:
  - eukaryote
required_cell_structures:
  - nucleus
forbidden_domains:
  - prokaryote
compatible_tool_releases:
  DeepLoc: ">=2.1,<3.0"
  TargetP: ">=2.0,<3.0"
group_rule_registry_release: "1.0.0"
group_rule_registry_hash: "sha256:<verified-rule-registry-hash>"
evidence_groups:
  - group_id: whole_sequence_localization
    aggregation_rule_id: aggregate.conservative_after_dependency_collapse.v1
    group_pass_rule_id: compartment.compatible_completed_call.v1
    weight: null
  - group_id: n_terminal_targeting_or_signal
    aggregation_rule_id: aggregate.mechanism_specific_consensus.v1
    group_pass_rule_id: compartment.compatible_targeting_or_signal.v1
    weight: null
  - group_id: membrane_topology
    aggregation_rule_id: aggregate.topology_consistency.v1
    group_pass_rule_id: compartment.compatible_topology.v1
    weight: null
  - group_id: direct_or_curated_localization
    aggregation_rule_id: aggregate.highest_applicable_evidence.v1
    group_pass_rule_id: compartment.allowlisted_direct_support.v1
    weight: null
weight_normalization: not_applicable_boolean_rule
aggregation_rule: count_passed_independent_groups
count_rule:
  k_min: 2
weighted_rule:
  kappa: null
required_dimensions: []
hard_constraints:
  - target_compartment_exists
  - no_unresolved_targeting_topology_conflict
override:
  allowlist:
    - target_species_direct_localization
    - experimentally_characterized_one_to_one_ortholog_for_compartment
  bypasses: evidence_count_only
  must_pass_hard_constraints: true
source_dependency_release: dependency_graph_v1
training_dataset_release: null
selection_metric: pre_registered_boolean_rule
parameter_hash: "sha256:<computed-at-profile-freeze>"
```

每次目标物种应用另存决定，例如：

```yaml
schema_version: "1.0"
target_id: target_species_strain
selected_profile_id: eukaryotic_non_plastid_rule_v1
selected_profile_release: "1.0.0"
selected_profile_parameter_hash: "sha256:<verified-profile-hash>"
profile_selection_policy_release: "1.0.0"
profile_selection_policy_hash: "sha256:<verified-selector-hash>"
ood_status: not_evaluated
source_profile_validation_status: rule_based_unvalidated
source_score_calibration_status: not_probabilistic
target_applied_validation_status: not_estimable
target_applied_score_calibration_status: not_probabilistic
decision_status: deferred
parameters_frozen_before_target_application: true
target_outcomes_used_for_profile_selection: false
```

`entity_attribute_profile.schema.json` 和 `entity_attribute_application.schema.json` 必须分别验证 profile 定义与目标应用的枚举、必填字段和条件依赖；group aggregation/pass 必须引用通过 `group_rule_registry.schema.json` 验证的版本化 rule ID，不能使用执行语义未冻结的自由文本。`boolean_rule` 不得声明伪造权重，只检查版本化 group pass rules、count/conjunction、required dimensions 和 hard constraints；`count_and_score` 必须具有可执行的 group threshold、归一化规则、\(\kappa\) 和权重，并在 \(\mathcal G^{\mathrm{avail}}=\varnothing\) 或 \(\sum_g\omega_g\le0\) 时强制 `deferred`。override 必须声明 `bypasses=evidence_count_only` 与 `must_pass_hard_constraints=true`。包含占位哈希、`ood_status=not_evaluated` 或 `target_applied_validation_status=not_estimable` 的应用配置只能生成 `deferred`，不能自动准入。其他属性采用同一 schema，但必须具有自己的独立证据组、必要维度、硬约束和 override 条件。

## 7. 模板 × 通路 × 属性能力模型

### 7.1 能力张量

对参考模型 \(t\)、代谢子系统 \(p\) 和模型属性 \(a\) 定义：

\[
W_{t,p,a}
=
P
\left(
\text{attribute }a\text{ is correct}
\mid
\text{template }t,\text{subsystem }p
\right)
\]

属性至少包括：

- `reaction_presence`；
- `metabolite_identity`；
- `stoichiometry`；
- `direction`；
- `compartment`；
- `gpr_gene_set`；
- `gpr_boolean_logic`；
- `transport_relation`。

同一反应的不同属性可以由不同专家来源提供。例如，脂质反应存在性可能主要由产油微生物模板支持，化学身份由 Rhea/ChEBI 支持，真核复合体逻辑由 Yeast9 类高质量模型支持，区室则由目标物种定位证据决定。

### 7.2 通路不是硬切块

反应可以属于多个子系统。应使用多标签或软归属：

\[
W_{t,r,a}
=
\sum_p
q_{r,p}W_{t,p,a},
\qquad
\sum_p q_{r,p}=1
\]

运输、辅因子、能量、biomass 和跨区室穿梭不能仅按单个通路局部决定，必须在全网络层重新检查。

### 7.3 能力学习

能力矩阵必须在目标物种之外学习：

1. 冻结高质量参考物种、模型版本和实验真值；
2. 将同一物种所有模型版本及衍生模型归入同一谱系组；
3. 对每个留出物种，禁止其自身及衍生模型进入模板池；
4. 按子系统和属性比较模板转移结果与人工审校模型或独立实验；
5. 计算 precision、recall、AUPRC、MCC、Brier score 和 calibration error；
6. 数据稀疏子系统采用层级收缩，避免少量样本产生极端权重；
7. 在内层训练集确定阈值和超参数，在外层留出物种报告性能；
8. 保存能力矩阵的置信区间和适用范围。

能力矩阵不得由 HX308 的最终结果反向调节后再用于证明 HX308。

新发现且没有历史 benchmark 的参考模型不能直接获得高能力权重。应先运行统一质量审计，并采用以下顺序：

1. 在可用的外部物种上快速回放其反应/GPR/区室转移性能；
2. 以同模型家族或同构建方法的层级先验进行部分池化；
3. 无法评估时使用保守的 provisional 权重；
4. 在结果中单独报告新模板带来的增益和不确定性。

### 7.4 用户目标驱动的产物—通路映射

`target_product_route.yaml` 根据物种背景和目标产物/表型，将全网络分成：

1. 所有模型都必须检查的核心代谢；
2. 由目标物种结构决定的区室、细胞壁、膜和运输；
3. 由用户研究目标决定的重点功能模块；
4. 明确禁止迁移的模板特异模块。

每个重点模块记录：

- 用户目标及目标产品；
- 通路定义和多标签反应范围；
- 所需前体、能量、还原力、辅因子和运输；
- 候选亲缘、通用质量和功能专家模型；
- 需要评价的属性；
- 已有正负表型；
- 完成任务和排除任务。

例如，产油微生物可拆分中心碳、acetyl-CoA、malonyl-CoA、NADPH、FAS、PKS/PFA、延长/去饱和、TAG、脂滴、膜脂、甾醇、β-氧化和脂酰载体运输；抗生素或天然产物项目可围绕 BGC、PKS/NRPS、单体和辅因子供给、外排、耐受及竞争支路建立映射。实际模块必须由“目标物种 → 真核/原核背景 → 目标产物 → 产物类别与路线”逐级推导，不能直接套用示例。

候选模板名称不能写成跨项目固定答案。执行智能体根据物种—产物判定检索最新可用模型，冻结版本和许可后再进入能力评价。模板中的光合、致病、特殊营养或其他不适用模块默认进入排除清单。

## 8. 总体算法

```text
物种识别、真核/原核判定与目标产物确认
  ↓
产物分类、关键通路解析与参考模型检索计划
  ↓
输入与序列冻结
  ↓
全蛋白多源功能、转运和定位注释
  ↓
参考模型质量审计与来源谱系去相关
  ↓
学习 template × subsystem × attribute 能力
  ↓
建立 gene / enzyme / GPR / metabolite / reaction 候选池
  ↓
目标物种证据校准与跨层传播
  ↓
化学、区室、GPR、方向、能量和表型硬约束
  ↓
证据支持、功能覆盖、受限补全和网络规模联合优化
  ↓
Evidence-complete reconstruction
  +
Simulation-qualified GEM
  ↓
形式—计算验证 + 生物—预测盲测
```

候选反应属性证据可写为：

\[
E_{r,a}
=
\operatorname{Calibrate}
\left(
S^{\mathrm{target}}_{r,a},
\sum_t \widetilde{W}_{t,r,a}I_{t,r,a},
S^{\mathrm{database}}_{r,a},
S^{\mathrm{phenotype}}_{r,a}
\right)
\]

其中：

- \(S^{\mathrm{target}}\)：目标物种序列、结构域、关键位点、定位和实验；
- \(\widetilde{W}\)：经过来源依赖校正的模板能力；
- \(I\)：模板是否支持该属性；
- \(S^{\mathrm{database}}\)：公共化学和人工审校数据库证据；
- \(S^{\mathrm{phenotype}}\)：与该属性直接相关的正负表型证据。

不存在独立 benchmark 时不得把 `Calibrate` 写成已经校准的概率，只能输出规则分，并明确记录 `threshold_validation_status=rule_based_unvalidated` 与 `score_calibration_status=not_probabilistic`。

## 9. 七步执行协议

### Step 1：物种—产物判定、输入审计与蛋白集冻结

#### 目标

先按第 5.2 节完成目标物种识别、真核/原核判定、目标产物/表型确认、产物分类和参考检索计划，再建立内部一致的 genome–gene–transcript–CDS–protein 对照。已有结构注释时先审计，不默认从头重注释；只有缺失、版本错配或整体不可用时才重建。

#### 输入路径

| 状态 | 处理 |
| --- | --- |
| Genome、GFF、CDS、Protein 一致 | 保留原始注释，增量修复异常 |
| GFF 可用但缺 CDS/Protein | 从 genome + GFF 重提取并核对 |
| 只有 Protein、无配套 GFF | 优先找回配套文件，否则重建结构注释 |
| GFF 与 genome 版本不符或大范围不可翻译 | 先排除文件配对错误，再重建 |
| 只有 Genome | 按物种类型执行结构注释 |

#### 必做注释和检查

- 组装连续性、污染、重复和物种完整度；
- 真核基因组在需要时进行重复序列建模和屏蔽；
- GFF ID/Parent、坐标和 strand；
- CDS 重提取与翻译一致性；
- 内部终止、异常短蛋白、未知残基、重复 ID；
- 多转录本和主转录本规则；
- gene/transcript/protein 稳定映射；
- 保留供应方 gene model 和原始 product，不用重注释结果静默覆盖；
- 原始与修正版差异；
- 所有输入和派生文件 SHA-256。

推荐工具可包括 `seqkit`、`gffread`、AGAT、BUSCO；只有基因组时，原核可使用 Bakta、Prokka 或 PGAP，真核可使用 BRAKER3、MAKER 或 AUGUSTUS，并按数据可用性加入 RNA-seq、全长转录组和亲缘蛋白证据。真核重复序列可使用 RepeatModeler/RepeatMasker。长读长基因组、全长转录组、RNA-seq 或 CAGE 只在相应问题中增强组装、剪接、基因边界或转录起始位点，不是所有项目的强制输入。所有工具版本、物种模型、训练参数和证据文件必须记录。

#### 产出

- `project_scope_decision.yaml`；
- `target_product_route.yaml`；
- `reference_model_search_plan.tsv`；
- `annotation_intake_decision.tsv`；
- `gene_transcript_protein_map.tsv`；
- `sequence_qc.tsv`；
- 冻结 Protein/CDS FASTA；
- `input_manifest.tsv`。

#### 完成标准

- 目标物种/菌株、真核/原核背景、目标产物/表型、重点模块、预测任务和禁止能力均已确认；
- 执行智能体已形成亲缘、通用质量和目标功能专家三类参考模型检索计划；
- 路径选择有证据，不因单个 BUSCO 分数推翻已有注释；
- 全部后续候选基因可追到冻结蛋白和基因坐标；
- 无法解决的 gene model 以显式状态进入待处理表。

### Step 2：基因、蛋白、酶和转运的多源注释

#### 目标

对冻结蛋白组重建可追溯功能证据，不依赖供应方注释、单一 EC 工具或单一同源模型。

#### 必做证据组

1. 原始 product/function 和公共 accession；
2. KO/profile：KOfam 或等价方法；
3. orthology：eggNOG、OrthoFinder 或等价方法；
4. 人工审校同源：使用 DIAMOND/BLAST 对 Swiss-Prot 或目标酶参考集；
5. domain/active site：InterProScan 输出的 InterPro/Pfam 命中和关键催化残基；
6. 专门 EC 预测：至少一个经过独立评估的方法；
7. transporter：TCDB/TransportDB、膜拓扑和复合体证据；
8. 可选结构证据：结构比对或蛋白语言模型。

这些工具是候选生成器，不是相互独立的自动真值。必须登记数据库和训练来源，划分 independence group。

根据 `target_product_route.yaml` 增加专项候选工具。例如，产油项目需要针对 FAS、PKS/PFA、延长酶、去饱和酶、TAG 和 β-氧化建立经过实验蛋白校准的 HMM/同源参考集；抗生素或天然产物项目可使用 antiSMASH、fungiSMASH、DeepBGC、PRISM 或当时经过评估的等价方法识别 BGC、PKS/NRPS 和修饰酶。这些仍只是说明通用 skill 如何按产物类别选择工具；BGC 或结构域命中只证明候选基因簇/蛋白存在，不自动生成平衡反应或最终 GPR。

通用 EC 候选工具池可包括 Mantis、PRIAM、EFICAz、CLEAN、DeepEC/DeepECtransformer 或构建时经过独立 benchmark 的等价方法。工作流不永久写死某个“最佳工具”，而是生成 `ec_tool_registry.tsv`，记录版本、许可证、数据库/训练集、适用 EC 层级、独立 benchmark、阈值和选择理由。

#### EC 和底物特异性

完整四级 EC、部分 EC、多功能酶和无调用必须分开。精确酶—反应映射还要检查：

- 全长覆盖和关键结构域；
- 催化位点；
- 底物、辅因子和链长特异性；
- 通路上下文；
- 区室兼容性；
- 蛋白长度、融合和截短；
- 参考物种实验功能是否可迁移。

至少两个独立证据组一致才可常规接受。两个共享同一训练集的深度模型不算两个独立组。单一强实验同源可按高等级证据接受，但必须记录保守位点和适用边界。

RNA-seq 和蛋白质组只能增强基因/蛋白存在证据，通常不能直接确认精确底物特异性；结构预测和 Foldseek 可辅助远缘同源判断；靶向酶活、底物转化、敲除/互补或纯化蛋白实验才可作为关键精确功能的强验证。未表达也不能单独证明基因或反应不存在。

#### 产出

- `protein_function_evidence.tsv`；
- `gene_ko_ec_domain.tsv`；
- `gene_enzyme_candidates.tsv`；
- `transporter_candidates.tsv`；
- `annotation_conflicts.tsv`；
- `original_vs_reannotation.tsv`；
- `ec_tool_registry.tsv`；
- `tool_to_evidence_map.tsv`；
- `annotation_source_dependency.tsv`。

#### 完成标准

- 每条功能结论可回到原始输出；
- gene、protein、enzyme、EC 和 substrate-specific reaction 不被混成一个标签；
- 全部蛋白都有 completed/no-hit/not-run/failed 状态；
- 冲突不采用“最后运行工具覆盖前者”。

### Step 3：目标驱动的参考模型库、通路专长和候选骨架

#### 目标

利用参考模型提高候选召回率，同时防止模板物种能力、错误和共享祖先被无条件继承。

#### 参考模型审计

每个模型记录：

- 物种、菌株、版本、发布日期、文件哈希和许可证；
- model ancestry、数据库和构建工具；
- MEMOTE 分项、SBML 可读性、GPR、区室；
- 质量/电荷、方向、重复、能量循环；
- 各子系统反应、GPR、方向和区室覆盖；
- 可迁移模块与禁止迁移模块。

不得只按总 MEMOTE 或系统发育距离选择模板。

#### 能力学习和候选生成

- 按第 7 节学习 `W(template, subsystem, attribute)`；
- 按用户确认的产物—通路映射检索亲缘、通用质量和目标功能专家模型；
- 通过 DIAMOND/BLAST 的 RBH 或经验证的单向同源关系、OrthoFinder、KO/EC 和结构证据生成目标物种候选；
- 模板仅为每个候选属性提供支持，不直接复制目标物种 GPR；
- RAVEN、CarveMe、ModelSEED、gapseq、AlphaGEM 等自动模型作为独立候选来源；
- 完全相同、方向差异、区室差异、辅因子差异和 generic/specific 反应分别处理；
- 对反应和代谢物建立结构优先 crosswalk；
- 保存未入选模板及原因，避免只展示成功模板。

模型读写和审计可使用 COBRApy、RAVEN、libSBML 和 MEMOTE；标识与化学 crosswalk 可使用 MetaNetX、BiGG、ChEBI、KEGG 和 Rhea。工具只负责生成或检查候选，不能替代模板能力评估和目标物种证据。

#### 产出

- `reference_model_registry.tsv`；
- `reference_model_qa.tsv`；
- `source_dependency_graph.tsv`；
- `template_subsystem_attribute_competence.tsv`；
- `reference_gene_orthology.tsv`；
- `candidate_reaction_attribute_evidence.tsv`；
- `metabolite_crosswalk.tsv` 和 `reaction_crosswalk.tsv`。

#### 完成标准

- 能力矩阵来自目标物种外部数据，或明确标记为尚未校准；
- 每个候选属性保留所有支持、冲突和依赖组；
- 多模型不是简单并集，也不是研究者事后指定“哪个模板最好”。

### Step 4：目标物种 Boolean GPR 重建与跨层传播

#### 目标

建立目标物种自己的 gene–protein–reaction 逻辑，并把上游不确定性传播到反应，而不是继承模板字符串。

#### 必做规则

- 同工酶用 `OR`；
- 必需复合体亚基用 `AND`；
- 融合蛋白、旁系同源和 alternative complex 单独表达；
- 复合体缺少必要亚基时，不得把 `AND` 简化成 `OR`；
- 暂未达到正式准入条件的关系进入 `proposed_gpr`，不写入 `final_gpr`；
- spontaneous、diffusion、exchange、biomass、gap-fill 和 unresolved enzyme 分开；
- GPR 使用 AST 规范化，并用 SAT/BDD 或真值表比较逻辑等价性。

若 gene-level 支持经过校准，可对同工酶采用：

\[
P_{\mathrm{OR}}
=
1-\prod_i(1-P_i)
\]

对必需复合体采用经验证的 noisy-AND、联合概率或保守最小值。存在相关亚基或共同注释来源时不能直接假设独立。任何传播公式都必须用已知 GPR benchmark 校准；否则保留区间和规则状态。

反应证据至少由以下属性共同决定：

\[
P_r
=
f
\left(
P_{\mathrm{GPR}},
P_{\mathrm{reaction\ identity}},
P_{\mathrm{direction}},
P_{\mathrm{compartment}},
P_{\mathrm{transport}}
\right)
\]

任何一个硬属性失败时，综合分不能使反应进入 simulation-qualified 模型。

#### 产出

- `gene_reaction_evidence.tsv`；
- `gpr_candidates.tsv`；
- `gpr_decisions.tsv`；
- `gpr_semantic_validation.tsv`；
- `unresolved_complexes.tsv`。

#### 完成标准

- 所有 final GPR 可解析且只使用冻结 gene ID；
- gene set 正确性和 Boolean 逻辑正确性分别评价；
- 复合体缺亚基、候选同工酶和无基因反应没有被隐式修复。

### Step 5：代谢物、反应、方向、区室和运输标准化

#### 目标

保证每条进入模拟层的反应在化学身份、计量、方向和空间位置上可审计。

#### 代谢物和反应身份

优先顺序：

1. InChIKey、SMILES 或结构；
2. ChEBI；
3. Rhea；
4. MetaNetX；
5. KEGG；
6. BiGG；
7. 名称只作最后辅助。

脂质还要记录：

- 碳链长度和双键数；
- 双键位置和构型；
- free fatty acid、CoA、ACP 或其他载体；
- sn 位点和脂类类别；
- generic pool 与明确分子种；
- 反应区室。

身份歧义可以保存在 evidence-complete 层，但不得进入 simulation-qualified 层。

#### 区室化证据策略

真核物种至少选择原理互补的定位证据：

- 全蛋白定位模型，如 DeepLoc；
- N 端靶向模型，如 TargetP；
- 信号肽模型，如 SignalP；
- 物种适用的定位模型，如 WoLF PSORT；
- 跨膜拓扑，如 TMbed；
- 人工审校同源、通路拓扑、实验定位或亚细胞蛋白质组。

常规自动接受需要：

1. 至少两个独立定位证据组支持同一兼容区室；
2. 工具分数达到预设阈值；
3. 信号肽、跨膜拓扑和反应类型不冲突；
4. 目标区室在目标物种中存在；
5. 对定位敏感反应没有高等级相反证据。

“四个工具中两个相同”可以作为实现形式，但必须先确认这两个工具不属于同一方法或训练来源。只有一个自动工具支持时保持 candidate。直接实验定位或实验表征的一对一同源可以按更高等级处理。

多标签预测应保留候选集合，不强制压成唯一标签。长蛋白、融合蛋白、信号肽切割和模型长度截断必须单独记录。

#### 方向和运输

- 方向证据按目标物种实验、人工审校反应、热力学、培养条件、模板能力和数据库顺序综合；
- 可使用 eQuilibrator 或等价热力学资源提供方向证据，但不能把单一标准条件估计冒充完整的 condition-specific TFA；
- undirected cross-reference 不能继承可逆性；
- family-level 转运蛋白命中不能自动确定底物、方向或复合体；
- 不允许用任意运输反应连接原本隔离的区室；
- 运输反应必须同时满足底物身份、膜/区室拓扑和基因或表型证据，或作为显式低可信补全。

#### 产出

- `metabolite_identity_evidence.tsv`；
- `reaction_chemistry_audit.tsv`；
- `protein_localization_evidence.tsv`；
- `reaction_compartment_decisions.tsv`；
- `reaction_direction_decisions.tsv`；
- `transport_reaction_registry.tsv`；
- `identity_and_localization_conflicts.tsv`。

#### 完成标准

- 活跃普通内部反应质量和电荷平衡；exchange、demand、biomass、聚合和未知组成例外有明确定义；
- 每个活跃代谢物具有唯一化学身份或明确的受控 generic 定义；
- 区室结论达到独立证据要求；
- 方向和运输没有从单一模板静默继承。

### Step 6：证据约束的联合网络组装

#### 目标

从候选池选择最小、可靠、功能充分且不产生已知假能力的反应集合。gap filling 只是候选生成和受限求解的一部分，不是生物学真值。

#### 决策变量

可为以下对象设置变量：

- 候选反应是否进入模拟层 \(x_r\)；
- 备选 GPR 是否采用 \(z_{r,k}\)；
- 反应区室 \(q_{r,c}\)；
- 方向表示 \(d_r\)；
- 是否属于 gap-fill、transport 或 reversibility relaxation；
- 每个培养条件的通量向量。

联合求解前必须对中心碳、能量、氨基酸、核苷酸、脂质、辅因子、氮/硫/磷、细胞结构、生物量前体、目标产物和跨区室运输完成覆盖与断点分析。可使用 KEGG、MetaCyc、Rhea 和 MetaNetX 建立通路映射，使用 Escher/Cytoscape 查看高影响断点；可视化或数据库命中不构成自动准入证据。

#### 目标函数

推荐使用分层目标或 Pareto 优化。需要标量化时，可使用：

\[
\max_x
\left[
\sum_r x_r
\log\frac{P_r}{1-P_r}
+\alpha C(x)
-\lambda_gG(x)
-\lambda_bB_u(x)
-\lambda_fF_u(x)
-\lambda_s|x|
\right]
\]

其中：

- \(P_r\)：经过模板依赖校正和跨层传播的反应证据；
- \(C(x)\)：预定义功能、biomass 前体和代谢任务覆盖；
- \(G(x)\)：无基因 gap-fill、任意运输和方向放宽的代价；
- \(B_u(x)\)：在定义的培养基/任务集合中仍普遍阻塞且无法解释的内容；
- \(F_u(x)\)：不确定负表型上的假阳性惩罚；
- \(|x|\)：防止无意义扩大网络。

数值实现时将 \(P_r\) 截断在 \([\epsilon,1-\epsilon]\)，避免 log-odds 无穷大；\(\epsilon\) 必须冻结并进入敏感性分析。

证据支持和 unsupported penalty 不重复计算：低证据已经通过 log-odds 降低；只有明确 gap-fill、边界放宽或无基因补全再进入 \(G(x)\)。

不得惩罚所有 blocked reactions。条件特异、次级代谢、未配置培养基、generic lipid 表示或证据完整层的候选都可能合理地 blocked。只处理在定义条件集合中普遍阻塞、缺少证据且无明确生物学理由的内容。

超参数只能在训练物种中确定，不能根据 HX308 最终结果调节。数据不足时应报告 Pareto 解或敏感性范围，而不是给出伪精确权重。

#### 硬约束

Simulation-qualified GEM 至少满足：

1. 普通内部生化反应质量和电荷平衡；
2. 活跃实体化学身份唯一，受控 generic 表示除外；
3. 方向与热力学、培养条件和高等级证据兼容；
4. 区室与定位证据兼容；
5. 必需复合体亚基完整，不错误简化 Boolean GPR；
6. 不产生无底物 ATP、NADH、NADPH、质子梯度或其他能量/物质；
7. 在每个高可信阳性条件中存在满足最低 biomass/任务通量的可行解；
8. 在每个高可信阴性条件中最大 biomass 或指定能力不超过阈值；
9. gap-fill 只能从预注册、完成化学和适用性检查的候选池选择；
10. 每种低可信补全数量、来源和适用条件有上限；
11. 不能通过批量开放 exchange、sink、demand 或可逆性绕过真实通路；
12. Evidence-complete 与 Simulation-qualified 的成员关系可机器验证。

阳性表型要求“存在可行通量”即可直接编码。阴性表型要求“所有可行通量都不能生长”，实现时需要对最大 biomass 问题进行 LP 对偶化、分解或迭代 cut，不能只找到一条零生长通量就误判为阴性满足。

#### 替代解和不确定性

- 枚举或采样多个近最优网络；
- 记录每个候选在近最优模型中的出现频率；
- 输出共同核心、替代通路和冲突点；
- 高影响但无法唯一裁决的反应进入实验优先级；
- 不把任意一个 MILP 最优解当作唯一生物学事实。

#### 产出

- `assembly_candidate_pool.tsv`；
- `assembly_constraints.tsv`；
- `assembly_objectives_and_parameters.yaml`；
- `alternative_network_ensemble.tsv`；
- `accepted_reactions.tsv`；
- `deferred_or_rejected_reactions.tsv`；
- Evidence-complete 与 Simulation-qualified 草稿；
- 完整选择/拒绝理由账本。

#### 完成标准

- 所有加入、删除、关闭、方向变化和 GPR 选择可解释；
- gap filling 没有越过化学、区室、GPR、方向和能量硬约束；
- 高可信正负表型同时满足；
- 替代解和未决项没有被隐藏。

### Step 7：biomass、培养基、两层验证与发布

#### 目标

建立可解释的 biomass 和培养条件，并分别证明形式—计算有效性与生物—预测有效性。

#### Biomass 和培养基

- biomass 至少包括蛋白、RNA、DNA、脂质、糖、细胞壁和必要辅因子；
- 系数统一质量和单位基准；
- 优先使用目标物种实测的宏量组成、总脂和主要脂肪酸组成；
- 缺失项可用近缘文献范围，但必须做不确定性和敏感性分析；
- GAM、NGAM 标明实测、文献迁移或暂定；
- 培养基逐成分映射到 exchange，复杂成分不得无条件展开成所有可能营养物；
- 无碳、无氮、无磷和已知不可利用底物作为负对照；
- 目标产油物种至少配置 acetyl-CoA、NADPH、脂肪酸、TAG 和目标 PUFA 等任务。

#### 形式—计算验证

- SBML Level 3 FBC validation 和 round-trip；
- MEMOTE 总分及全部分项，不只报告总分；
- 质量/电荷不平衡率和公式/电荷覆盖；
- blocked、dead-end、orphan、重复和计量循环；
- 无底物 ATP/NAD(P)H、质子和碳/氮生成；
- biomass 前体和预注册代谢任务；
- FBA、FVA 和必要的 flux sampling；
- Evidence-complete/Simulation-qualified 集合、GPR、bounds 和化学不变量。

可使用 COBRApy 执行 FBA/FVA、网络操作和任务测试，libSBML 验证 SBML，MEMOTE 生成标准质量报告；当具有匹配的目标物种组成数据时，可使用 BOFdat 辅助 biomass 建立，但不得用其默认值替代来源记录和敏感性分析。

#### 生物—预测验证

| 层级 | 指标 |
| --- | --- |
| gene → enzyme | EC precision/recall、AUPRC、底物特异性正确率 |
| GPR | gene-set F1、AND/OR 结构准确率、Boolean semantic exact match |
| metabolite/reaction | 身份、计量、方向和存在性 precision/recall |
| compartment | accuracy、macro-F1、MCC 和冲突率 |
| pathway | 分通路 reaction/GPR AUPRC、任务覆盖和普遍阻塞率 |
| growth/no-growth | MCC、balanced accuracy、sensitivity、specificity |
| essentiality | MCC、precision、recall、AUPRC |
| quantitative phenotype | 生长率、底物消耗、主要产物和总脂的 MAE/RMSE |
| confidence | Brier score、ECE 和 calibration curve |

不能只报告宏平均。所有项目必须分别报告中心碳、能量、运输、目标产物相关模块和最差子系统表现；HX308 还要单独报告脂质/TAG、PUFA/PKS 和 β-氧化。

#### 两个正式发布模型

1. Evidence-complete reconstruction；
2. Simulation-qualified GEM。

每个模型发布：

- canonical SBML；
- 可重建 JSON/MAT；
- 逐实体证据和成员关系账本；
- biomass、培养基、bounds 和任务配置；
- MEMOTE、网络安全和表型验证结果；
- 构建环境、数据库快照、脚本和 manifest；
- 已知失败、适用条件和不能支持的结论。

#### 完成标准

- 至少一个阳性培养条件可完成预期生长和核心任务；
- 高可信负对照不产生假阳性能力；
- 能量安全和 SBML 往返通过；
- 形式质量和生物预测质量分别报告；
- 所有文件与输入、代码、参数和数据库版本哈希绑定；
- 失败任务不通过无证据补反应被掩盖。

## 10. 验证新方法的比较和消融

### 10.1 必须比较的基线

- 最近缘单模板；
- 全局最高质量单模板；
- 多模板简单并集；
- 全局模板优先级；
- 每模板独立同源阈值与重复反应最高同源分；
- 按模型支持数建立的共识；
- 传统 parsimonious gap filling；
- 可运行时的 RAVEN/MetaDraft、CarveFungi、GEMsembler、AlphaGEM；
- 多培养基或证据加权 gap-filling 基线；
- 完整新方法。

### 10.2 核心消融

| 消融 | 验证的问题 |
| --- | --- |
| 全局模板权重替代 `template × subsystem` | 模板专长是否确实具有通路异质性 |
| 去掉 attribute 维度 | 同一反应的化学、GPR、方向和区室是否需要不同专家来源 |
| 去掉来源依赖校正 | 共享祖先是否制造虚假多源共识 |
| 去掉 gene→complex→GPR 传播 | Boolean GPR 是否改善必需性预测 |
| 区室采用单工具或不要求独立证据 | 多证据区室化是否减少错误跨区室能力 |
| 只用阳性表型 | 负表型是否抑制 gap filling 假阳性 |
| 去掉能量安全约束 | ATP/NAD(P)H 等伪生成是否增加 |
| 去掉功能覆盖 | 过度精简是否损失真实反应召回 |
| 去掉 gap-fill/网络规模代价 | 无支持反应和替代旁路是否增加 |
| 完整方法 | 综合实体正确性、预测准确性与成本 |

最关键的预注册比较是：

\[
\text{global template}
\quad\mathrm{vs}\quad
\text{pathway-specific template}
\quad\mathrm{vs}\quad
\text{pathway × attribute-specific template}
\]

以及：

\[
\text{positive phenotypes only}
\quad\mathrm{vs}\quad
\text{positive + negative phenotypes}
\]

### 10.3 数据划分和防泄漏

1. **连续通路遮蔽**：遮蔽完整通路片段，不只随机删除孤立反应；
2. **Leave-one-species-out**：目标物种全部模型版本退出模板和训练；
3. **Leave-one-clade-out**：测试更远的跨谱系迁移；
4. **Model-ancestry holdout**：同一祖先模型及其衍生物一起留出；
5. **Independent phenotype holdout**：表型不参与候选筛选、阈值学习和参数选择；
6. **时间冻结**：数据库和模型快照按日期冻结，后续新增知识只用于真正前瞻测试。

统计单位应是独立物种、模型家族或实验条件，不能把数千条相关反应当作数千个完全独立样本。

## 11. 论文实证范围：裂殖壶菌 HX308

通用协议可以服务于不同物种和产物，但本文不以“覆盖尽可能多的应用类型”为结果。论文以裂殖壶菌 HX308 的完整重建和脂质代谢预测为主体；若需要跨物种外部验证，最多加入解脂耶氏酵母这一具有高质量资源和产油表型数据的真核产油微生物。抗生素、BGC 或其他产品类型只用于解释未来 skill 的通用交互逻辑，不进入本文主要 Results。

HX308 是方法应用和前瞻实验验证对象，不是完全盲的外层测试物种：iHX308 v0.2 暴露的问题已经帮助定义了新方法要解决的错误类型。任何“跨物种泛化”主张必须另由未参与方法设计的物种或时间冻结后的新证据支持。若解脂耶氏酵母承担这一角色，其模型、祖先模型、标签和表型必须完全退出阈值、权重、能力矩阵、profile selector 和组装超参数开发。

### 11.1 需要重点学习的子系统

- 真核核心代谢和复合体；
- acetyl-CoA、malonyl-CoA、ATP 和 NADPH 供给；
- FAS 与 PKS/PFA 两条脂肪酸合成路线；
- 延长、去饱和和 PUFA；
- PA/LPA/DAG/TAG；
- 膜脂、甾醇和脂质重塑；
- 过氧化物酶体/线粒体 β-氧化；
- 跨区室脂酰载体和运输。

### 11.2 参考模型只作为候选专家

- 近缘破囊壶菌模型：候选 PUFA、PFA/PKS 和近缘区室证据；
- 产油酵母模型：候选 FAS、TAG、脂滴和脂质重塑证据；
- Yeast9 类模型：候选真核核心代谢、复合体 GPR 和规范化证据；
- 精细脂质藻类/硅藻模型：候选脂质化学和链长表示；
- 光合和模板特异反应必须排除或单独验证。

具体权重由外部 benchmark 学习，不能因为预期 HX308 产油就自动把产油模板的所有脂质反应升级。

### 11.3 当前 iHX308 v0.2 的角色

当前 iHX308 v0.2 是高质量工程基线和重放数据集，不应追溯性改写为“已经由本新算法构建”。新方法必须从冻结输入重新运行，并与以下版本比较：

- 原始自动/模板草图；
- 当前人工证据裁决 v0.2；
- 不含通路能力矩阵的消融版本；
- 完整新算法版本。

只有重新运行和独立验证后，才能把性能变化归因于新方法。

### 11.4 HX308 的成本可控验证

优先：

- 已有阳性培养基；
- 无碳、无氮和若干不可利用底物；
- 生长曲线、细胞干重和主要底物消耗；
- 总脂、DHA、C16:1 和主要脂肪酸组成；
- 少量关键 FAS、PFA/PKS、延长/去饱和或 β-氧化基因扰动；
- 关键冲突酶的靶向酶活或定位。

Stage 1 不要求 `13C`-MFA。温度、时间转录组和发酵阶段数据留给后续条件模型，不能反向用于证明基础反应存在性。

## 12. Stage 1 向 ecGSMM 的接口

| 交付物 | 最低要求 |
| --- | --- |
| Simulation-qualified GEM | canonical SBML、版本、哈希和适用培养条件 |
| Evidence-complete reconstruction | 候选、冲突、拒绝和未决状态 |
| 冻结蛋白组 | gene ID、protein ID、sequence、SHA-256 |
| GPR | proposed/final、Boolean AST、证据和状态 |
| EC/酶功能 | 完整/部分 EC、底物特异性、来源和不确定性 |
| 区室 | protein 定位证据、reaction compartment 和冲突 |
| 反应类型 | enzymatic、transport、spontaneous、exchange、demand、biomass、gap-fill |
| 证据概率或规则分 | threshold validation、score calibration 双状态和适用范围 |
| 未决表 | gene model、复合体、GPR、区室、方向和 transport 风险 |

ecGSMM 只能对 Simulation-qualified GEM 中具有合法 GPR 和酶映射的反应施加容量。若第二阶段发现基础反应、GPR、区室或方向错误，必须回到 Stage 1 形成新版本，不能在 ecGSMM 层静默修复。

## 13. 标准产物目录

```text
stage1/
  inputs/
    input_manifest.tsv
    annotation_intake_decision.tsv
    project_scope_decision.yaml
    target_product_route.yaml
    reference_model_search_plan.tsv
  evidence/
    protein_function_evidence.tsv
    gene_enzyme_candidates.tsv
    entity_attribute_profile.yaml
    entity_attribute_profile.schema.json
    group_rule_registry.yaml
    group_rule_registry.schema.json
    ec_tool_registry.tsv
    tool_to_evidence_map.tsv
    annotation_source_dependency.tsv
    metabolite_identity_evidence.tsv
    candidate_reaction_attribute_evidence.tsv
    protein_localization_evidence.tsv
    source_dependency_graph.tsv
    evidence_cache_manifest.tsv
  calibration/
    calibration_release_manifest.json
    threshold_label_registry.tsv
    threshold_data_splits.tsv
    evidence_role_registry.tsv
    calibration_profile_registry.tsv
    profile_selection_policy.yaml
    profile_selection_policy.schema.json
    profile_applicability.tsv
    profile_selection_decision.tsv
    ood_diagnostics.tsv
    threshold_selection.yaml
    threshold_sensitivity.tsv
    threshold_weight_comparison.tsv
    threshold_holdout_metrics.tsv
    threshold_calibration_metrics.tsv
  competence/
    template_subsystem_attribute_competence.tsv
    competence_calibration.tsv
  decisions/
    entity_attribute_application.yaml
    entity_attribute_application.schema.json
    gpr_decisions.tsv
    reaction_compartment_decisions.tsv
    reaction_direction_decisions.tsv
    transport_reaction_registry.tsv
    accepted_reactions.tsv
    deferred_or_rejected_reactions.tsv
  assembly/
    assembly_constraints.tsv
    assembly_objectives_and_parameters.yaml
    alternative_network_ensemble.tsv
  models/
    evidence_complete.xml
    simulation_qualified.xml
  validation/
    formal_computational_quality.json
    biological_predictive_quality.json
    ablation_results.tsv
  manifest.json
```

所有表需要 schema、主键、外键、枚举、哈希和重建命令；不得只保存最终 SBML。

## 14. Skill 模块边界

```text
gsmm-intake
  输入：物种/菌株 + 目标产物或表型 + genome + optional GFF/GTF/CDS/protein
  输出：物种/真核原核判定、目标产物分类、通路映射、参考检索计划、冻结序列集、ID map、QC、硬兼容 preflight、候选 profiles 和冻结工具计划

gsmm-annotate
  输入：protein set + original annotation + frozen databases + baseline/candidate-profile 工具并集
  输出：gene/protein/enzyme/transporter 原子证据、来源依赖和 post-evidence OOD 所需分布

gsmm-calibration-profile
  输入：taxonomy/cell structure + target attributes + frozen profile registry + target evidence distributions
  输出：在注释证据生成后以冻结 selector 选择 profile/release，给出 in-domain/borderline/out-of-domain、来源/应用双状态和预注册降级策略；不按目标结果重调阈值，新标签只进入下一 release

gsmm-reference-competence
  输入：reference models + held-out truth sets
  输出：template × subsystem × attribute 能力矩阵

gsmm-candidate-and-gpr
  输入：target evidence + competence matrix
  输出：candidate attributes、proposed/final GPR 和传播结果

gsmm-chemistry-compartment
  输入：candidate model + chemical/localization evidence
  输出：identity、stoichiometry、direction、compartment 和 transport decisions

gsmm-assemble
  输入：candidate universe + positive/negative phenotypes + constraints
  输出：模型集合、Evidence-complete 和 Simulation-qualified 草稿

gsmm-validate-release
  输入：models + biomass + media + held-out truth
  输出：两层质量报告、消融、发布包和 ecGSMM handoff
```

每个模块可以 `PASS_WITH_DECLARED_GAPS`，但必须把缺失、冲突和降级状态传递到下游。人工只处理高影响冲突和无法算法裁决的边界案例；人工决定必须进入与自动决定相同的证据账本。

## 15. 最终检查清单

- [ ] genome/GFF/CDS/protein 已审计并冻结；
- [ ] 目标物种与菌株已核验，真核/原核背景已判定；
- [ ] 目标产物/表型、产物类别、重点模块、预期预测和禁止能力已确认；
- [ ] 执行智能体已按亲缘、通用质量和目标功能专家三类检索参考模型；
- [ ] 基因、蛋白、酶、转运和定位注释步骤完整；
- [ ] 每个工具均已映射到输入质控、候选生成、实体证据、硬约束或验证角色；只有实体证据进入评分；
- [ ] 每项正式属性通常具有至少两个独立证据组或一项可解释强证据；
- [ ] 工具、数据库、训练集和模型谱系依赖已校正；
- [ ] 每个 count-and-score 属性的 \(k^{\min}\)、\(\tau\)、\(\kappa\)、归一化 \(\omega\)、硬约束和 override 均已冻结；必要维度仍按 conjunction 执行；
- [ ] threshold validation 与 score probability calibration 使用两个正交状态，实体决定具有机器可执行 `decision_status`；
- [ ] 新目标物种只选择冻结 calibration profile，没有逐物种重新搜索阈值；
- [ ] 新目标默认运行 `apply_frozen_profile`；只有预注册批量/域外/工具数据库版本触发器才能启动 `build_calibration_release`；
- [ ] 原子证据按输入工件、实体映射、工具/容器/模型、数据库、参数和 schema 哈希复用，profile 更新未重复运行无变化的昂贵注释步骤；
- [ ] profile 先通过真核/原核、细胞结构和工具版本硬兼容检查，再在 baseline/候选工具证据产生后完成 OOD 选择；
- [ ] profile selector 的特征/预处理、缺失值、距离、边界、优先级、tie-break 和 fallback 已冻结、通过 schema 并经 outer species 验证，未使用模型生长、MEMOTE 或预期产物结果选择 profile；
- [ ] profile 选择具有 taxonomy、细胞结构、工具分布和标签覆盖的适用域/OOD 证据，并分别保留来源 profile 与目标应用状态；
- [ ] borderline/out-of-domain 物种已执行预注册 fallback，降级为 `provisional_ood_transfer` 或 `not_estimable + deferred`，且目标概率状态按规则降级；
- [ ] calibration release 已版本化，更新触发器已参数化，并能重放历史训练与留出物种；
- [ ] 每条证据只有 candidate generation、threshold training、override/curation 或 held-out validation 中的一个角色；
- [ ] 旧 HX308 v0.2 的 `0.65/0.80` 和经验权重没有被冒充为通用校准概率；
- [ ] externally validated 阈值具有独立正负标签、完整流程 nested 外部验证和置信区间；只有概率输出才声明 Brier/ECE；
- [ ] HX308 最终裁决和表型未参与阈值、权重或组装超参数选择；
- [ ] 若解脂耶氏酵母用作外部验证，其模型祖先、标签和表型未进入方法开发或 OOD selector；
- [ ] \(k^{\min}\)、\(\tau\)、\(\kappa\)、权重、来源去相关、硬约束、profile selector 和 override 的敏感性/消融已报告；
- [ ] hard-constraint-off 仅在隔离 benchmark 副本运行，未进入 release candidate；
- [ ] 无外部校准时采用规则型布尔准入和 Pareto/分层组装，没有伪精确 \(\lambda\)；
- [ ] 模板能力按 subsystem 和 attribute 学习或明确标记未校准；
- [ ] 产物—通路映射覆盖目标路线的前体、辅因子、能量、区室和运输；
- [ ] GPR 使用目标物种 gene ID，Boolean 逻辑经语义验证；
- [ ] 代谢物身份、反应计量、方向、区室和运输分别裁决；
- [ ] 单一自动工具或单一模板没有独立激活反应；
- [ ] gap filling 受候选池、化学、区室、能量和正负表型约束；
- [ ] 没有简单删除所有 blocked reactions；
- [ ] 高可信阴性条件不能产生假阳性；
- [ ] 近最优替代网络和不确定性已报告；
- [ ] MEMOTE 与生物预测指标分层报告；
- [ ] 两个正式模型层的成员关系和不变量通过；
- [ ] `13C`-MFA 未被列为 Stage 1 必需或验收数据；
- [ ] HX308 旧人工流程未被追溯性冒充为新算法结果；
- [ ] 所有失败、无命中、未运行和冲突状态可见；
- [ ] 发布包足以被后续 skill 和 ecGSMM 无歧义调用。

## 16. 主要方法学依据与对照

- MEMOTE：标准化形式质量测试，不能替代物种特异生物学验证。[Lieven et al., 2020](https://doi.org/10.1038/s41587-020-0446-y)
- RAVEN：多参考和半自动重建先例。[Agren et al., 2013](https://doi.org/10.1371/journal.pcbi.1002980)
- CoReCo：系统发育和概率化酶存在性先例。[Pitkänen et al., 2014](https://doi.org/10.1371/journal.pcbi.1003465)
- likelihood-based gap filling：基因概率和证据加权补全先例。[Benedict et al., 2014](https://doi.org/10.1371/journal.pcbi.1003882)
- AuReMe：多来源、可追溯重建流程先例。[Aite et al., 2018](https://doi.org/10.1371/journal.pcbi.1006146)
- ReCodLiver：按研究功能范围人工选择脂质模板的先例。[Moutinho et al., 2020](https://doi.org/10.3389/fmolb.2020.591406)
- Architect：自动酶注释和模型重建评价先例。[Nursimulu et al., 2022](https://doi.org/10.1371/journal.pcbi.1010452)
- CarveFungi：真菌区室化、功能与定位评分和 MILP 重建先例。[Castillo et al., 2023](https://doi.org/10.1101/2023.08.23.554328)
- CHESHIRE：反应恢复与外部表型双重评价先例。[Chen et al., 2023](https://doi.org/10.1038/s41467-023-38110-7)
- pan-Draft：跨基因组反应频率和加权补全先例。[De Bernardini et al., 2024](https://doi.org/10.1186/s13059-024-03425-1)
- Thauera 多模板模型：模板专属同源阈值和多条件验证先例。[PLOS Computational Biology, 2025](https://doi.org/10.1371/journal.pcbi.1012736)
- GEMsembler：多工具共识、通路置信度和 GPR 组合先例。[Matveishina et al., 2025](https://doi.org/10.1128/msystems.00574-25)
- OMEGGA/KBase：多培养基、证据权重、受限候选池和 ATP 安全 gap filling 先例。[KBase application](https://kbase.us/applist/apps/ModelSEEDReconstruction/gapfill_metabolic_models/release)
- AlphaGEM：结构比对、蛋白语言模型和深度学习功能挖掘先例。[Han et al., 2026](https://doi.org/10.1038/s41467-026-75549-w)
- Lichtheimia GEM：多真菌模板和顺序式人工校订先例。[Dimitriew et al., 2026](https://doi.org/10.1093/femsml/uqag025)
- MultiFac：正负表型和多目标/Pareto gap filling 先例。[2026 preprint](https://arxiv.org/abs/2604.25233)
- Nested validation：超参数选择与误差估计必须分层，避免把同一交叉验证同时用于选择和性能声明。[Varma and Simon, 2006](https://doi.org/10.1186/1471-2105-7-91)
- Probability calibration：分类正确率/operating threshold 与概率校准是不同评价问题。[Guo et al., 2017](https://proceedings.mlr.press/v70/guo17a.html)
- Dataset shift：分布漂移会削弱概率与不确定性解释，因此 profile 必须声明适用域并在 OOD 时降级。[Ovadia et al., 2019](https://proceedings.neurips.cc/paper_files/paper/2019/hash/8558cb408c1d76621371888657d2eb1d-Abstract.html)

这些工作说明单个技术模块多数已有先例。本协议的贡献必须通过“能力学习、来源去相关、跨层传播、联合安全组装和严格外部验证”的整体性能证明，而不能通过重新命名已有步骤获得。
