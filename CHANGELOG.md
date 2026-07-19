# Changelog

本项目的重要变更记录在此文件中，格式参考 Keep a Changelog，版本号遵循语义化版本原则。

## [Unreleased]

### Added

- 完成 iHX308 v0.3 野生型 48 h 二代转录组与代谢组保守整合：在仓库外隔离安装并锁定 FastQC 0.12.1、MultiQC 1.35 和 Salmon 2.3.4，复核 4/4 FASTQ SHA-256，以保留全部 9,326 个 CDS ID 的全基因组 decoy-aware 索引完成两份 IU 双端样品定量。真实原始片段映射率为 43.10%/46.03%，log1p(TPM) 平行样品相关性为 0.9971；碱基质量、接头、GC 和 N 含量通过，约 60.5%–61.4% 重复率及低于 50% 的 decoy-aware 映射率作为显式 QC 注意项保留，不执行单条件差异表达。1,648/1,648 个模型基因和 2,116/2,116 个 GPR 反应均有完整定量，PUFA 系统 A1117/A1592/A1593/A4585 在两份样品均得到表达支持；AND=min/OR=max 仅形成受限派生证据表，不关闭低表达反应、不修改 GPR/bounds、不冒充酶活或通量。代谢组仅使用 owner-confirmed A1–A3，给既有硬脂四烯酸与 n-3 DPA 化学实体补入经 MetaNetX 4.5 独立复核的 C16300/C16513 KEGG 身份，simulation-ready 精确组学身份覆盖由 200/425 增至 202/425；不新增代谢物、反应、区室或 gap filling。三层 v0.3 SBML/JSON/MAT 保持 v0.2 的 4,073/3,015/15 反应集合，full 与 simulation-ready 的 17/17 必需任务和能量环继续通过（high-confidence 仍按既定能力边界标记为未配置），最终 simulation-ready MEMOTE 0.17.0 为 `0.913687992485`，不低于 v0.2 的 `0.913686685419`。后续三代全长转录组作为独立基因结构修正输入，以当前二代/代谢组冻结为父证据层，不覆盖原始输入或本次定量。
- 冻结 v0.3 组学迭代的 v0.2 同口径 comparator：以野生型 48 h A-only 代谢组中 425 个不重复 KEGG compound 候选执行精确身份覆盖审计，simulation-ready/full 均命中 200 个（47.1%），其中最佳 level-1 为 184/298、level-2 为 16/126；完整逐化合物映射作为受限派生数据留在 `data/processed/`，Git 只保存聚合指标、模型/输入哈希和重建代码。将 simulation-ready MEMOTE `0.913686685419`、17/17 必需任务、能量循环 `PASS` 和 200 个精确身份命中冻结为 v0.3 最低非退化门槛；未匹配观测不授权自动 gap filling，相对峰强度不产生方向、浓度、通量、区室或热力学约束。RNA 表达一致性在标准计数与文库 QC 完成后再加入同一 benchmark。
- 启动 `loop/07-hx308-v03-phenotype-omics` 的 48 h 野生型组学输入冻结：登记并锁定两个双端短读长转录组平行样品及 HX308 二代参考基因组/GFF/CDS/蛋白版本，在可重建审计器内逐文件校验 4/4 FASTQ 的供应方 MD5 sidecar 和独立 SHA-256；按项目所有者定义及供应方分组精确核对，仅保留代谢组 A1–A3，显式排除改造菌 B1–B3/C1–C3。新增样本/文件/范围清单、A-only 相对强度与 KEGG 候选证据派生表及数据质量门禁；“平行样品”不擅自归类为生物学或技术重复，供应方 `qc=no`、固定 1000 强度下限、KEGG 覆盖有限和无绝对定量/内标定义均保持为显式限制，禁止把相对峰强度转换成方向、浓度、通量或热力学约束。本检查点不改变 v0.2 模型、bounds、benchmark 或发布工件。
- 登记 `HX308_fermentation_v1` 发酵培养基：按项目所有者 2026-07-19 提供的每升配方覆盖 `Na2SO4`、`MgSO4·7H2O`、`(NH4)2SO4`、`KCl`、`K2SO4`、`CaCl2`、谷氨酸钠、葡萄糖、`KH2PO4` 和酵母提取物，明确不含 `NaCl`；其余维生素、微量元素母液和配制规则继承 `HX308_seed_v2`，并保留水合形式与复杂成分的不确定性。本次只完成 v0.3 数据登记，不改变 v0.2 默认培养基或模拟边界。
- 完成 `loop/04-hx308-v02-evidence-evolution` 相对 `main` 的分支级累计验收：14/14 major 提交均有不同独立审查者的有效 tree/message 绑定；298 项测试、三层 SBML、17/17 Full/simulation-ready 任务、109 个 manifest 哈希、授权定位边界、外部载荷与敏感信息检查全部通过。验收结论绑定 `d9d8290ecf39cdb188cc2a05456df7cb80cff379` 和内容 tree `bfc254c304494db5d392335bcb3a09cb3e99589c`，项目所有者明确允许本地 `main` 合并。当前 origin 为 PUBLIC，本轮不推送、不创建 PR，公开发布仍须单独审查和授权。
- 在不删除任何反应、代谢物或基因，也不改变反应化学、bounds 或 GPR 的前提下完成 iHX308 v0.2 注释质量优化：仅传播 MetaNetX 4.5 精确身份、PubChem PUG REST 精确 InChIKey→CID、既有 EC→BRENDA、Rhea 141→Reactome 反应交叉引用，并在 PBOX 增补后重新执行 SBO 角色分类。第二轮继续以唯一 InChIKey→MNXM 和现有公共 xref 中所有可解析映射一致时的反向 MNXref 身份补全覆盖率，机械规范化旧 EC、KEGG glycan 等命名空间时逐字保留原值；歧义和冲突均拒绝覆盖。现有 12,798 行逐实体审计账本证明零删除、零状态漂移和零注释字符串信息损失；Rhea→Reactome 只表示反应交叉引用，不声明 HX308 通路成员资格。哈希绑定的 MEMOTE 0.17.0 得分现为 Full `0.725039284066`、simulation-ready `0.913686685419`、high-confidence `0.509769353964`；simulation-ready 比同版本 iVS1191 的 `0.901243475014` 高 `0.012443210405`，同时保持 17/17 任务、能量安全、SBML round-trip 与 `RELEASE_READY`。
- 完成 iHX308 v0.2 三层模型与发布 QA：Full GENRE 为 4,073 reactions/3,659 metabolites，simulation-ready GEM 为 3,015 reactions/2,576 metabolites，严格 high-confidence 子集为 15 reactions。以显式决定激活 27 条质量/电荷守恒的过氧化物酶体 C16 β-氧化反应，并复用 3 条已有完全相同化学；每条新反应均有正式 score/status 账本（coverage `0.65`、C 级终分 `0.475–0.5125`、reviewer/date/authority），未满足的严格 orphan 门槛被显式记录，所有未经验证的 transporter/enzyme GPR 均删除并保持 `applicable/incomplete`。Candidate 证据等级不因激活静默升级，此类拓扑补全不进入 high-confidence/ecGEM 解释。Full 与 simulation-ready 均通过 17/17 项隔离代谢任务、无底物能量循环、SBML round-trip、三层不变量和活跃普通反应平衡门禁；simulation-ready 以 42-exchange `HX308_seed_v2` 默认培养基可直接得到正 biomass objective。canonical SBML 记录 v0.2 技术构建状态并将发布真值交给 manifest。注释优化前的初始冻结 MEMOTE 0.17.0 得分为 `0.898331606342`，严格高于冻结 v0.1 的 `0.895874303868`；新增机器可读 v0.1/v0.2 release comparison，不把不同培养基下的 objective 差异冒充生物学产率改善。
- 将代谢任务运行器升级为向后兼容的 schema v2.1：新增 `required_reaction_ids`、`required_reverse_reaction_ids`、`forbidden_reaction_ids`、`forbidden_uptake_ids`、`net_product_ids` 和严格 JSON `carbon_recovery_rule`，每个 target 在隔离模型上下文中独立求解，所有 task-only demand/约束自动回滚。结果逐 target 记录正向/反向 required flux、forbidden flux、禁止摄取、净产物与碳回收；碳规则未知字段、矛盾集合、非 exchange 摄取或非最优求解均为 `ERROR`，不能伪装成零通量通过。冻结 v0.1 任务向后兼容回归保持 10 `PASS`、7 `NOT_CONFIGURED`、0 `FAIL/ERROR`。
- 增加 iHX308 v0.2 重点网络裁决层：撤回把 1,122 aa、无跨膜螺旋的 E3 连接酶 listerin `A8249` 误作 Δ9 去饱和酶的旧 GPR，以近缘株功能验证 T66Des9 的 85.6% 全长同源和 ER 多跨膜拓扑支持 `A7740` 的 C16 Δ9 候选，同时禁止外推至 C18 Δ9/ω6；将 `AUR0732` 反向为 PSS2 合成并仅保留 ER 多跨膜 PSS 候选 `A6271`。两项纠正均因正式评分和定位冲突门禁未完成而保持零边界候选。另以近缘株、独立产油酵母和既有 HX308 PUFA 过氧化物酶体化学为来源，构建 30 条质量/电荷守恒的 C16→乙酰辅酶 A 完整 β-氧化化学设计；未解析的运输蛋白不虚构 GPR。非空候选 GPR 不自动通过门禁，整套新反应保持 `Candidate + inactive_retained + 0,0 bounds`，等待正式 gene/reaction score、底物范围、orphan 规则和网络安全裁决；C18 Δ9 同样保持零边界候选。
- 移除仓库自定义的 10 MiB 单文件拒绝门禁与 SBML 强制 Git LFS 规则；模型、证据和序列按科学所需分辨率保存，文件大小不得驱动反应、注释或证据删减。大型载荷是否入库继续由来源许可、敏感性、可重建性和托管平台实际硬限制决定，完整 canonical SBML 仍须以哈希和 round-trip 验证。
- 重建 iHX308 v0.2 原子化证据、评分、深挖队列与三轴状态冻结包：对 11,187 个无歧义 gene–reaction pairs 和全部 4,046 条 v0.1 Full 反应分别计算基因支持与反应存在证据，另保留 3,715 条无法唯一落到区室化反应的 cluster-level 基因记录；将 512 条 modeling constructs 从生物学评分中隔离并对失败门禁零封。上下文轴现使用完成的 DeepLoc/TargetP/SignalP 基线、DeepLoc Accurate/TargetP Long 复核与既有 WoLF PSORT/TMbed，多标签区室按集合与反应区室匹配，预测冲突形成可追溯 penalty 但不自动激活或拒绝反应。96,312 条原子索引无损分层连接精确来源记录与反应特异 adjudication，明确 expected target、比较规则、parent atom 和 conflict-only penalty；完整工件以字节数和 SHA-256 校验。完成但无命中为 `completed + no_hit`，未运行为 `not_run_out_of_scope + not_applicable`，二者均不进入覆盖率或形成阴性分数。方向、区室、运输和网络安全未完成前硬门禁保持 `pending`。当前结果明确为非激活的 `PASS_WITH_DECLARED_EVIDENCE_GAPS`，并通过 schema、外键、枚举、manifest 和干净目录逐字节重建门禁。
- 冻结 iHX308 v0.2 脂质/萜类蓝图与参考化学 crosswalk：区分 n-3/n-6 DPA、C16/C18 Δ9 去饱和、显式/泛化脂类和完整肉碱入口；对 13 个质检合格参考模型逐实体执行结构优先、区室安全映射，将位置异构、generic pool、区室未决和重复候选分别记账并禁止进入 exact reaction signature，所有表均由 schema、主键、枚举、逐来源对账和 manifest 哈希约束。
- 完成 iHX308 v0.2 全蛋白现代定位重建：在仓库外校验并隔离安装用户授权的 DeepLoc 2.1、TargetP 2.0 和 SignalP 6.0i Fast，各自绑定可复用环境并复用默认 CUDA/PyTorch，不重复下载 CUDA。对 9,326 条冻结蛋白完成 DeepLoc Fast、TargetP Non-plant 与 SignalP Fast/Eukarya 基线，对固定 6,091 条复核集完成 DeepLoc Accurate 与 TargetP Long；DeepLoc 按 1,022/4,000 aa 规则保留 middle-truncation 原长、输入长和双端片段。最终共识同时保留现代工具全部概率、标签、sorting signal/切割位点、WoLF PSORT/TMbed 与 5,433 条最终冲突；DeepLoc/TMbed 的 297 条双向 TM 不一致均由 LOC010 对称绑定。SignalP slow_sequential 因模型未提供仅作为复核分支缺口，Fast 基线不再标为未授权。受限程序、权重、许可证文本和持有人信息均未进入 Git，HX308 序列未上传外部服务。
- 冻结 iHX308 v0.2 分层参考模型库：登记并物化 15 个精确版本模型，额外锁定 5 个代码/数据/支持资源的 release、commit、DOI、许可证、SHA-256 和适用/禁迁移范围；下载与 ZIP 解压实施字节上限、路径和重复成员防护。逐模型执行 SBML/COBRA JSON 导入、质量/电荷、GPR、区室、标识符、目标模块和光合排除质检；对 3 个光合来源按文本命中与冻结的叶绿体/类囊体区室并集生成 2,634 条实体级排除。13 个模型可进入逐实体筛选，`iRhto1120C/N` 按同一相关 source family 记录，AlphaGEM 已取得可审计工件但仅作 candidate-only，旧式 `iCY1170_DHA` 因结构错误无法无损导入而保持格式阻塞。
- 增加 iHX308 v0.2 Step 0/1 可重现基线构建器：逐项校验 v0.1 tag、manifest 工件、9,326 蛋白输入、Full/simulation-ready 集合差、1,058/1,052 裁决和 10/7 任务状态；将冻结 MEMOTE 的质量错误、blocked、计量循环和能量循环逐反应证据固化为 4,046 行反应基线及 P0–P4 队列，并显式记录 v0.1 high-confidence 为 `not_applicable`。
- 增加 v0.2 gene/reaction 证据评分权重、运行/观察状态 crosswalk 和脂质/PUFA/甾醇/萜类/β-氧化优先级配置，所有权重、去相关和枚举规则均进入版本控制而非脚本暗藏。
- 增加 iHX308 v0.2 证据进化与网络补全正式执行协议，冻结 v0.1 工程基线、最新稳定参考模型策略、蛋白/脂质输入触发器、证据可用性与相关性、GPR 聚合、化学/模拟双轴状态、三模型集合不变量，以及相对 v0.1 的逐任务改进门禁。
- 将提交门禁改为 `routine`/`major` 风险分级：只有严格白名单内、规模受限、普通文件且非 Git LFS 的非实质小修通过自动检查后可直接提交；模型、数据、代码、科学结论、协议、治理、发布和其他重大变更继续执行独立子智能体 tree/message 绑定审查；政策生效后的提交强制声明 scope，所有分支仍保留合并前独立累计验收。
- 增加与 `main` 分支保护同名的 GitHub Actions 检查，验证 PR/push 提交的 Conventional Commit 字段、独立审查 tree/message 绑定、diff hygiene、敏感路径和可选 Git LFS pointer 完整性，避免缺失状态检查永久阻塞受审查 PR。
- 将 Stage 1.1 的 full GENRE 与 simulation-ready GEM 及 JSON、逐反应/代谢物/基因完整参数、1,058 行反应裁决、MNXref/任务/MEMOTE 表格、QA 摘要和可复现步骤统一冻结到 `models/hx308/stage1/v0.1/`，并生成逐文件 SHA-256 manifest；旧 Stage 1.0 根目录模型保留为历史快照。
- 初始化 GSMM 研究与代码项目目录。
- 增加分支、提交、自动审查、最终合并决策、私有发布和公开发布门禁。
- 增加本地 Git 钩子与分支/提交辅助脚本。
- 将逐提交门禁调整为独立子智能体审查，并把最终分支合并决定保留给项目所有者。
- 增加 HX-308 酶约束 GSMM 的证据综述、分层建模架构、组学用途矩阵和数据接收模板。
- 增加 HX-308 ecGEM 三报告研究集、可追溯文献库存、检索记录及可重建的离线 HTML 报告。
- 增加 `eciCY1170_DHA` 论文、官方补充材料及 HX-308 可超越创新点的批判性对标分析。
- 归档并校验 GSMM、MEMOTE、GECKO 3、DLKcat 与 XomicsToModel 五篇核心方法正文及期刊附件，记录来源、许可、校验和与本地访问状态。
- 增加 HX-308 ecGSMM 可执行总计划、`13C`-MFA 主流程、同位素数据模板、阶段门禁、实验优先级和双方职责。
- 同步 HX-308 三报告及离线 HTML：已有 `13C` 在 ecGEM 前按独立实验/MID/tracer/条件登记角色，同一次 MFA 拟合的通量不再作为伪独立留出。
- 归档 HX-308 手写种子培养基原图，增加可追溯的逐成分配方、转录置信度、待确认字段，以及 GPYS/SD 的阳性生长证据。
- 根据项目所有者确认补全种子培养基 B1/B6/B12、NaCl、谷氨酸钠和酵母提取物，统一生成 g/L 最终配方，并登记 GPYS、SD 和 YPD 的实验室配方。
- 将种子、GPYS、SD 和 YPD 四套培养基统一登记为 HX-308 阳性生长条件。
- 增加 HX-308 二代基因组输入的可重复审计工具、SHA-256 清单、组装/注释/翻译一致性报告和 `A6800` 异常处理决定。
- 规范化 HX-308 的 KO、EC、TCDB、GO 和 Pfam 注释证据，建立证据等级与可重建派生表。
- 下载并核验 `iCY1170_DHA` 官方 SBML，建立裂殖壶菌参考模型来源清单、结构审计和 Wiley 待补文件记录。
- 将现有 KO 映射到版本化 KEGG reaction、EC、module 和 pathway 快照，并启动全蛋白组 KOfam 补注释流程。
- 审计项目所有者新增的完整注释表，确认 9,326 个基因与 GFF 坐标完全一致，将双表 KO 合并为带来源和冲突状态的证据集。
- 增加 HX-308 反应、转运、区室和热力学方向补全策略，将旧版 CELLO/WoLF PSORT/TCDB 路线升级为多证据分级流程。
- 完成 9,326 蛋白的 KOfam、eggNOG、Swiss-Prot、InterPro、WoLF PSORT 和 TMbed 全量证据层，并建立 5,007-gene 全代谢候选宇宙。
- 将 supplier、KOfam 与 eggNOG 合并为 7,939 个 gene–KO pairs/5,473 genes 的完整候选表，重新连接 1,867 个 KEGG reactions，并保留 582 个 disjoint conflicts。
- 建立 471-GPR/202-gene 的高置信脚手架内核心、脂质逐反应人工裁决、四培养基/负对照任务和 MEMOTE 门禁；明确该核心不是完整 Stage 1。
- 启动三模型 3,487 反应簇与三模型外 981 个 KEGG 反应的全面化学/GPR 扩展；其中 482 个参考外反应已有 current ModelSEED 质量/电荷平衡化学，236 个有 Rhea chemistry 待代谢物 crosswalk。
- 为 HX-308 high-confidence scaffold-mapped core draft 增加可复现的 SBO、KO、同源、eggNOG、定位与保守反应交叉引用注释，记录全蛋白覆盖缺口并完成注释前后 SBML/MEMOTE 对比。
- 增加三参考模型外反应的保守化学补丁：对 ModelSEED 与 Rhea/ChEBI 候选执行去重、底物特异性、GPR、区室、质量/电荷和 ec-ready 门禁，并以原子目录发布独立 SBML 与完整拒绝台账。
- 增加符合常规 GSMM Stage 1 的三模型外高召回层：完整保留 981 个反应/759 个基因，纳入全部 482 个平衡 ModelSEED 候选及 48 个唯一 Rhea crosswalk，输出 517 反应 SBML patch 和带 confidence/review/simulation 状态的 reaction/metabolite/GPR ledger。
- 冻结 ProteInfer、DeepECtransformer、CLEAN、Mantis、PRIAM、EFICAz 与 gapseq 的主论文、官方代码、版本和许可；执行 DeepECtransformer 官方 Swiss-Prot-enzyme homology fallback，并提出 4-gene/3-reaction 的 confidence-2 外部 draft GPR 增量。
- 实际运行 OrthoFinder 3.1.5 的 HX-308/Aurli1 全蛋白组 rescue，将高召回模板层扩展至 1,657 genes/2,349 covered reaction clusters；新增 13 genes 和 2 clusters，并保持 114 条人工脂质 GPR 不变。
- 将 Nature Protocol 的高召回草图原则与现代多证据补全整合为三个交付文件、两个 SBML 内容状态：full/simulation-ready 是内容相同而用途/ID 不同的 4,046-reaction/3,634-metabolite aliases，高置信子集为独立的 2,191-reaction/576-gene 状态；全面层有 1,650 formal genes/2,126 GPR reactions，正式加候选证据层保留 1,944 genes。2,988 reactions 标记 simulation-active、2,750 有非零默认 bounds、1,296 默认零封（1,058 repair-disabled + 238 active-flag/closed）。
- 将零封/待修复反应的 825 条 provisional Boolean GPR 降级为候选基因，拆分 `proposed_gpr` 与 `final_gpr`，保证任何非空 `final_gpr` 都与 SBML 正式规则一致；Pfa/PKS 粒度冲突不再用错误 OR 表达，活跃人工 Pfa 反应继续使用 `A1592 and A1593 and A1117`。
- 增加 1,650-gene 正式酶目录，其中 1,021 genes 暂可进入酶约束参数化、629 genes 因 gene-model/MW/complex/localization 问题暂缓；“进入 GSMM”、“候选证据保留”和“enzyme-constraint-ready”使用独立门禁。
- 完成 297 个 TCDB candidate 与 incomplete-complex 的可执行分诊：107 个已在活跃正式 GPR，保留 47 个本地 TranSyT 优先候选、47 个复合体/可溶 ATPase 复核候选和 13 条 incomplete-complex records，不从 family-level 命中自动虚构底物反应或复合体布尔逻辑。
- 将常用 `HX308_seed_v2` 种子培养基设为当前 DHA/EPA 可达性默认条件；全面 simulation-ready 草图的 17 项任务为 10 PASS/0 FAIL/7 NOT_CONFIGURED，并完成绑定模型 SHA-256 `8f240c16…64f6` 的 MEMOTE 0.17.0 全量运行（总分 0.708706、80 passed/126 failed/12 skipped）；总门禁因逐项失败和 biomass、TAG/DPA、代表性脂肪酸及两区室 β-氧化等未配置任务保持 INCOMPLETE。
- 增加可复现的 Stage 1 草图发布脚本，将 simulation-ready、full reconstruction、high-confidence subset 和 JSON 互操作格式冻结到 `models/hx308/stage1/`，并以 manifest 明确标记为未发布验收草图。
- 两个全面 SBML 发布文件以完整文件保存；manifest 的哈希与字节数绑定确切 SBML 载荷。
- 增加 Stage 1.1 反应化学修复流程：冻结 Rhea 141 同步 ChEBI 与 MNXref 4.5，逐条裁决全部 1,058 个零封反应，首批确定性修复 5 条并识别 1 条标准化重复；独立 MNXref 精确标识符审计另确认 25 条无方向方程吻合、66 条方程冲突，并对全部反应保留可追溯状态。full GENRE 保留全部证据，simulation-ready 独立为 2,988 条已接纳反应，未通过方向/GPR/能量门禁的候选不再作为正式 MEMOTE 输入。新 simulation-ready SBML 的 round-trip 和 10 项已配置任务通过，MEMOTE 0.17.0 从 0.708706 提升至 0.895874，stoichiometric-consistency 与 charge-balance 转为通过。
