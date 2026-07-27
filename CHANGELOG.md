# Changelog

本项目的重要变更记录在此文件中，格式参考 Keep a Changelog，版本号遵循语义化版本原则。

## [Unreleased]

### Added

- 增加 iHX308 `v0.5new-phenotype-gated` 保守单糖摄取模型：将项目所有者报告的木糖/核糖定性不生长表型与已有葡萄糖阳性培养证据写入版本化门禁，构建时完整枚举 7 种单糖的 13 条入胞路径并在遗漏替代路径时失败；对木糖、核糖及其他缺乏阳性或底物特异性 GPR 证据的糖关闭 11 条转运反应的入胞方向，可逆反应保留外排方向，未知果糖/半乳糖/甘露糖明确标记为待阳性证据而非实验阴性。新模型不删反应/代谢物/基因，不改化学计量、GPR 或目标函数，不增加 swap 约束；木糖和核糖的宽松 FBA 假阳性均降为零，葡萄糖阳性与默认目标通量保持，17/17 任务通过，MEMOTE 0.17.0 为 0.914186386518。
- 增加 iHX308 `v0.4new-hondaea-evidence` 近缘参考蛋白组证据层：冻结 *Hondaea fermentalgiana* FCC1311 的 UniProt proteome UP000241890（release 2026_02、TaxID 2315210、WGS BEYU01）及来源/许可/校验和，对 HX-308 9,326 条蛋白执行双向 DIAMOND 和正反两个方向的 0.95 near-best 歧义门禁；1,648 个模型基因中 1,565 个获得无歧义 RBH、42 个为全长完全相同序列。FCC1311 UniProt/ORF 仅写入明确的 homolog-only 命名空间，不冒充 HX-308 自身 accession；输出模型完整保留 v0.3new 的 3,016 反应、2,576 代谢物、1,648 基因、2,117 个 GPR 反应及全部化学计量、bounds、GPR、目标函数，不增加 swap 约束。模型与单次 MEMOTE 0.17.0 快照通过 SHA-256 强制绑定，总分仍为 0.913827205791，证实标准基因 accession 分数不会被近缘物种编号虚假抬高。
- 增加 iHX308 `v0.3new` 单调证据增强流程：冻结 `v0.2-balance-repaired` 的 3,015 条核心反应及其化学计量、bounds、GPR 和目标函数，只允许追加；对旧 F00 候选重新执行化学、定位、GPR 语义和通路连接人工门禁，纳入经修正 GPR 的 RHEA:15841，并将仍有基因模型或定位冲突的 RHEA:15613/RHEA:16637 仅保留在零封证据复核视图；代谢物交叉引用只在唯一公共标识、相同区室、相同分子式和电荷同时成立时传播，反应交叉引用不从标识符单独自动传播；不添加 swap 约束。
- 增加 iHX308 `v0.2-balance-repaired` 可复现修复：保留原有 3,015 条反应且不加入 swap 约束，对 6 条正式不平衡反应分别执行 KEGG 泛化聚合物归一、显式非酶空气氧化、权威分子式修正和 T66 脂质组合池精确加权组成传播；平均脂质使用可审计的 125 分子有理数组合池单位，并同步归一相关反应与 bounds 以保持物理通量容量不变；另将遗留的 `tag[c]/tag[e]` 无公式占位符统一映射到模型已有的精确 TAG 组合池公式，使 MEMOTE 质量与电荷失败均归零，最后以冻结 v0.2、相同 17 项任务和同版 MEMOTE 做配对比较。
- 增加 iHX308 v0.2 公开发布子集：公开标准 benchmark、31 培养基面板、聚合结果、固定 CPU 环境、引用和双许可边界；以 SHA-256 绑定完整私有 canonical 模型，但不上传 SBML/JSON/MAT、逐实体 crosswalk、逐基因/GPR/反应决定配置、受限定位输出、序列、许可证或本地路径。因 iVS1191/iCS1079 的 CC BY-NC-ND 记录不允许再分发改编内容，v0.1 旧模型载荷、详细逐实体报告及依赖这些私有工件的测试从当前公开树移除；既有远端历史仍需单独获批后重写清理。
- 将提交门禁改为 `routine`/`major` 风险分级：小型非实质文字修正通过自动范围检查，影响代码、模型、数据、结论、协议、治理或发布的提交继续执行独立子智能体审查，所有分支合并前仍须累计验收。
- 移除仓库自定义 10 MiB 拒绝门禁与 SBML 强制 Git LFS 规则；模型精度和证据分辨率不因文件大小降低，是否公开由许可、敏感性、可重建性和托管平台实际限制决定。
- 增加与 `main` 分支保护同名的 GitHub Actions 检查，验证 PR/push 提交的 Conventional Commit 字段、独立审查 tree/message 绑定、diff hygiene、敏感路径、大文件和 Git LFS pointer，避免缺失状态检查永久阻塞受审查 PR。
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
- 两个超过 10 MiB 的全面 SBML 发布文件使用 Git LFS 保存；manifest 的哈希与字节数仍绑定检出的完整 SBML，而不是 LFS pointer。
- 增加 Stage 1.1 反应化学修复流程：冻结 Rhea 141 同步 ChEBI 与 MNXref 4.5，逐条裁决全部 1,058 个零封反应，首批确定性修复 5 条并识别 1 条标准化重复；独立 MNXref 精确标识符审计另确认 25 条无方向方程吻合、66 条方程冲突，并对全部反应保留可追溯状态。full GENRE 保留全部证据，simulation-ready 独立为 2,988 条已接纳反应，未通过方向/GPR/能量门禁的候选不再作为正式 MEMOTE 输入。新 simulation-ready SBML 的 round-trip 和 10 项已配置任务通过，MEMOTE 0.17.0 从 0.708706 提升至 0.895874，stoichiometric-consistency 与 charge-balance 转为通过。
