# Scripts

保存薄的命令行入口和项目维护脚本。可复用逻辑应位于 `src/gsmm/`，脚本应支持非交互运行并返回明确退出码。

- `audit_hx308_genome_inputs.py`：重建 GFF CDS、重译蛋白并生成 HX-308 二代输入清单、异常表和审计报告。
- `build_hx308_v02_baseline.py`：校验 v0.1 tag、manifest、蛋白输入和冻结 QA，生成 v0.2 Step 0/1 的逐反应基线、unresolved 对账和优先队列。
- `freeze_hx308_v02_references.py`：按固定版本下载或复用参考模型，执行格式、化学、GPR、区室、许可与光合实体排除审计，并生成绑定哈希的参考库报告。
- `build_hx308_v02_localization.py`：将全蛋白 WoLF PSORT/TMbed 已运行结果与 DeepLoc/TargetP/SignalP 未授权运行账本汇总为 v0.2 canonical 状态、保守共识、冲突和强制复核队列。
- `build_hx308_v02_network_curation.py`：冻结重点网络缺口的公开同源证据、错误 GPR 撤回、反应化学裁决和完整 C16 过氧化物酶体 β-氧化候选设计；未完成正式评分、定位或网络门禁的反应一律以零边界候选保留。
- `run_stage1_metabolic_tasks.py`：运行向后兼容的 task schema v2；逐 target 隔离求解，并把 required/forbidden reactions、forbidden uptake、net products 和 carbon recovery 作为真实求解约束而非说明文本。
- `build_hx308_ecgsmm.py`：从冻结的 iHX308 v0.2 simulation-ready 底模、蛋白 FASTA、酶约束 readiness、GECKO BRENDA 快照及可选的冻结 ML 共识构建可追溯的 provisional full ecModel。
- `validate_hx308_ecgsmm.py`：验证 ecModel 的 SBML round-trip、化学 crosswalk、拆分目标系数、同方向同工酶共享的底模 bounds、蛋白实体使用、蛋白池敏感性以及无限蛋白池极限是否恢复底模目标值。
- `validate_hx308_geckopy_compatibility.py`：用论文版 geckopy 读取 Protein group，并在关闭其额外原生蛋白伪交换后确认显式 `draw_prot_*` 语义与 canonical COBRA 解一致。
- `prepare_hx308_kcat_predictions.py`：仅对 provisional biochemical defaults 执行方向特异的序列/底物/产物适用域审计，生成 CatPred/TurNuP 外部输入，并以准备收据绑定底模、参数、FASTA、TurNuP 分子集合及三个输出哈希。
- `run_hx308_catpred_kcat.py`：在隔离 CatPred 环境中运行官方 10-checkpoint kcat ensemble，冻结 checkpoint、ESM2 依赖以及带输入/输出字节数和 SHA-256 的运行收据。
- `run_hx308_turnup_kcat.py`：在隔离 TurNuP 环境中运行完整适用输入，记录长序列截断、全部模型资产以及输入/输出字节数和 SHA-256。
- `build_hx308_kcat_ml_consensus.py`：按预先冻结的 log10 中位数/区间并集政策整合两模型结果，不覆盖 BRENDA 或运输参数；版本化 run manifest 绑定政策、准备收据、预测器收据、原始输出和共识输出。
- `translate_hx308_ecgsmm_task_bindings.py`：将冻结 v0.2 代谢任务映射为 ecModel 的方向 capacity arms，并对拓扑型脂肪酸降解任务使用显式微量摄取归一化。
- `run_hx308_ecgsmm_sensitivity.py`：并行构建全局和 ML-only kcat 端点，联合三档蛋白池运行目标函数及 17 项任务敏感性。
- `run_hx308_ecgsmm_energy_cycle.py`：关闭真实营养/产物边界，同时按 crosswalk 留开内部酶耦合伪边界，运行统一能量耗散循环门禁。
- `run_hx308_ecgsmm_independent_validation.py`：把未用于参数拟合的 HX-308 文献观察映射到预声明代谢任务，输出严格限定为定性通路能力的独立验证结果。
- `run_hx308_gene_essentiality_comparison.py`：并行运行底模、三档有限蛋白池和无限蛋白池的单基因删除；按各自野生型目标归一化，并强制底模与无限池必需基因集合一致，只有有限池新增项才可解释为酶资源条件必需。入口显式启用 GLPK presolve，并将总 worker 分配到五个并行场景以减少长尾等待。
