# Configuration

保存可版本化的运行配置、参数定义和环境无关默认值。密钥、令牌、本机绝对路径和个人凭据不得放在此处。

- `hx308_media_recipes.tsv`：HX-308 培养基、用途和阳性生长证据摘要。
- `hx308_media_components.tsv`：手写种子培养基的逐成分转录、配液分组、置信度和待确认状态。
- `hx308_media_final_composition.tsv`：种子、GPYS、SD 和 YPD 的最终每升质量配方及模型映射状态。
- `hx308_genome_inputs.tsv`：二代 genome/GFF/CDS/protein/功能注释输入的文件角色、SHA-256、来源和审计状态。
- `hx308_v02_priority_rules.tsv`：v0.2 反应优先级的版本化 P1 模块规则；P0 由冻结的 v0.1 QA 事实覆盖。
- `hx308_v02_evidence_scoring_policy.tsv`：gene/reaction 两套证据组、权重、去相关规则、覆盖率和冲突惩罚上限。
- `hx308_v02_status_crosswalk.tsv`：原始运行状态到 canonical `source_run_status`/`observation_status` 的唯一映射。
- `hx308_v02_reference_sources.tsv`：v0.2 分层参考模型的精确版本、来源、许可、哈希和迁移边界。
- `hx308_v02_reference_qa_policy.tsv`：每个参考模型允许到达的模型级 QA disposition。
- `hx308_v02_reference_compartment_exclusions.tsv`：光合参考模型中禁止迁移到异养 HX308 的模型局部区室 ID、源名称、解释角色和冻结排除计数。
- `hx308_v02_reference_module_patterns.tsv`：参考模型目标模块与光合反应文字筛选规则。
- `hx308_v02_reference_supporting_resources.tsv`：论文关联代码、数据、模型仓库和补充材料的冻结登记。
- `hx308_v02_localization_runs.tsv`：v0.2 定位工具版本、模式、授权、canonical 运行状态、输入限制和证据角色。
- `hx308_v02_localization_conflict_rules.tsv`：WoLF PSORT 区室与 TMbed 拓扑的版本化冲突/复核规则。
- `hx308_ecgsmm_v051.json`：v0.5.1 GPR-preserved ecGSMM 的三档蛋白池、kcat 默认值和 `retain_all_accepted_branches` 分支保留政策；旧配置未声明该字段时仍使用历史兼容行为以保证 v0.5 可重建。
