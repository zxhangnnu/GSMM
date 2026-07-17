# Configuration

保存可版本化的运行配置、参数定义和环境无关默认值。密钥、令牌、本机绝对路径和个人凭据不得放在此处。

- `hx308_media_recipes.tsv`：HX-308 培养基、用途和阳性生长证据摘要。
- `hx308_media_components.tsv`：手写种子培养基的逐成分转录、配液分组、置信度和待确认状态。
- `hx308_media_final_composition.tsv`：种子、GPYS、SD 和 YPD 的最终每升质量配方及模型映射状态。
- `hx308_genome_inputs.tsv`：二代 genome/GFF/CDS/protein/功能注释输入的文件角色、SHA-256、来源和审计状态。
- `hx308_v02_priority_rules.tsv`：v0.2 反应优先级的版本化 P1 模块规则；P0 由冻结的 v0.1 QA 事实覆盖。
- `hx308_v02_evidence_scoring_policy.tsv`：gene/reaction 两套证据组、权重、去相关规则、覆盖率和冲突惩罚上限。
- `hx308_v02_status_crosswalk.tsv`：原始运行状态到 canonical `source_run_status`/`observation_status` 的唯一映射。
