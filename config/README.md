# Configuration

保存可版本化的运行配置、参数定义和环境无关默认值。密钥、令牌、本机绝对路径和个人凭据不得放在此处。

- `hx308_media_recipes.tsv`：HX-308 培养基、用途和阳性生长证据摘要。
- `hx308_media_components.tsv`：手写种子培养基的逐成分转录、配液分组、置信度和待确认状态。
- `hx308_media_final_composition.tsv`：种子、GPYS、SD 和 YPD 的最终每升质量配方及模型映射状态。
- `hx308_common_media_panel.json`：31 种培养基及其有限 uptake-screen 假设。
- `hx308_v02_standard_benchmark.json` / `hx308_v02_task_bindings.tsv`：以 canonical model SHA-256 绑定的公开 benchmark 配置；运行冻结结果仍需合法本地模型副本。

逐基因/GPR、逐反应裁决、输入序列 manifest 和私有模型构建参数不进入公开树。
