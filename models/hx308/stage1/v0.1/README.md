# iHX308 v0.1 Stage 1.1 模型包

本目录把同一知识底模的两个用途明确分开，避免再把未验收候选反应当成正式 FBA/MEMOTE 网络。

## 两个模型

| 文件 | 用途 | 规模 |
| --- | --- | --- |
| `models/iHX308-GENRE-v0.1-full.xml` / `.json` | 全面 GENRE 知识库；保留 1,058 条 repair-disabled 候选及全部证据 | 4,046 reactions、3,646 metabolites、1,650 genes |
| `models/iHX308-GEM-v0.1-simulation-ready.xml` / `.json` | 正式 FBA、MEMOTE 和后续 ecGEM 的当前输入；排除全部 1,058 条未验收反应 | 2,988 reactions、2,553 metabolites、1,650 genes |

完整 GENRE 不是可以直接用于定量预测的“更大 GEM”。simulation-ready GEM 也不是最终发布版：7 项自定义任务尚未配置，仍有 7 条活跃反应未通过 MEMOTE mass-balance，HX-308 实测 biomass 组成仍缺失。

## 完整参数与数据表

两个模型分别提供以下表格，其中 `ROLE` 为 `full_genre` 或 `simulation_ready`：

- `tables/ROLE_model_parameters.tsv`：模型 ID、规模、区室、GPR、方向/边界/零封统计、目标反应、公式/电荷和注释覆盖等完整汇总参数。
- `tables/ROLE_reactions.tsv`：逐反应名称、反应式、上下界、目标系数、可逆性、boundary、正式 GPR、基因、完整化学计量和注释。
- `tables/ROLE_metabolites.tsv`：逐代谢物名称、区室、公式、电荷、参与反应及注释。
- `tables/ROLE_genes.tsv`：逐基因名称、关联反应及注释。
- `tables/reaction_chemistry_decisions.tsv`：1,058 条反应的唯一裁决、证据与未解决原因。
- `tables/mnxref_repair_candidates.tsv`：MNXref 4.5 精确标识符/无方向方程交叉核对。
- `tables/metabolic_tasks.tsv`：17 项模型任务结果。
- `tables/memote_scorecard.tsv`：MEMOTE 逐测试得分。
- `tables/chemistry_resource_manifest.tsv`：Rhea、同步 ChEBI、MNXref 等资源的版本、URL、许可证、访问日期和 SHA-256。
- `qa/`：修复、SBML/FBC round-trip、MNXref、任务和 MEMOTE 的机器可读摘要。
- `manifest.json`：全部发布载荷的路径、生成来源、字节数和 SHA-256。

## 从仓库输入重建

在仓库根目录运行，Python 环境使用 `.venv/modeling`：

```bash
PYTHONPATH=src .venv/modeling/bin/python scripts/fetch_hx308_chemistry_repair_resources.py
PYTHONPATH=src .venv/modeling/bin/python scripts/repair_hx308_stage1_chemistry.py
PYTHONPATH=src .venv/modeling/bin/python scripts/audit_hx308_mnxref_repair_candidates.py
```

重新运行 SBML、任务和 MEMOTE QA：

```bash
MODEL=data/processed/hx308/model/stage1_chemistry_repair/iHX308-GEM-v0.1-chemistry-repair-simulation-ready.xml
PYTHONPATH=src .venv/modeling/bin/python scripts/audit_stage1_sbml.py \
  --model "$MODEL" \
  --output reports/hx308-stage1-chemistry-repair/simulation_ready_sbml_roundtrip.json
PYTHONPATH=src .venv/modeling/bin/python scripts/run_stage1_metabolic_tasks.py \
  --model "$MODEL" --model-scope iHX308-GEM-v0.1 \
  --output reports/hx308-stage1-chemistry-repair/metabolic_tasks.tsv \
  --summary reports/hx308-stage1-chemistry-repair/metabolic_tasks_summary.json
PYTHONPATH=src .venv/modeling/bin/python scripts/run_stage1_memote.py \
  --model "$MODEL" \
  --output-directory reports/hx308-stage1-chemistry-repair/memote
```

任务 runner 在存在 `NOT_CONFIGURED` 时按设计返回非零退出码；应根据 summary 的 `10 PASS / 0 FAIL / 7 NOT_CONFIGURED` 判断当前门禁为 `INCOMPLETE`，不能把它误报成任务失败或全部通过。

最后重新冻结本目录并导出所有模型参数：

```bash
PYTHONPATH=src .venv/modeling/bin/python scripts/publish_hx308_stage11_v01.py
```

发布脚本会先验证 1,058 行裁决完整性、两个 SBML 的绑定哈希、SBML/FBC QA、任务统计、MEMOTE 模型哈希及 MNXref 不提供方向的约束，再原子复制载荷、导出逐反应/代谢物/基因参数并重写 `manifest.json`。

## 当前验证结果

- 确定性化学修复：5 条；标准化后重复：1 条；仍在 full GENRE repair queue：1,052 条。
- MNXref 精确无方向方程匹配：25 条；这些是后续化学审校候选，不自动恢复 bounds。
- SBML/FBC round-trip：两个模型均 PASS，0 libSBML errors，0 GPR changes。
- 代谢任务：10 PASS、0 FAIL、7 NOT_CONFIGURED。
- MEMOTE 0.17.0：0.895874；stoichiometric consistency 和 charge balance 通过。

详细方法与接受门禁见 `docs/protocols/stage1-chemistry-repair.md`。
