# Stage 1 模型 QA / MEMOTE 门禁框架

## 当前结论

当前全面 simulation-ready 草图为 `models/hx308/stage1/iHX308-GEM-v0.1.xml`，SHA-256 `8f240c168da51c3a7e6c313b8544f57e4c6f6f3bb695835695db0c37d9564f6e`。它包含 4,046 reactions、3,634 metabolites、1,650 个活跃正式 GPR genes 和 2,126 个正式 GPR reactions；正式加候选证据层合计保留 1,944 genes。2,988 个反应带 simulation-active 标记，2,750 有非零默认 bounds，1,296 默认零封（1,058 repair-disabled + 238 active-flag/closed）。full-reconstruction SBML 是用途/ID 不同但内容相同的 alias，不是第三个独立内容状态。

最终 SBML Level 3 FBC 往返为 `PASS`。MEMOTE 0.17.0 在同一冻结模型上正常退出，总分 `0.708706311627855`（80 passed、126 failed、12 skipped）；126 个 failed rows 均未豁免。17 项 HX 任务为 10 `PASS`、0 `FAIL`、7 `NOT_CONFIGURED`，组合门禁仍为 `INCOMPLETE`。详细产物位于 `final-memote/`、`comprehensive-simulation-ready/` 和 `reports/hx308-stage1-union/`。

常用 `HX308_seed_v2` 种子培养基是当前 DHA/EPA 验证的默认条件：精确胞质 DHA `c226(3)[c]` 和 EPA `c205(3)[c]` demand 均通过。结果仅说明在有限保守 exchange bounds 下存在正通量路径，不是滴度或产率预测。GPYS、SD 和 YPD 只作为生长交叉检查。

## 历史记录：high-confidence core annotation enrichment

独立重建产物位于 `data/processed/hx308/model/high_confidence_core_annotated/`。它与注释前核心具有完全相同的 reaction/metabolite/gene ID 集、化学计量、bounds 和全部 GPR，仅增加：

- 1,657 个 metabolite、202 个 gene product 以及 biochemical/transport/exchange/demand/sink/biomass/maintenance reaction 的 SBO；
- 200 个核心 gene 的 KO、202 个 Swiss-Prot homolog、202 个 eggNOG 和 202 个定位/拓扑 provenance；Swiss-Prot/eggNOG accession 均明确标为 homolog evidence，未写成 HX 自身 `uniprot`/`ncbigene`；
- 216 个反应通过“accepted GPR gene + 同一 scaffold KEGG reaction + A_candidate 跨来源 KO/Rhea 化学”门禁，其中 213 个具有唯一 Rhea master，33 个具有唯一且 `OK` 的 ModelSEED ID；歧义候选仅进自定义 provenance。

必须同时看到覆盖缺口：9,326 个蛋白中 4,511 个有 KO，1,123 个有反应候选；当前核心 GPR 只有 202 个基因，仍有 4,311 个 KO evidence gene 和 937 个 reaction-candidate gene 未进入当前 GPR。因此该产物只能称为 `high-confidence scaffold-mapped core draft`，不是完整 Stage 1 或最终模型。逐项证据与前后比较见 `annotation-enrichment-comparison/`。

门禁由三类独立证据组成：

1. libSBML + COBRApy 的 SBML Level 3 FBC 结构、ID、GPR gene 存在性和往返稳定性；
2. MEMOTE 0.17.0 的完整 HTML、原始/计分 JSON.gz、逐测试 scorecard 和模型/命令/版本 provenance；
3. HX-308 特异负对照、四培养基和关键脂质/β-氧化代谢任务。

MEMOTE 总分只是一条 `INFORMATIONAL` 记录。最终 `PASS` 还要求：SBML/FBC 往返通过、所有 MEMOTE failed/error 均被修复或由绑定当前模型 SHA 的人工 waiver 解释、全部 required custom tasks 通过。未绑定反应/代谢物或培养基 exchange bounds 的任务返回 `NOT_CONFIGURED`，使总门禁为 `INCOMPLETE`，不会静默算作通过。

## iVS1191 工具 baseline（不是 HX-308 验收）

输入：`data/external/hx308/reference_models/models/iVS1191.xml`
SHA-256：`7dc70852cbdf9d2bf80ed214986c956e6e3cddb2ffd0f9e497b80ce28f9eb1be`

结构 baseline：

- SBML Level 3 Version 1 + FBC：PASS；
- libSBML 5.21.1 error/fatal：0；
- COBRApy 0.31.1：2,095 reactions、1,657 metabolites、1,191 genes；
- 反应/代谢物/gene ID 往返：无丢失或新增；
- GPR 往返：无变化；GPR 未声明 gene：0；
- libSBML warnings 4,999 条，主要是重复的 unit/modeling-practice warnings，已按 error ID 聚合保留，不能解释为模型化学质量通过。

MEMOTE baseline：

- MEMOTE 0.17.0 / Python 3.12.13 / COBRApy 0.31.1 / GLPK；
- 命令 exit code 0；
- 实际总分 `0.9012434750142468`，仅为 iVS1191 基线；
- 展开参数化 tests 后：97 passed、112 failed、9 skipped；
- HTML、原始 JSON.gz、带官方 section/total score 的 JSON.gz、scorecard 和日志均保存在 `ivs1191-baseline/`。
- 将同一 reference baseline 送入组合门禁后结果为 `INCOMPLETE`：112 个 MEMOTE failed rows 未作 waiver，17 个 HX-308 特异 tasks 全部 `NOT_CONFIGURED`。这是一项预期的防误用检查。

较高总分与 112 个 failed test rows 同时存在，正好说明总分不能单独作为放行依据。失败包括 biomass consistency/precursor、blocked/dead-end/orphan、cycle、部分质量/电荷平衡、GPR/annotation/SBO 等项目；它们是参考模型问题清单，不是 HX-308 waiver 模板。

## 自定义任务规范

规范位于 `config/hx308_stage1_metabolic_tasks.tsv`，当前定义 17 个 required tasks：

- 无底物 ATP、NADH、NADPH 和 biomass 负对照；
- `HX308_seed_v2`、`HX308_GPYS_GLC50`、`HX308_SD_GLC40`、`HX308_YPD_GLC20` 四个已确认培养基场景；
- biomass precursors；
- TAG、DHA、DPA、EPA；
- fatty-acid synthesis / degradation；
- peroxisomal 和 mitochondrial β-oxidation。

模型特异 target IDs 和 exchange bounds 位于 `config/hx308_stage1_task_bindings.tsv`。四个生长任务、四个无底物负对照及 DHA/EPA 已绑定；其余条目保留具体未配置原因：

- 富培养基复杂组分和未显式建模的 YNB/trace 成分不能被拆成无限制“magic uptake”；当前生长任务只使用已声明的保守 exchange bounds；
- DHA/EPA 已绑定化学明确的独立胞质 product；DPA 异构体身份和 TAG 聚合池仍不得用 generic PUFA/lipid pool 代替；
- peroxisomal/mitochondrial β-oxidation 必须绑定含区室转运边界的净任务，而不是任意单个内部反应。

每个任务输出固定列：model scope/SHA、task/category/type/condition、expected、required、status、逐 target objective flux、threshold、target IDs、solver status 和 details。required task 中 `FAIL/ERROR` 使门禁失败，`NOT_CONFIGURED` 使门禁不完整，只有全部 `PASS` 才放行。

## 运行命令

```bash
.venv/modeling/bin/python scripts/audit_stage1_sbml.py \
  --model models/hx308/stage1/iHX308-GEM-v0.1.xml \
  --output reports/hx308-stage1/sbml_roundtrip.json

.venv/modeling/bin/python scripts/run_stage1_memote.py \
  --model models/hx308/stage1/iHX308-GEM-v0.1.xml \
  --output-directory reports/hx308-stage1 \
  --memote .venv/modeling/bin/memote \
  --solver glpk --solver-timeout 10

.venv/modeling/bin/python scripts/run_stage1_metabolic_tasks.py \
  --model models/hx308/stage1/iHX308-GEM-v0.1.xml \
  --model-scope iHX308-GEM-v0.1 \
  --output reports/hx308-stage1/metabolic_tasks.tsv \
  --summary reports/hx308-stage1/metabolic_tasks_summary.json

.venv/modeling/bin/python scripts/evaluate_stage1_qa_gate.py \
  --model models/hx308/stage1/iHX308-GEM-v0.1.xml \
  --sbml-json reports/hx308-stage1/sbml_roundtrip.json \
  --memote-metadata reports/hx308-stage1/run_metadata.json \
  --memote-scorecard reports/hx308-stage1/memote_scorecard.tsv \
  --task-summary reports/hx308-stage1/metabolic_tasks_summary.json \
  --waivers config/hx308_stage1_memote_waivers.tsv \
  --output reports/hx308-stage1/qa_gate.json
```

Reference smoke/baseline 增加 `--baseline-only`，且输出到独立目录：

```bash
.venv/modeling/bin/python scripts/audit_stage1_sbml.py \
  --model data/external/hx308/reference_models/models/iVS1191.xml \
  --output reports/hx308-stage1-qa/ivs1191-baseline/sbml_roundtrip.json \
  --baseline-only

.venv/modeling/bin/python scripts/run_stage1_memote.py \
  --model data/external/hx308/reference_models/models/iVS1191.xml \
  --output-directory reports/hx308-stage1-qa/ivs1191-baseline \
  --baseline-only
```

## Waiver 规则

`config/hx308_stage1_memote_waivers.tsv` 只接受同时满足以下条件的条目：

- 精确绑定当前模型 SHA-256；
- 精确到 MEMOTE `test_id` 和 parameter；
- `decision=accepted`；
- 有非空 rationale、curator 和 review date。

模型变化会导致旧 waiver 的 SHA 不再匹配。自定义 ATP/还原力/biomass 负对照、四培养基与脂质/β-氧化 required tasks 不使用 MEMOTE waiver 表绕过。

## 文件

- `src/gsmm/qa/sbml.py`：libSBML/COBRApy audit；
- `src/gsmm/qa/memote.py`：单次 MEMOTE JSON 运行及同源 HTML/计分 JSON/scorecard；
- `src/gsmm/qa/tasks.py`：负对照、medium 和代谢任务执行器；
- `src/gsmm/qa/gate.py`：组合门禁；
- `scripts/audit_stage1_sbml.py`；
- `scripts/run_stage1_memote.py`；
- `scripts/run_stage1_metabolic_tasks.py`；
- `scripts/evaluate_stage1_qa_gate.py`；
- `tests/test_stage1_qa.py`。
