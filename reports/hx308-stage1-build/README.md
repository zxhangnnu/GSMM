# HX-308 Stage 1 早期严格核心构建记录（历史中间产物）

> 本页记录最初的 202-gene 严格核心及当时尚未完成的培养基映射，已被当前 Stage 1 全面构建（三个交付文件、两个 SBML 内容状态）替代，不代表当前模型规模或任务状态。当前模型、正式/候选 GPR 分层、常用种子培养基验证和 MEMOTE 结果以 `reports/hx308-stage1-union/README.md`、`reports/hx308-stage1-qa/final-memote/README.md` 与 `models/hx308/stage1/manifest.json` 为准。本页保留只为审计构建历史。

## 当时状态（已被替代）

构建器已完成并通过真实与 synthetic 检查。当前已生成一个 `high-confidence scaffold-mapped core`：2,095 reactions、1,657 metabolites、471 accepted GPR reactions、202 HX genes；它先清除全部参考 T66 GPR，再写入 357 条扩展非脂质裁决和 114 条脂质人工裁决。

该产物只是严格核心层，不是完整 `iHX308-GEM-v0.1 Stage 1`。将 eggNOG 新增 KO 正式并回 supplier/KOfam 后，多来源账本至少有 2,171 个 reaction-linked HX 候选基因，其中 1,969 个尚未进入该核心；全量化学账本有 5,489 行/1,447 genes，连接 1,867 个 KEGG reactions、Rhea/ModelSEED 和参考模型。参考模型外新化学、转运和区室化反应尚未完成接收。脂质专项不能被误解为模型范围边界。完整 Stage 1 必须在全代谢候选裁决和参考外反应扩展后重新构建。

## 构建原则

`iVS1191` 只作为已经接收审计的 reaction/metabolite/compartment chemistry scaffold：

1. 读入 scaffold 后首先删除全部 T66 gene objects 和全部 template GPR；
2. 只有 `acceptance_state=accepted` 且 `evidence_grade` 为 `A_curated` 或 `B_supported` 的决策可写入；
3. 每个 accepted row 必须有 curator 和 evidence refs；
4. GPR 必须由 COBRApy parser 成功解析，所有叶节点必须属于冻结的 9,326 个 HX-308 protein IDs；
5. template genes、missing genes、split aliases、`UNRESOLVED[...]`、非法 Boolean 表达式和 accepted `C_candidate` 均被拒绝；
6. candidate/unresolved/rejected/pending rows只进入 `unresolved_ledger.tsv`，不进入 SBML；
7. 一个 scaffold reaction 最多有一个 accepted final GPR；冲突必须先在 ledger 中裁决。

这不是“把 iVS1191 换名为 HX-308”。model card 会冻结 scaffold SHA、reaction/metabolite/compartment ID-set hashes、stoichiometry + bounds hash、被移除的 template gene 数及其 ID-set hash、accepted decision 输入 hashes 和 HX gene-set hash。GPR 替换后、培养基 bounds 应用前的 scaffold structure 必须逐项与输入一致，否则拒绝输出。

## 输入接口

### Accepted GPR decisions

`config/hx308_stage1_accepted_gpr_decisions.tsv`

| 字段 | 约束 |
| --- | --- |
| `decision_id` | 唯一、可追溯 |
| `reaction_id` | 必须存在于 iVS1191 chemistry scaffold |
| `proposed_gpr` | 规范 Boolean GPR，只允许冻结 HX gene IDs |
| `acceptance_state` | 只有精确 `accepted` 写入 |
| `evidence_grade` | accepted 仅允许 `A_curated` / `B_supported` |
| `decision_source` | 如 Aurli1 RBH + eggNOG + manual chemistry adjudication |
| `evidence_refs` | row-level evidence IDs/paths |
| `curator` | accepted 必填 |

`hx308_stage1_accepted_gpr_decisions.tsv` 保存 strict 核心；`hx308_stage1_expanded_gpr_decisions.tsv` 保存当前扩展核心。RBH/eggNOG candidate ledger 不能直接改名为 accepted ledger；后续全代谢新增裁决进入独立增量文件并经冲突检查后合并。

### Manual lipid overrides

`config/hx308_stage1_lipid_overrides.tsv` 已预置三个 `awaiting_reaction_mapping` rows，不会写入模型：

- Pfa product-level GPR：`A1592 and A1593 and A1117`；
- A3492 单链 type-I FAS：GPR 为 `A3492`，不照搬 template alpha/beta complex；
- A5946：在冻结 gene set 未修订前，SBML leaf 仍为 `A5946`；`A5946_delta5DES_split_candidate` 只能作为 traceable metadata alias。

要接受 override，必须先填入经化学裁决的 scaffold reaction ID、curator/evidence，并把 state 改为 `accepted`。每条 reaction 单独一行；不能用一个笼统 row 给所有 PUFA/FAS reactions 批量赋值。

### Enzyme dependencies

`config/hx308_stage1_enzyme_dependencies.tsv` 与 GPR 完全分开。A4585/PPTase 当前是 `awaiting_reaction_mapping` 的 `enzyme_activation` dependency；接受后会进入：

- 独立 `enzyme_dependencies.tsv`；
- reaction annotation 中的 dependency ID/gene/type；

但绝不会自动变成 Pfa product GPR 的第四个 `AND` leaf。

### Gene aliases

`config/hx308_stage1_gene_aliases.tsv` 当前记录：

- `A5946_delta5DES_split_candidate → A5946`；
- `A1593_reannotated_candidate → A1593`；
- `A1117_reannotated_candidate_minus_G_at_132498 → A1117`。

三者 usage policy 都是 `metadata_only_until_gene_set_revision`。alias 本身不能进入 GPR；gene set 正式修订后必须先更新冻结蛋白集和迁移表，再允许新的 gene product ID。

### Four-media exchange mapping

`config/hx308_stage1_media_exchange_mapping.tsv` 提供四个培养基接口。当前均为 pending：

- seed medium 仍含 complex yeast extract、vitamin form 和 trace identity gaps；
- GPYS/YPD 含复杂组分；
- SD 缺 exact YNB formulation。

构建器默认关闭全部 nutrient uptake。只有显式选择 `--medium-id` 且该 medium 的所有 mapping rows 均为 `ready` 时才应用 exchange bounds；任何 pending row 都导致构建拒绝。复杂组分不能被转换为无限制 uptake。

## 输出

一次成功构建会原子化地产生一个新目录；若输出目录已经存在则拒绝覆盖：

```text
<output-directory>/
  <model_id>.xml
  model_card.json
  build_provenance.json
  build_manifest.tsv
  gpr_coverage.tsv
  unresolved_ledger.tsv
  enzyme_dependencies.tsv
  gene_aliases.tsv
  sbml_roundtrip.json
```

- SBML 为 Level 3 FBC，由 COBRApy 写出；
- model card 明确 draft 状态、scaffold lineage、gene counts、provisional biomass 和 medium 状态；
- biomass 暂沿用 iVS1191 reaction，annotation 明确 `provisional_reference_transferred_not_hx308_measured`，仅用于草图连通性，不能宣称是 HX-308 实测组成；
- GPR coverage 对 scaffold 每个 reaction 给出 final GPR/decision/state/evidence；
- unresolved ledger 保留所有未接受 GPR/override/dependency；
- manifest 冻结每个输出的 bytes 和 SHA-256；
- 输出前必须通过已有 libSBML + COBRApy SBML L3 FBC/ID/GPR roundtrip QA。

成功构建并不等于发布验收。生成目录还必须进入 `reports/hx308-stage1-qa/` 所定义的完整 MEMOTE、负对照、四培养基和脂质/β-氧化任务门禁。

## 命令

RBH/eggNOG 决策尚未完成时，以下命令应拒绝输出：

```bash
.venv/modeling/bin/python scripts/build_hx308_stage1_model.py \
  --output-directory models/hx308/stage1/iHX308_GEM_v0_1_draft_build
```

accepted ledger 到位后使用同一入口；若需要构建某个已完全映射的培养基版本，再显式增加：

```text
--medium-id HX308_SD_GLC40
```

不得为了让构建器运行而把 candidate 批量改成 accepted，或把 complex medium 映射成任意 exchange 的无限下界。

## 验证

`tests/test_stage1_model_build.py` 使用小型 synthetic SBML 验证：

- template genes/GPR 全清除；
- accepted HX GPR 写入且 dependency 不进入 GPR；
- candidate 只进入 unresolved ledger；
- manual lipid override 和 split alias metadata；
- 拒绝 T66 template gene、missing gene、非法/UNRESOLVED GPR；
- 拒绝 accepted `C_candidate`；
- 拒绝未完成的 medium mapping；
- 0 accepted 时不产生任何模型输出；
- 成功 synthetic build 通过现有 SBML/FBC roundtrip QA。
