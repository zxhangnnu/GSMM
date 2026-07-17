# HX-308 多参考模型 GPR 模板集成审计

## 结论

已把 `iVS1191`、`iCS1079` 和 `iCY1170_DHA` 的全部 5,474 条反应作为独立证据层接入，并生成
全网 reaction/GPR 候选账本。账本含 22,655 条“模板反应–HX 候选基因–证据通道”记录、1,452 个
不同 HX 基因，但**接受的 HX GPR 数仍为 0**。这是设计要求：候选账本用于后续逐反应裁决，不能
直接导入 SBML。

三个模型的反应按 KEGG reaction、MetaNetX reaction、规范化反应 ID 和精确化学计量候选交叉映射，
形成 3,487 个候选 reaction clusters；957 个 cluster 至少含两个模型，553 个同时含三个模型。
EC-only 命中没有用于确定反应同一性，也没有用于复制复合物的 AND/OR 结构。

## 三个模板实际能提供什么

| 模型 | 反应 | 有 GPR 的反应 | AND 反应 | OR 反应 | KEGG reaction | EC | MetaNetX |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `iVS1191` | 2,095 | 1,630 | 178 | 596 | 1,196 | 1,334 | 1,930 |
| `iCS1079` | 1,610 | 1,211 | 10 | 539 | 0 | 1,294 | 0 |
| `iCY1170_DHA` | 1,769 | 1,463 | 31 | 667 | 0 | 1,319 | 0 |

`iVS1191` 是唯一同时带大规模 KEGG/MetaNetX reaction cross-reference 和配套基因重注释 workbook 的
模板，因此它的基因叶节点可先通过 KO 产生 HX 候选。`iCS1079` 和 `iCY1170_DHA` 使用其他菌株的
`Aurli1_*` 基因 ID。现已取得完整 14,859 条 JGI Aurli1 蛋白，并对全部 9,326 条 HX 蛋白执行
双向 DIAMOND；iCS/iCY 的模型基因叶分别得到 938/1,013 个 RBH。原始布尔规则仍完整保留，叶节点
只显示为 `RBH_CANDIDATE[...]`、`ONE_WAY_CANDIDATE[...]`、`AMBIGUOUS_CANDIDATES[...]` 或
`UNRESOLVED[...]`，绝不是已接受 GPR。

模板基因数与实际进入 GPR 的基因 token 数不完全相等是正常的：例如 iVS1191 声明 1,191 个 gene
products，但只有 1,188 个出现在至少一条反应 GPR 中。

## 候选如何生成

候选通道彼此分列，不合并成最终逻辑：

1. `Aurli1_direct_RBH_candidate`：iCS/iCY 叶节点与 HX 的严格双向唯一最佳命中；
2. `Aurli1_one_way_best_hit_candidate` / `Aurli1_near_best_paralog_candidate`：单向或 95% bitscore
   范围内的旁系同源候选，优先级低于 RBH；
3. `iVS1191_leaf_shared_KO_candidate`：配套 workbook 的模板基因 KO 与 HX 三源 KO 共识相同；
4. `HX_KO_to_KEGG_reaction`：HX KO 的 KEGG reaction 与模板 reaction ID 相同；
5. `HX_KO_to_EC_candidate`：EC 相同的低特异性候选；
6. `manual_lipid_gene_model_audit_candidate`：PfaA/B/C、A5946 和 A3492 的独立基因模型审计；
7. Swiss-Prot 最佳命中只给上述候选补充 accession、标题、覆盖类别，不单独把标题变成反应赋值。

每一行都标为 `candidate_only_not_an_accepted_hx_gpr`。模板表达式单独保存在 `template_gpr`；
iVS1191 的 KO 候选以及 iCS/iCY 的直系同源证据会显示在 `template_expanded_hx_candidate_expression`，
歧义候选不会被渲染为人工 OR；缺失叶节点带 `UNRESOLVED[...]`，使其不适合直接输出成模型。
KEGG/EC 命中的其他 HX 基因只出现在候选列，绝不
被自动塞进模板的 OR，也不因 KO 相同而被自动写成 AND。

## 脂质网络重点结果

| 类别 | 模板反应 | 有模板 GPR | 有任一 HX 候选 | 有直接 RBH 候选 | 主要风险 |
| --- | ---: | ---: | ---: | ---: | --- |
| PUFA synthase | 126 | 105 | 126 | 27 | 三代模板的复合体逻辑和 PPTase 处理不一致 |
| FAS | 58 | 58 | 58 | 23 | 单链 A3492 不能照搬成真菌式 α/β 双基因复合物 |
| ELO | 23 | 21 | 23 | 20 | 同 EC 不能确定 C16/C18/C20、Δ9 等底物范围 |
| DES | 46 | 39 | 30 | 18 | 双键位置、酰基载体和膜拓扑不能由 EC/KO 单独确定 |
| TAG | 7 | 7 | 7 | 4 | DGAT/PDAT/脂解酶家族边界与区室仍需复核 |
| phospholipid | 128 | 108 | 101 | 60 | 大量广谱磷脂酶/酰基转移酶候选 |
| lipolysis | 68 | 67 | 58 | 53 | “lipase”名称和 EC 往往过宽，命中不等于底物已确定 |
| β-oxidation | 162 | 141 | 162 | 78 | 高覆盖含大量旁系同源，线粒体/过氧化物酶体未裁决 |

精确的逐 cluster 冲突在 `lipid_template_conflicts.tsv`；统计由
`lipid_template_coverage.tsv` 重建。

### PUFA synthase

这是三个模板差异最大的关键点之一：

- iVS1191 将 78 个 PKS/PUFA 机制步骤全部写成
  `PfaA and PfaB and PfaC and PPTase`；HX 的 KO 叶映射只能直接恢复 `A4585/PPTase`，因为三个
  巨型 Pfa 蛋白没有可靠 KO。
- iCS1079 和 iCY1170_DHA 对早期 PKS 步骤使用 15 个 `Aurli1_*` 叶节点组成的混合 AND/OR 规则，
  同时另有 21 个步骤无 GPR。双向比对显示其中 12 个为 RBH、3 个为 one-way；但这组叶并不等同
  于 HX 的三个巨型 Pfa ORF，因此旧规则仍不能直接换名到 HX。
- 独立 HX 基因模型审计支持 `A1592/PfaA`、`A1593/PfaB`、`A1117/PfaC`。账本把
  `A1592 and A1593 and A1117` 作为人工审校候选规则单独保存。
- `A4585/PPTase` 应先作为 PUFA-ACP 激活依赖处理，不能仅因 iVS 模板把它自动变成每个产品级
  反应的第四个 AND 叶节点。最终表示应由反应粒度决定：可采用单独 holo-ACP 激活反应、酶依赖
  注释或经论证的复合体 GPR。

此外，KEGG reaction/EC 通道在 PKS 机制步骤上会返回 A3492 等普通 FAS/PKS 家族候选。这些是
“同催化域”信号，不是 PUFA 合酶替代基因，必须由 Pfa 全长同源、结构域顺序和基因模型证据否决。

### FAS

`A3492` 的 4,075-aa 单链多功能结构已独立确认。账本只把它加入非 ACC 的分解式 FAS 域反应候选；
acetyl-CoA carboxylase 仍是独立上游酶。即使参考模型把同一化学步骤分给多个离散基因或 α/β 复合物，
HX 的机制性反应拆分仍应对每个由该多功能蛋白承担的步骤使用 `A3492`，不能虚构第二个亚基。

### ELO 与 DES

ELO 的 23 条模板都有 HX 候选，Aurli1 叶也提供了直接 RBH，但仍不能区分 A1240、A3727、
A6239、A6269、A6275、A8671 的链长和双键偏好。DES 的 46 条模板有 30 条获得任一 HX 候选、
18 条获得 Aurli1 RBH 候选，
这反映反应级 cross-reference 不完整和区域特异性难题，而不是其余去饱和反应可以删除。所有 Δ4、
Δ5、Δ6、Δ8、ω3、ω6/Δ9 候选仍需系统发育、组氨酸盒、cyt-b5、跨膜拓扑和底物实验联合判定。

Δ5 反应的 A5946 必须使用 439-aa provisional split model；1,923-aa 供应方融合模型不能进入酶分子量
或蛋白成本约束。

### TAG、磷脂、脂解与 β-oxidation

这些类别的模板普遍包含大型 OR 列表。OR 可能代表真实同工酶，也可能来自宽松 EC 转移、非特异性
脂酶或未区分区室。β-oxidation 虽有 161/162 个模板反应获得至少一个 HX 候选，但这只是家族召回率，
不是 99% GPR 完成率；ACOX、双功能酶、硫解酶和肉碱转运必须分别裁决过氧化物酶体与线粒体位置、
链长和复合物结构。脂解只有 10/68 条获得直接候选，应结合 Swiss-Prot/Pfam/InterPro/定位进一步
补充，不能 gap-fill 成无基因反应后宣称完成。

## iCY1170_DHA 文件质量审计

Europe PMC 的 provenance-authoritative Level-2 文件确有 1,659 个 species 节点和 1,769 个反应，
但其中三个 species 缺失 SBML 必需的 `id`，对应三个 speciesReference 也缺失 `species`；因此它不是
严格有效的 SBML。作者随 iVS1191 提供的 Level-3 转换副本可通过 libSBML 5.21.1 校验，不过默认
COBRApy ID replacement 会把少数编码 ID 还原成非法形式而导入失败。

本流程没有静默修复任一文件：GPR 以官方 Level-2 notes 为权威模板，Level-3 仅用于比较。两份文件
各含 1,769 个反应；规范化 ID 后有 1,581 个同 ID，1,580 个具有相同 gene-leaf set 和 Boolean
profile，1,502 个具有相同精确化学计量签名。剩余差异必须作为格式转换/ID 变更审计，不能被解释为
生物学差异。

## Crosswalk 限制

- KEGG/MetaNetX、规范化 ID 或完全一致的化学计量只产生 reaction cluster 候选，不等于方向、区室、
  质子化状态和边界条件已经一致。
- `normalized_id_chemistry` 主要用于补偿 iCY 缺少 metabolite cross-reference；相同旧式 metabolite ID
  仍可能继承历史命名错误。
- EC-only 相同仅记录“还有哪些模型可能相关”，不参与 cluster union。
- 同 cluster 的 `single`、`or_only`、`and_only` 或 `mixed` 不一致被标记为 conflict；即使 profile 相同，
  基因叶节点的同源关系也仍未证明。
- Aurli1 RBH 只能说明全长序列层面的最优一对一关系；不能自动继承反应底物、区室或模板 AND/OR。

## 可复现运行

```bash
PYTHONPATH=src .venv/modeling/bin/python \
  scripts/build_hx308_multimodel_gpr_ledger.py

PYTHONPATH=src .venv/modeling/bin/python -m pytest \
  tests/test_multimodel_gpr.py tests/test_gpr_template_mapping.py -q
```

当前相关验证结果：`8 passed`。

核心实现位于 `src/gsmm/gpr/multimodel.py`，入口为
`scripts/build_hx308_multimodel_gpr_ledger.py`。大表位于 Git-ignored 的
`data/processed/hx308/gpr/multimodel/`：

- `reaction_template_ledger.tsv`：5,474 条模板反应、crosswalk、原始布尔规则和候选概览；
- `reaction_gpr_candidate_ledger.tsv`：22,655 条逐候选证据；
- `reaction_crosswalk_clusters.tsv`：3,487 个 reaction clusters。

Git 跟踪的小型输出为 `summary.json`、`model_gpr_audit.tsv`、`lipid_template_coverage.tsv` 和
`lipid_template_conflicts.tsv`。输入模型 SHA-256 已写入 `summary.json`。

## 下一步裁决清单

1. 对 iCS/iCY 的 RBH、one-way 与近最佳旁系同源候选补做结构域、共线性和定位裁决；
2. 用精确化学式、charge、reaction balance 和方向性复核 957 个多模型 clusters；
3. 对 44 个脂质 Boolean-profile conflict clusters 和 21 个 GPR-presence conflict clusters 优先人工审校；
4. 为 ELO/DES 做脂质专用系统发育和跨膜拓扑裁决，不接受“同 EC 即同底物”；
5. 把定位、gene-model status、Swiss-Prot/Pfam/InterPro、表达证据和文献证据加入每个候选的正式
   acceptance checklist；
6. 只有所有必需叶节点有证据、化学反应已核对、AND/OR 语义已确认后，才生成 HX-308 的 accepted GPR。
