# 非模式物种基础 GSMM 通用构建协议

> 文档状态：通用可执行协议（skill-ready source）
> 适用对象：缺少高质量现成代谢模型的细菌、古菌、真菌、原生生物及其他非模式物种
> 阶段目标：从基因组和蛋白组出发，构建可追溯、可模拟、可验证的基础 genome-scale metabolic model（GSMM）
> 阶段边界：本协议不加入蛋白分子量、`kcat`、酶丰度或总蛋白池约束；这些内容进入第二阶段 ecGSMM 协议

## 1. 总体流程

```text
输入状态判定 → 基因组质量控制、结构注释审计/重建与蛋白集冻结
→ 全蛋白组多源功能重注释
→ 多参考模型建立代谢骨架
→ 目标物种 GPR 重建
→ 区室划分与化学标准化
→ 全局通路评估和证据约束补全
→ 生物量、培养基与模型验证
→ 基础 GSMM
```

本流程的核心原则是：自动注释、自动建模和 gap-filling 是非模式物种重建的重要证据来源，可以按预先冻结的规则进入模型；但它们不能在无标记的情况下被当成实验事实。进入模型的反应、GPR、方向和区室必须保留目标物种证据、公共数据库、亲缘物种模型、文献或模型任务支持。不能只为了让模型生长或提高 MEMOTE 分数，静默补齐目标物种可能天然缺失的代谢能力。

本协议区分三层注释，它们都属于基础 GSMM 的核心工作：

1. 基因组结构注释：确定 gene、transcript、exon、CDS 坐标并生成蛋白序列；
2. 蛋白功能注释：确定蛋白可能对应的酶、KO、EC、结构域和转运功能；
3. 模型实体注释：确定反应和代谢物对应的 KEGG、Rhea、MetaNetX、ChEBI 等公共身份。

已有 GFF3 和 Protein FASTA 说明已经进行过某种结构注释，但不等于基因结构或蛋白功能已经准确。原始注释必须保留为一个证据来源，并通过本协议重新审计；功能字段不足时对全蛋白组重新注释。

## 2. 开始前需要准备的数据

### 2.1 最低必需输入

| 数据 | 最低要求 | 用途 |
| --- | --- | --- |
| Genome FASTA | 明确组装版本和来源 | 基因坐标与序列基础 |
| GFF3/GTF | 推荐提供；没有时必须在步骤一生成 | gene/transcript/CDS 结构 |
| Protein FASTA | 推荐提供；没有时由结构注释生成 | 功能注释、同源映射、定位和 GPR |
| CDS FASTA | 推荐提供；没有时由 genome + GFF 提取 | 核对翻译和基因结构 |
| 物种与菌株信息 | 学名、菌株、培养背景 | 参考模型选择和文献检索 |
| 至少一种已知培养条件 | 培养基成分或可靠文献条件 | 生长模拟和交换边界 |
| 参考代谢模型 | 至少一个亲缘模型或高质量标准模型 | 初始反应骨架 |

### 2.2 可选增强数据

| 数据 | 主要提高的环节 | 是否直接约束通量 |
| --- | --- | --- |
| 长读长基因组 | 组装、重复区和基因完整性 | 否 |
| 全长转录组 | 转录本、剪接异构体和 CDS | 否 |
| RNA-seq | 基因结构和表达支持 | 通常否，只作软证据 |
| 蛋白质组 | 蛋白存在证据和 GPR 支持 | 否 |
| 亚细胞蛋白质组 | 酶定位和区室分配 | 否 |
| 培养基利用表型 | 碳源、氮源和营养缺陷任务 | 可设置交换边界 |
| 胞外定量代谢组 | 摄取和分泌速率 | 有单位和时间基准时可以 |
| 胞内代谢组 | 通路和代谢物存在支持 | 相对峰面积不能直接当通量 |
| 脂质组 | 脂质通路和生物量脂质组成 | 组成约束 |
| `13C`-MFA | 中心碳方向、反应组和内部通量 | 可按置信区间约束或验证 |
| 基因敲除/必需性 | GPR 和模型预测验证 | 验证用途 |

## 3. 通用执行规则

执行者可以是人工研究者、Codex 或其他智能体，但必须遵守以下规则：

1. 原始数据只读保存；所有派生文件由命令、脚本或工作流重建。
2. 每个外部数据库和参考模型记录名称、版本、下载地址、访问日期、许可证和 SHA-256。
3. 未获授权时，不把未公开基因组或蛋白序列上传到第三方网站。
4. 不把参考模型的基因、反应、方向、GPR 或生物量反应直接复制成目标物种事实。
5. 所有自动补全、低同源匹配和机器学习预测均先进入候选表，再按冻结阈值决定正式纳入、低可信启用、保持关闭或拒绝。
6. 缺失信息必须标记为 `unresolved`、`candidate` 或 `not_applicable`，不得静默猜测。
7. 每一步均保存输入哈希、软件版本、命令、输出清单、失败项和人工决定。

建议在项目配置中至少冻结以下变量：

```yaml
species_id: <stable_species_or_strain_id>
genome_release: <assembly_version>
annotation_release: <annotation_version>
protein_fasta: <path>
default_medium: <medium_id>
reference_models:
  - <model_id_and_version>
compartments:
  - extracellular
  - cytosol
```

真核物种再按证据增加线粒体、过氧化物酶体、内质网、高尔基体、液泡等区室。

### 3.1 缺乏实验数据时如何继续

非模式物种通常不可能在第一版模型中为每条反应获得实验验证。协议允许按以下顺序补足证据：

1. 目标物种多源自动注释一致：例如 KO、Swiss-Prot、结构域和同源证据共同支持；
2. 高相似亲缘物种同源蛋白与高质量参考模型一致；
3. 反应数据库、化学结构和通路上下文一致；
4. 已知培养表型或必须完成的代谢任务支持最小拓扑补全；
5. 自动模型或 gap-filling 提供候选，但没有其他支持。

自动结果的“证据等级”和反应的“模拟状态”必须分开：

| 情况 | 证据状态 | 模拟状态 | 处理方式 |
| --- | --- | --- | --- |
| 多来源一致且化学、方向、区室通过 | supported | active | 可进入正式 simulation-ready 模型 |
| 基因证据较弱，但已知表型需要且仅有最小安全补全 | candidate | active_with_declared_gap | 可以低可信启用，不虚构 GPR，不进入 high-confidence |
| 自动候选但没有表型或独立支持 | candidate | inactive | 保存在 Full GENRE 和候选表 |
| 化学、方向、能量安全或物种适用性失败 | rejected | inactive | 不进入可模拟模型 |

因此，数据缺乏不会让流程停止；它会降低证据等级并扩大不确定性。模型发布时必须分别报告“网络可以模拟什么”和“哪些能力已经获得生物学证据”。

## 4. 步骤一：基因组质量控制、结构注释审计与蛋白集冻结

### 4.1 目标

在已有注释时审计并修正 gene model；只有基因组时完成结构注释。最终建立内部一致的 genome–gene–transcript–CDS–protein 对照，冻结后续重建所使用的蛋白集合。

### 4.2 必需输入

- 必须：Genome FASTA 和物种类型；
- 路径 A（已有注释）：GFF3/GTF、Protein FASTA，推荐同时提供 CDS FASTA 和原始注释方法；
- 路径 B（只有基因组）：亲缘物种蛋白或公共蛋白证据；真核物种强烈推荐 RNA-seq 或全长转录组。

### 4.3 输入状态判定（必须先执行）

不得默认重新进行结构注释。先根据收到的数据和一致性审计结果选择下列路径：

| 输入状态 | 判定条件 | 执行动作 | 是否从头结构注释 |
| --- | --- | --- | --- |
| A. 已有可用结构注释 | Genome、GFF3/GTF 和 Protein FASTA 可对应；坐标可解析；绝大多数 CDS 可重提取并正确翻译；稳定 ID 可追溯 | 保留原始 GFF 和蛋白集，审计异常并做增量修复；随后直接进入全蛋白组功能重注释 | 否 |
| B. 注释产物不完整但可修复 | 已有 GFF，但缺少 CDS/Protein FASTA，或主要问题是 header、ID、Parent、版本及少量局部 gene model 不一致 | 用 genome + GFF 重新提取 CDS/蛋白，修正映射和局部异常；保留修正前后差异 | 通常否 |
| C. 只有蛋白集、没有坐标注释 | 有 Protein FASTA，但没有与当前 genome 对应的 GFF3/GTF | 优先向数据来源找回配套 GFF；无法找回时重建结构注释，并把现有蛋白作为同源证据而不是直接伪造基因坐标 | 找不到配套 GFF 时是 |
| D. 现有结构注释整体不可用 | GFF 无法解析或与当前 genome 版本不匹配；大范围 CDS 无法翻译；大量 gene model 缺失/断裂且不能通过局部修复恢复 | 先确认不是 genome 版本或文件配对错误，再使用证据驱动的结构注释流程重建 | 是 |
| E. 只有 Genome FASTA | 没有可用 GFF3/GTF 和蛋白集 | 按原核/真核选择从头结构注释；真核优先加入 RNA-seq、全长转录组和亲缘蛋白证据 | 是 |

路径选择必须输出 `annotation_intake_decision.tsv`，至少记录：输入文件及哈希、genome/annotation 版本对应关系、GFF 可解析性、ID 映射率、CDS 重提取率、翻译一致率、完整性评估、异常类型、最终路径和判定理由。阈值应在项目配置中预先冻结，并根据物种、组装质量和注释来源解释；不能只凭单个 BUSCO 分数决定是否推翻已有注释。

iHX308 属于路径 A：已有 genome、GFF、CDS 和 Protein FASTA，因此先审计并冻结 9,326 条蛋白，在该蛋白集上继续做多源功能重注释，没有从头重跑结构注释。

### 4.4 操作清单

- [ ] 检查组装连续性、污染、重复和物种完整度；
- [ ] 判断现有 GFF/蛋白组是否可用，选择“审计已有注释”或“重新结构注释”；
- [ ] 真核基因组在需要时完成重复序列建模和屏蔽；
- [ ] 没有可靠 GFF 时，按原核/真核选择结构注释流程生成 gene、transcript、CDS 和 protein；
- [ ] 有供应方注释时保留原始 gene model 和 product 字段，不直接覆盖；
- [ ] 统计 contig、基因、转录本、CDS 和蛋白数量；
- [ ] 检查 FASTA header、GFF ID/Parent 和蛋白 ID 是否一致；
- [ ] 从 genome + GFF 重新提取 CDS/蛋白，并与供应方序列比对；
- [ ] 检查内部终止密码子、异常短蛋白、未知残基、重复 ID 和空序列；
- [ ] 检查每个蛋白能否追溯到基因坐标；
- [ ] 确定多转录本处理规则，保留主转录本与备选异构体对应关系；
- [ ] 为所有输入生成 SHA-256；
- [ ] 冻结本轮使用的 protein set 版本。

### 4.5 推荐工具调用

```bash
seqkit stats genome.fasta proteins.faa cds.fna
seqkit fx2tab -n -l proteins.faa > protein_lengths.tsv
gffread annotation.gff3 -g genome.fasta -x derived_cds.fna -y derived_proteins.faa
busco -i proteins.faa -m proteins -l <lineage_dataset> -o busco_proteins
sha256sum genome.fasta annotation.gff3 proteins.faa cds.fna > input_sha256.tsv
```

只有基因组时，可按物种类型选择结构注释工具：

- 原核生物：Bakta、Prokka 或 NCBI PGAP；
- 真核生物：BRAKER3、MAKER、AUGUSTUS，优先加入 RNA-seq 和亲缘蛋白证据；
- 真核重复序列：RepeatModeler、RepeatMasker；
- 通用检查：`seqkit`、`gffread`、AGAT、BUSCO。

示例入口：

```bash
# 原核结构注释示例
bakta --db <bakta_db> --output bakta_out --prefix <species_id> genome.fasta

# 真核结构注释示例；具体证据参数按 BRAKER 版本和数据类型冻结
braker.pl --genome=genome.fasta --species=<species_id> \
  --prot_seq=reference_proteins.faa --bam=rna_alignment.bam \
  --workingdir=braker_out
```

结构注释工具、物种模型、训练参数和证据文件会显著改变蛋白集合，必须完整记录，不能只保存最终 GFF。

### 4.6 可选组学增强

- 长读长基因组：修复断裂组装和复杂重复区；
- 全长转录组：确定完整转录本和剪接异构体；
- RNA-seq：支持剪接位点、修正基因边界；
- CAGE：需要精细启动位点时使用，不是 GSMM 必需输入。

### 4.7 产出

- 原始和审校后的 genome、GFF、CDS 和 protein 文件；
- 结构注释方法、证据和版本记录；
- `gene_transcript_protein_map.tsv`；
- `sequence_qc.tsv`；
- `annotation_intake_decision.tsv`；
- `input_manifest.tsv`；
- 基因结构异常和待确认清单。

### 4.8 完成标准

- 已有结构注释经过审计，或已经从基因组生成可追溯结构注释；
- 已记录为什么沿用、修复或重建结构注释，且没有把“已有注释”直接等同于“必须重做”；
- 所有模型候选基因都有稳定 ID 和蛋白序列，或被明确标记为序列缺失；
- genome、GFF、CDS 和 protein 的不一致均已解释；
- 后续步骤能够使用固定版本的蛋白组重复运行。

## 5. 步骤二：全蛋白组多源功能重注释

### 5.1 目标

保留 GFF、供应方或结构注释工具给出的原始 product/function 字段，同时对冻结的全蛋白组重新建立 KO、EC、结构域、同源蛋白、转运功能和证据来源，不依赖单一注释来源。

### 5.2 必需输入

- 步骤一冻结的 Protein FASTA；
- 原始 GFF/product、供应方功能表或结构注释工具输出；
- 各数据库的版本、许可证和本地快照信息。

### 5.3 操作清单

- [ ] 将原始 GFF/product 和供应方注释导入证据表，不直接视为最终功能；
- [ ] 使用 KOfam 或等价方法进行 KO 注释；
- [ ] 使用 eggNOG-mapper 获取直系同源和综合功能注释；
- [ ] 使用 DIAMOND 比对 Swiss-Prot 和亲缘物种蛋白；
- [ ] 使用 InterProScan 获取 Pfam、InterPro 和功能结构域；
- [ ] 使用 TCDB/TransportDB 单独识别转运候选；
- [ ] 区分完整同源、部分命中、结构域命中和仅 EC/KO 匹配；
- [ ] 合并多来源结果但保留每条原子证据；
- [ ] 比较原始注释与重新注释结果，区分一致、补充和冲突；
- [ ] 对来源冲突建立冲突表，不采用“后运行结果覆盖前结果”；
- [ ] 为每个功能结论分配证据等级和状态。

### 5.4 推荐工具调用

```bash
exec_annotation -o kofam_hits.tsv --tmp-dir kofam_tmp proteins.faa
emapper.py -i proteins.faa --itype proteins -o species --cpu <threads>
diamond blastp --query proteins.faa --db swissprot.dmnd \
  --out swissprot_hits.tsv --outfmt 6 --threads <threads>
interproscan.sh -i proteins.faa -f TSV,JSON -goterms -pa -o interpro_results.tsv
```

转运蛋白可使用 TCDB 本地序列库进行 DIAMOND/BLAST 比对；family-level 命中只能说明转运家族候选，不能自动确定底物、方向或复合体 GPR。

### 5.5 EC 编号的多工具候选生成与综合评分

EC 编号是功能注释、GPR 和后续 `kcat` 检索的关键接口。对非模式物种不应只依赖一个工具，建议至少覆盖三类相互补充的方法：

1. 人工审校数据库同源：DIAMOND/BLAST 对 Swiss-Prot 或目标酶参考集；
2. profile、orthology 和结构域支持：KOfam、eggNOG、InterPro、Mantis 等；
3. 直接或专门的 EC 预测：PRIAM、EFICAz、CLEAN、DeepEC/DeepECtransformer 或当时经过独立评估的其他模型。

工具是否属于“当前最佳”会随时间变化，因此工作流不永久写死单一 SOTA 名称。每次构建应建立 `ec_tool_registry.tsv`，记录候选工具的版本、论文/仓库、许可证、数据库或训练集、支持的完整/部分 EC 层级、独立 benchmark、运行状态和选择理由。优先选择方法原理和训练来源不同的工具，而不是堆叠多个高度相关的模型。

操作清单：

- [ ] 对冻结蛋白组运行已选择的 EC 工具或导入可审计结果；
- [ ] 保存每个工具的原始候选 EC、概率/分数、阈值和排名；
- [ ] 区分完整四级 EC、部分 EC、multi-label EC 和无调用；
- [ ] 检查候选 EC 与全长同源、KO、催化结构域、关键残基和蛋白长度的一致性；
- [ ] 检查候选 EC 与反应底物、通路上下文、区室和复合体的一致性；
- [ ] 将共享数据库、相近训练集或相同模型家族归为相关证据组，避免重复计分；
- [ ] 对截短、融合、低复杂度、超出模型适用域和来源冲突设置惩罚；
- [ ] 使用预先冻结的权重生成综合分数，不根据期望通路临时改权重；
- [ ] 输出 `accepted_exact`、`accepted_partial`、`ambiguous`、`candidate` 或 `no_call`；
- [ ] 多个 EC 均合理的多功能酶保留 multi-label，不强行选择唯一 EC。

综合评分可以采用如下结构，但具体权重必须通过已知酶 benchmark 或预先定义的规则冻结：

```text
EC_score =
  w1 × curated_homology
  + w2 × profile_or_orthology
  + w3 × domain_and_catalytic_residue
  + w4 × independent_model_support
  + w5 × substrate_pathway_compartment_context
  + w6 × cross_method_agreement
  - conflict_and_applicability_penalties
```

多数投票不能替代评分：三个共享训练集的模型不一定比一个目标物种实验同源证据更强。完整 EC 只有达到预设门槛时才进入 `accepted_exact`；否则保留部分 EC 或多个候选，供 GPR 和第二阶段进一步裁决。

通路和区室上下文只能用于一致性检查或同分候选裁决，不能单独把缺少催化证据的候选升级为精确 EC，以免使用预期模型结构反向制造功能注释。

### 5.6 建议证据等级

| 等级 | 示例 | 用途 |
| --- | --- | --- |
| A | 目标物种实验、人工审校、强全长同源且功能一致 | 可支持正式 GPR |
| B | KO/EC、Swiss-Prot、结构域或亲缘物种多证据一致 | 通常可支持正式 GPR |
| C | 单一数据库、远缘或部分同源、仅结构域候选 | 保留候选，优先复核 |
| D | 自动预测无独立支持或证据冲突 | 默认不激活；只有满足已知表型、最小补全和网络安全条件时才可低可信启用 |

证据阈值应在项目配置中冻结；不能在看到模型结果后为特定反应临时放宽。

### 5.7 可选组学增强

- RNA-seq：支持候选基因在相关条件下表达；
- 蛋白质组：支持蛋白实际存在；
- 蛋白结构预测和 Foldseek：辅助低序列同源蛋白；
- 酶活或生化实验：可将关键候选升级为高可信证据。

RNA-seq 和蛋白质组支持基因/蛋白存在，但通常不能直接区分高度相近的 EC 底物特异性。靶向酶活、底物转化、基因敲除/互补或纯化蛋白实验才是 EC 功能的强验证。表达缺失也不能单独证明基因不存在或反应不能发生。

### 5.8 产出

- `protein_function_evidence.tsv`；
- `gene_ko_ec_domain.tsv`；
- `transporter_candidates.tsv`；
- `annotation_conflicts.tsv`；
- `original_vs_reannotation.tsv`；
- `ec_tool_registry.tsv`；
- `gene_ec_candidates.tsv`；
- `gene_ec_consensus.tsv`；
- 数据库与软件版本 manifest。

### 5.9 完成标准

- 每条功能注释可以追溯到具体工具、版本和原始记录；
- 多来源冲突没有被静默覆盖；
- EC 候选、综合评分、相关证据去重和最终状态可重复计算；
- 全部蛋白都有“有注释/无命中/未运行/失败”的明确状态。

## 6. 步骤三：多参考模型建立代谢骨架

### 6.1 目标

利用亲缘物种模型和高质量标准模型形成高召回率候选反应集合，同时避免模板物种能力被无条件继承。

### 6.2 参考模型选择

至少考虑两类参考模型：

1. 亲缘物种模型：提供接近目标物种的基因功能、区室和代谢能力；
2. 高质量标准模型：提供规范的反应、代谢物、生物量和注释方式。

每个参考模型必须检查：物种和菌株、版本、发布日期、来源、许可证、SBML/JSON 可读性、GPR、区室、质量/电荷、MEMOTE 以及不应迁移的特殊代谢。

### 6.3 操作清单

- [ ] 建立参考模型登记表和哈希；
- [ ] 对参考模型运行统一结构和质量审计；
- [ ] 将参考基因通过 RBH、OrthoFinder、KO 和 EC 映射到目标蛋白；
- [ ] 将参考反应映射到统一公共标识和结构签名；
- [ ] 区分完全相同反应、仅方向不同、区室不同和泛化反应；
- [ ] 合并重复反应但保留全部来源；
- [ ] 对光合、特殊营养或模板物种特异通路建立排除规则；
- [ ] 把自动建模工具输出作为另一候选来源，而非最终模型。

### 6.4 推荐工具和模型

- 同源映射：DIAMOND、BLAST、OrthoFinder；
- 模型处理：COBRApy、RAVEN、libSBML；
- 标识统一：MetaNetX、BiGG、ChEBI、KEGG、Rhea；
- 质量审计：MEMOTE、自定义质量/电荷和区室检查；
- 可选候选模型：CarveMe、ModelSEED、RAVEN、gapseq 或 AlphaGEM 类方法。

自动生成模型只进入 `candidate_source`，不能绕过目标物种功能和化学审查。

### 6.5 可选组学增强

- 系统发育分析：提高亲缘模型选择准确性；
- 表型微阵列或碳源利用数据：帮助排除不符合物种表型的模板反应；
- 目标物种代谢组：支持部分模板外代谢能力。

### 6.6 产出

- `reference_model_registry.tsv`；
- `reference_model_qa.tsv`；
- `reference_gene_orthology.tsv`；
- `candidate_reaction_scaffold.tsv`；
- 统一的代谢物和反应 crosswalk。

### 6.7 完成标准

- 每条候选反应保留来源模型和目标物种支持；
- 多模型没有被直接拼接；
- 参考模型特异能力、格式错误和不适用区室已被隔离。

## 7. 步骤四：目标物种 GPR 重建

### 7.1 目标

重新建立目标物种自己的 gene–protein–reaction（GPR），而不是继承参考模型基因关系。

### 7.2 操作清单

- [ ] 为每个候选反应汇总目标基因、KO、EC、同源、结构域和文献证据；
- [ ] 区分同工酶、酶复合体和多功能蛋白；
- [ ] 同工酶使用 `OR`；必需复合体亚基使用 `AND`；
- [ ] 检查参考模型复合体亚基是否在目标物种中完整存在；
- [ ] 对融合蛋白、断裂基因、旁系同源和亚基计量不清建立专项记录；
- [ ] 使用标准解析器验证 GPR 语法和 gene ID；
- [ ] 将暂不满足正式门槛的关系保存在 `proposed_gpr`，不写入 `final_gpr`；
- [ ] 无基因反应区分 spontaneous、diffusion、exchange、biomass、gap-fill 和 unresolved enzyme。

### 7.3 推荐工具

- DIAMOND/BLAST、OrthoFinder；
- KOfam、eggNOG、InterPro 证据；
- COBRApy GPR 解析；
- 自定义规则脚本生成和验证 Boolean AST。

### 7.4 可选组学增强

- 全长转录组：修正融合、断裂和剪接问题；
- RNA-seq：支持复合体亚基共同表达，但不能证明物理复合体；
- 蛋白质组：支持蛋白存在；
- 蛋白互作、复合体实验或文献：确认 `AND` 关系；
- 结构比对：辅助远缘同源功能判断。

### 7.5 产出

- `gene_reaction_evidence.tsv`；
- `gpr_decisions.tsv`，同时包含 `proposed_gpr` 和 `final_gpr`；
- `unresolved_gpr.tsv`；
- 带目标物种 gene ID 的草稿模型。

### 7.6 完成标准

- 所有正式 GPR 可解析且 gene ID 存在于冻结基因集合；
- `AND`/`OR` 有明确生物学含义；
- 低可信关系没有因参考模板存在而自动升级。

## 8. 步骤五：区室划分与化学标准化

### 8.1 目标

确定反应发生区室，建立必要运输，并使反应和代谢物在化学上可审计。

### 8.2 操作清单

- [ ] 对全蛋白组运行适合该物种类型的定位与膜拓扑工具；
- [ ] 保存预测标签、概率、模型模式、冲突和未运行分支；
- [ ] 根据定位、参考模型、通路上下文和文献分配反应区室；
- [ ] 为跨区室代谢建立有证据的运输或穿梭反应；
- [ ] 统一代谢物名称、分子式、电荷和公共标识；
- [ ] 统一反应式、质子/水、辅因子、方向和上下界；
- [ ] 使用结构签名识别重复反应，区分区室差异和真正重复；
- [ ] 标记质量/电荷不平衡、泛化聚合物和未知结构代谢物；
- [ ] 不用任意运输反应把相互隔离的区室强行连通。

### 8.3 推荐工具和数据库

- 真核定位：DeepLoc、TargetP、SignalP、WoLF PSORT；
- 膜拓扑：TMbed 或同类工具；
- 模型和 SBML：COBRApy、libSBML；
- 化学标准：MetaNetX、ChEBI、Rhea、KEGG、BiGG；
- 可选热力学支持：eQuilibrator，用于方向证据，不替代完整 TFA。

### 8.4 可选组学增强

- 亚细胞蛋白质组：提高定位可信度；
- 分泌蛋白组：支持分泌和胞外酶；
- 亚细胞代谢组：辅助判断区室可达性；
- 免疫定位或荧光定位：可直接验证关键酶区室。

### 8.5 产出

- `protein_localization_evidence.tsv`；
- `reaction_compartment_decisions.tsv`；
- `transport_reaction_registry.tsv`；
- `reaction_chemistry_audit.tsv`；
- 化学和区室标准化后的模型。

### 8.6 完成标准

- 区室和运输形成可解释的拓扑；
- 所有活跃普通反应完成质量/电荷检查，例外项有明确原因；
- 定位冲突被保留，不把预测概率写成实验事实。

## 9. 步骤六：全局通路评估和证据约束补全

### 9.1 目标

系统检查主要代谢模块是否覆盖，修复有证据的遗漏，而不是把所有常见通路强行补齐。

### 9.2 必查模块

- 中心碳代谢、TCA、呼吸和能量代谢；
- 氨基酸合成与降解；
- 核苷酸代谢；
- 脂肪酸、膜脂和储存脂质代谢；
- 辅因子、维生素和金属离子代谢；
- 氮、硫和磷代谢；
- 细胞壁、膜或物种特异结构组分；
- 生物量前体合成；
- 底物摄取、产物分泌和跨区室运输。

### 9.3 操作清单

- [ ] 将模型反应映射到 KEGG/MetaCyc/Rhea 通路；
- [ ] 计算各主要通路的反应、基因和区室覆盖；
- [ ] 查找 blocked reaction、dead-end metabolite、orphan 和通路断点；
- [ ] 判断断点来自注释遗漏、标识冲突、化学错误、定位错误、运输缺失或天然缺失；
- [ ] 回查全蛋白注释和参考模型外候选；
- [ ] 对候选补反应执行基因、反应存在、化学、方向、区室和网络安全审查；
- [ ] 自动 gap-filling 先生成候选，并记录目标任务、最小补集和替代解；
- [ ] 对有独立表型支持且通过化学、方向、区室和网络安全检查的最小补全，可标记为 `active_with_declared_gap`；
- [ ] 低可信拓扑补全不虚构目标基因或 GPR，不进入 high-confidence，也不自动进入 ecGSMM 酶容量解释；
- [ ] 对研究目标相关通路进行可选的深度人工精修；
- [ ] 对无法支持的常见通路保留“物种可能缺失”，不强制补齐。

### 9.4 推荐工具和数据库

- KEGG、MetaCyc、Rhea、MetaNetX；
- COBRApy、RAVEN gap-filling；
- Escher 或 Cytoscape 用于通路和断点可视化；
- 自定义代谢任务与反应证据评分脚本。

### 9.5 可选组学增强

- 培养基利用和营养缺陷实验：验证摄取与生物合成能力；
- 非靶向代谢组：提供代谢物存在候选；
- 靶向代谢组和脂质组：验证关键或物种特异通路；
- `13C` 示踪：区分替代路径和中心碳方向；
- 酶活实验：确认关键 orphan 或低同源反应。

检测到代谢物不等于证明某条具体反应存在；代谢组应与基因、方向和区室证据联合使用。

### 9.6 产出

- `pathway_coverage.tsv`；
- `network_gap_registry.tsv`；
- `accepted_reactions.tsv`；
- `rejected_or_deferred_reactions.tsv`；
- `gapfill_candidates.tsv`；
- 补全后的完整知识模型。

### 9.7 完成标准

- 全部主要代谢模块均被检查并有覆盖状态；
- 新增反应都有证据和裁决记录；
- 仅为追求生长或得分、且没有表型或其他支持的 gap-filling 不进入 simulation-ready 模型；
- 有表型支持的低可信拓扑补全可以进入 simulation-ready，但证据等级、空 GPR 和适用范围必须保留；
- 研究目标专项精修与全局网络完整性分开报告。

## 10. 步骤七：生物量、培养基与模型验证

### 10.1 目标

建立可解释的生物量和培养条件，验证模型在化学、拓扑和生物学任务上可用，并发布基础 GSMM。

### 10.2 操作清单

- [ ] 构建或选择蛋白、RNA、DNA、脂质、糖、细胞壁和辅因子等生物量组分；
- [ ] 统一生物量系数的质量和单位基准；
- [ ] 有条件时分别建立生长阶段或培养条件特异的生物量配置；
- [ ] 定义 GAM、NGAM，并说明实测、文献或暂定来源；
- [ ] 将真实培养基映射到交换反应，设置默认上下界；
- [ ] 验证无碳、无氮或无磷负对照不能生长；
- [ ] 验证所有生物量前体和关键代谢任务；
- [ ] 检查无底物 ATP、NAD(P)H、质子梯度和碳/氮生成；
- [ ] 检查 blocked、dead-end、重复反应和计量循环；
- [ ] 运行 FBA，并在多解问题上使用 FVA 或采样；
- [ ] 运行 SBML round-trip 和 MEMOTE；
- [ ] 保存失败任务，不用无证据补反应掩盖失败。

### 10.3 推荐工具

- COBRApy：FBA、FVA、gap 检查和模型操作；
- MEMOTE：标准化质量报告；
- libSBML：SBML Level 3 FBC 读写验证；
- BOFdat：有相应实验数据时辅助生物量构建；
- 自定义代谢任务和能量循环测试。

### 10.4 可选组学和实验增强

- 宏量生物量组成：蛋白、RNA、DNA、糖、灰分和总脂；
- 脂质组：脂质类别和脂肪酸链组成；
- 生长曲线和细胞干重；
- 底物摄取、氧气摄取和产物分泌速率；
- 多碳源/氮源利用实验；
- 基因敲除或必需性实验；
- `13C`-MFA：验证中心碳反应组和内部通量。

### 10.5 建议发布层

1. Full GENRE：保存全部可追溯代谢知识，包括未激活候选；
2. Simulation-ready GEM：只保留或激活通过化学、方向和网络安全检查的反应；
3. High-confidence subset：可选，只保留证据最强反应，不用 gap-filling 掩盖能力缺失。

### 10.6 产出

- canonical SBML Level 3 FBC；
- 可选 JSON/MAT 派生格式；
- 生物量反应、培养基和交换边界配置；
- 代谢任务、能量安全、SBML round-trip 和 MEMOTE 报告；
- 反应、代谢物、基因、GPR 和证据账本；
- 构建脚本、环境和 manifest。

### 10.7 完成标准

- 模型能在至少一个有证据的培养条件下完成预期任务；
- 负对照和能量安全检查通过；
- SBML 可稳定往返读取；
- 所有发布文件与输入、脚本和参数哈希绑定；
- MEMOTE 作为工程指标报告，但不替代生物学验证。

## 11. 第一阶段交付给 ecGSMM 的接口

第一阶段不要求解决全部酶参数问题，但必须把第二阶段需要的基础信息保存完整：

| 交付物 | 最低字段或要求 |
| --- | --- |
| 基础 GSMM | canonical SBML、模型版本和哈希 |
| 蛋白组 | gene ID、protein ID、sequence、sequence SHA-256 |
| GPR | reaction ID、final GPR、proposed GPR、证据和状态 |
| EC 注释 | reaction EC、gene/protein EC 候选、来源和冲突 |
| 区室 | gene/protein 定位证据、reaction compartment 和冲突 |
| 反应分类 | enzymatic、transport、spontaneous、exchange、demand、biomass 等 |
| 未决表 | gene model、GPR、EC、复合体、定位和参数化风险 |

EC 不完整、定位预测冲突或部分基因暂不适合参数化，不会自动否定基础 GSMM。若第二阶段发现的是错误反应、错误 GPR、错误区室或缺失运输，则必须反馈修订基础 GSMM；仅影响分子量、`kcat` 或蛋白资源分配的问题留在 ecGSMM 阶段处理。

## 12. 可供智能体执行的最终检查清单

- [ ] 输入文件、版本、许可证和哈希齐全；
- [ ] 基因组结构注释已生成或完成审计，genome/GFF/CDS/protein 对照完成；
- [ ] 全蛋白多源功能重注释完成，原始注释、失败和无命中状态明确；
- [ ] EC 编号由多类工具生成候选并按冻结规则综合评分；
- [ ] 参考模型经过质量和适用范围审计；
- [ ] 候选反应未由多模型直接拼接得到；
- [ ] 正式 GPR 使用目标物种 gene ID 且 Boolean 逻辑可解析；
- [ ] 区室、运输、反应式、方向、分子式和电荷完成审查；
- [ ] 所有主要代谢模块完成覆盖评估；
- [ ] gap-filling 反应具有独立账本和证据状态；
- [ ] 生物量、培养基、交换反应和维护能来源明确；
- [ ] FBA、负对照、能量安全、代谢任务、SBML 和 MEMOTE 完成；
- [ ] Full、simulation-ready 和可选 high-confidence 层边界清楚；
- [ ] 第一阶段交接包足以进入 ecGSMM 协议；
- [ ] 所有失败项和不确定性均被报告，没有静默猜测。

## 13. 未来沉淀为 Skill 时的模块边界

本协议可以直接拆为七个独立 skill/workflow 模块：

```text
gsmm-intake-structure
  输入：genome + optional GFF/GTF/CDS/protein/RNA/protein evidence
  输出：结构注释 + 冻结序列集 + ID map + QC

gsmm-annotate
  输入：protein set + original annotations + versioned databases
  输出：multi-source functional reannotation evidence

gsmm-scaffold
  输入：annotation evidence + reference models
  输出：candidate reaction scaffold

gsmm-gpr
  输入：candidate scaffold + gene evidence
  输出：proposed/final GPR + unresolved ledger

gsmm-standardize
  输入：draft model + localization + chemistry references
  输出：compartmentalized and standardized draft

gsmm-complete
  输入：standardized draft + pathway blueprints + phenotypes
  输出：accepted/candidate/rejected reaction decisions

gsmm-validate
  输入：completed model + biomass + medium + tasks
  输出：release GSMM + QA + Stage-2 handoff bundle
```

每个模块必须能够从标准输入独立重跑，输出机器可读表、manifest、失败项和人工决定。可选组学缺失时不应伪造结果；模块可以 `PASS_WITH_DECLARED_GAPS` 结束，并将降低的证据等级传递到下游。

## 14. iHX308 v0.2 的实际步骤对照

本协议的七个主步骤与 iHX308 从原始数据到 v0.2 的实际建设过程一一对应：

| 通用步骤 | iHX308 实际执行内容 | 主要证据或产物 |
| --- | --- | --- |
| 1. 输入与结构注释审计 | 审计已有 genome、GFF、CDS 和 9,326 条蛋白；未从头重跑结构注释 | [基因组接收报告](../../reports/hx308-genome-intake/summary.md) |
| 2. 多源功能重注释 | 因原始功能覆盖不足，对全蛋白组整合 KOfam、eggNOG、Swiss-Prot、InterPro/Pfam 和转运证据 | [代谢功能注释报告](../../reports/hx308-metabolic-annotation/README.md) |
| 3. 多参考代谢骨架 | 以 iVS1191、iCS1079、iCY1170_DHA 为核心，并在 v0.2 冻结更广参考模型库 | [参考模型登记](../../reports/hx308-reference-models/README.md) |
| 4. HX-308 GPR 重建 | 使用同源、OrthoFinder、KO/EC、结构域和脂质专项人工裁决重建目标物种 GPR | [多模型 GPR 报告](../../reports/hx308-gpr/multimodel/README.md) |
| 5. 区室与化学标准化 | 完成 WoLF PSORT/TMbed 与 DeepLoc、TargetP、SignalP 证据；修复或隔离化学不确定反应，拆分 Full 与 simulation-ready | [v0.2 定位报告](../../reports/hx308-v02-localization/README.md) |
| 6. 全局与重点通路补全 | 在全局网络审查基础上精修脂质、萜类和过氧化物酶体 β-氧化；新增 27 条守恒 PBOX 反应并复用 3 条已有反应 | [网络裁决报告](../../reports/hx308-v02-network-curation/README.md) |
| 7. 培养基与模型验证 | 冻结 42-exchange 默认培养基，Full/simulation-ready 通过 17/17 任务、能量安全和 SBML round-trip；simulation-ready MEMOTE 为约 0.9137 | [v0.2 模型与说明](../../models/hx308/stage1/v0.2/README.md) |

iHX308 v0.2 的 `RELEASE_READY` 表示基础 GSMM 的化学、拓扑和技术 QA 已完成，不表示已经获得 HX-308 实测生物量组成、产率拟合或酶容量验证。上述未完成实验属于基础模型后续精修或第二阶段 ecGSMM，不构成新增的第八个主步骤。
