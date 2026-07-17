# Stage 1：HX-308 株系特异代谢骨架与高完整度 GPR 构建

> 文档状态：全面草图已生成、发布验收未完成（living protocol）
> 阶段目标：`iHX308-GEM v0.1` 的基因—蛋白—反应骨架
> 首次建立：2026-07-16
> 适用范围：HX-308 基因组版本、全蛋白代谢注释、区室、转运、反应、GPR、首版 SBML/FBC 与基础 QA
> 不在本阶段：条件转录组约束、酶容量/`kcat`、动态发酵、ATAC/CAGE 调控层

## 1. 阶段问题与验收定义

Stage 1 的核心问题不是“能否生成一个会生长的模型”，而是：能否为 HX-308 尽可能完整地建立可审计的 `gene → protein/domain/complex → compartment → biochemical reaction` 证据链，并避免参考模型、自动 KO、gap filling 或单一表达条件造成系统性漏注释和错误 GPR。

本阶段完成时应同时交付：

1. 冻结且可复现的基因组、GFF、CDS、蛋白和 gene/transcript/protein ID 对照；
2. 全部 9,326 条蛋白的多来源功能、结构域、定位、膜拓扑和同源证据；
3. 每个代谢反应的候选基因、GPR 逻辑、区室、方向、化学式和证据等级；
4. PUFA synthase、I 型 FAS、ELO/DES、TAG/膜脂、脂解和 β-氧化的专项人工审校；
5. 无基因反应、冲突、假基因/片段、gap filling、方向修订和排除项的独立 ledger；
6. 可读写的 SBML Level 3 FBC 模型、反应/GPR 表、代谢任务和 QA 报告；
7. 本文档记录的实际输入、版本、命令、判定规则、结果和限制，使论文 Methods 与模型版本可以逐项对应。

“领先已有裂殖壶菌/破囊壶菌模型”不以反应数或基因数最大为目标，而以证据覆盖、GPR 正确性、脂质化学分辨率、区室一致性、可追溯性和独立验证优于旧模型为目标。

## 2. 固定原则

### 2.1 高召回草图、证据分级与高精度子集分离

所有蛋白接受同样的全蛋白搜索，不因已有注释、没有 KO、低表达或参考模型没有对应反应而跳过。按照 [Thiele & Palsson Nature Protocol（2010）](https://doi.org/10.1038/nprot.2009.203) 的常规重建顺序，Stage 1 draft 首先由 genome annotation、EC/KO、biochemical databases 和近缘模板生成 genome-encoded metabolic function 集合；sequence/genome/SEED-style annotation 本身可以构成 confidence 2 证据，草图允许存在后续需要人工删除或修订的 false positives，同时也承认仍可能漏反应。出版社正文及两份补充材料的本地来源、许可、校验和和访问日期记录在 `references/gsmm_method_library.tsv`，本文不是凭二手综述转述协议。

因此项目交付三个不混淆的角色，但当前冻结版只有两个 SBML 内容状态：

1. `full reconstruction draft`：所有能由 KO/EC、可靠同源或参考 GPR 映射到明确反应的条目均进入，并记录 confidence、证据来源和 review state；
2. `simulation-ready model`：用于 FBA、任务和 MEMOTE 的主文件。当前冻结版在 materialization 阶段已经把未解析 generic chemistry、质量/电荷不平衡、代谢物身份冲突和非物理通量风险反应零封，因此它与 full-reconstruction SBML companion 的化学计量、bounds、GPR 和 reaction annotations 完全相同，只是 model ID/name 与交付角色不同；full 的额外候选知识存在 ledgers 中，不伪装为第三套 SBML 内容；
3. `high-confidence curated subset`：多来源一致、结构域/区室/GPR 已充分复核的 A/B 条目，用于敏感预测和评估，而不是完整网络的入模下限。

不能再用高置信核心层的门禁卡住常规 draft。证据较弱但有标准映射的反应应进入主重建并带低置信标记；只有化学尚不可计算的条目需要在同一知识库中保留但暂时 `simulation_active=false`。

### 2.2 参考模型不是注释边界

`iVS1191`、`iCY1170_DHA`、`iCS1079` 和后续可用的近缘模型只提供反应、区室、代谢物和已审校 GPR 候选。反应迁移必须有 HX-308 证据，不能把参考物种 gene ID 替换成 HX-308 gene ID 后直接视为新模型。

### 2.3 GPR 是生物化学逻辑

- `AND`：所有亚基共同构成必需复合体，或同一产物反应明确要求多个基因产物；
- `OR`：不同基因产物可独立催化同一底物、方向和区室的同一反应；
- 多功能/融合蛋白：一个 gene 可支持多个反应，但需结构域和催化位点证据；
- 基因分裂/组装片段：先标为候选组合，不在没有结构证据时强行写 `AND`；
- 泛家族注释：只生成候选，不能自动推断底物特异反应；
- spontaneous、exchange、demand 和确有文献依据的非酶反应可无 GPR，其理由单列。

GPR 只表示能直接完成该反应的催化蛋白/必需复合体。PPTase、Fe–S 装配、血红素/黄素/硫辛酸成熟、蛋白导入、伴侣蛋白、电子传递伙伴和转录调控因子不应仅因“对活性必需”就全部塞进同一 `AND`。它们进入独立的 `enzyme_dependency`/辅因子成熟 ledger；只有构成反应催化复合体或按模型表示明确共同催化时才进入 GPR。

对去饱和酶，融合的 cytochrome b5 domain 属于同一蛋白架构；独立 cytochrome b5 与 cytochrome-b5 reductase 则先作为 electron-transfer dependency，除非有证据证明某一固定伙伴与该反应一一对应。对 PUFA synthase，ORF-A/B/C 是候选催化复合体；负责多个 ACP 磷酸泛酰巯基乙胺化的 PPTase 单列为 enzyme-activation dependency，必要时用独立 holo-ACP activation reaction 表示。

### 2.4 缺失证据不等于不存在

无 KO、低于 profile 阈值、通路不闭合或参考模型没有反应，均不能作为删除关键候选的唯一理由。反之，模型需要的缺口也不能作为创建无基因反应或虚构 GPR 的证据。

## 3. 输入与版本冻结

### 3.1 当前固定输入

| 输入 | 当前状态 | Stage 1 用途 |
| --- | --- | --- |
| `HX.308.fasta` | 21 contigs，39,968,085 bp | 基因组坐标、序列与组装边界 |
| `HX.308.gff` | 9,326 mRNA/CDS | gene/CDS 结构与重译 |
| `HX.308.cds` | 9,326 条 | CDS 一致性和异常诊断 |
| `HX.308.pep` | 9,326 条 | 全部序列驱动注释、定位和 GPR |
| `HX.308.AnnoSummary.xls` | 旧供应方注释 | Pfam/GO/TCDB/EC 等历史证据，不作真值 |
| `Gene.Description.Anotation.xls` | 增强注释；与 GFF 坐标/ID 完全一致 | KO、GO、KOG、NR、Swiss-Prot 补充证据 |

每个文件的大小、SHA-256、来源、接收日期和状态记录在 `config/hx308_genome_inputs.tsv`。原始文件只读且不纳入 Git；所有派生结果必须由脚本重建。

### 3.2 已知序列例外

`A6800` 位于短读长组装 contig 边界、存在重译移码并呈转座相关注释。它仍参加全蛋白搜索并保留全部证据，但在基因结构修正前不自动进入代谢 GPR。

当前 21 条 contig 的 GC 均约 56.5%–57.2%，长度 0.58–4.11 Mb，没有明显的小型线粒体 contig；注释中可见许多核编码呼吸链/装配蛋白，但未确认经典线粒体基因组编码的 `cox1/cox2/cox3/cob/atp6/8/9/nad1–6/4L` 完整集合。因此 mitochondrial genome 缺失或未注释是 Stage 1 的高优先级完整性风险。呼吸链复合体 GPR 在找到同株线粒体序列前不得伪装成“核基因完整”；应从三代组装或原始 reads 恢复 organellar contig，并建立 nuclear + mitochondrial gene namespace。

### 3.3 后续基因版本更新

三代全长转录组到位后不得直接覆盖 Stage 1 基因集。应建立 `stage1_gene_id → revised_transcript/protein_id` 迁移表，重跑受影响蛋白的同源、结构域、定位、分子量和 GPR，再发布新的 Stage 1 小版本。

## 4. 实际构建工作流

### 4.1 基因组—GFF—CDS—蛋白一致性审计

检查项目包括：FASTA ID 唯一性、contig 长度、GFF 坐标与链方向、CDS phase、拼接后 CDS、起止密码子、内部终止、重译蛋白一致性、蛋白长度、异常基因和 contig 边界。审计脚本及报告位于 `src/gsmm/intake/`、`scripts/` 和 `reports/hx308-genome-intake/`。

当前结果：21 条 contig 均只含标准碱基；9,326 个 mRNA、CDS 和蛋白 ID 一一对应；9,325 条可按当前 GFF 正确重译；`A6800` 单列。

### 4.2 供应方注释规范化与冲突保留

两张注释表不互相覆盖，而是拆成 gene–identifier–source 证据。当前增强表有 3,623 个 KO 基因、2,204 个唯一 KO；旧表有 1,569 个 KO 基因、1,246 个唯一 KO；并集为 3,894 个基因、2,477 个 KO。142 个基因存在不相交 KO 冲突，均保留待独立证据裁决。

### 4.3 全蛋白 KO 重注释

使用 KOfam `2026-06-01`、KofamScan `1.3.0`、KEGG release `118.0` 和全部真核 profile，对 9,326 条蛋白全量搜索，以每个 KO 的自适应阈值接受命中。当前得到 2,932 个 accepted gene–KO 对、2,823 个有 KO 的基因和 2,355 个唯一 KO；其中 617 个基因在两张供应方表均无 KO，由 KOfam 新增。

三来源并集当前有 4,945 个 gene–KO 对、4,511 个有 KO 的基因和 3,085 个唯一 KO。KO 仅用于候选生成；一个 KO 对多个反应、底物不明确、复合体和区室仍需后续判定。

### 4.4 独立直系同源与功能注释

使用稳定版 eggNOG-mapper `2.1.15` 对全部 9,326 条蛋白运行 DIAMOND-based orthology。保存 seed orthologue、taxonomic scope、description、preferred name、GO、EC、KO、pathway、module、reaction、CAZy、BiGG reaction 和 Pfam transfer 字段。eggNOG 的 Pfam 字段是同源转移证据，不替代真实 domain scan。

对没有 KO、供应方/KOfam 冲突、巨型多结构域蛋白、转运蛋白和脂质候选另外执行 curated near-neighbour/Swiss-Prot/论文补充序列的靶向同源检索，记录 identity、query/subject coverage、e-value、alignment length、best/reciprocal status 和潜在 split/fusion。

当前 UniProtKB/Swiss-Prot `2026_02`（575,503 reviewed proteins）用 DIAMOND `2.2.4` very-sensitive iterative 模式完成全部 9,326 条查询，共 21,648 alignments、5,968 个有 reviewed hit 的 HX-308 genes。供应方原来只有 1,853 个 Swiss-Prot accession；本轮新增 4,115 个 genes，其中 870 个为 strong/remote-full-length。最佳命中分为 strong 1,305、remote-full 700、partial/fusion 2,044、weak 1,919。`partial/fusion` 只表示需要覆盖/基因模型审计，不直接判错误；2,044 条单列供结构域、GFF 和近缘参考分层优先级复核。

蛋白语言模型/深度学习 EC 预测可作为最后一层高召回证据，优先用于传统方法仍 unresolved 且长度满足模型要求的蛋白。候选工具必须冻结代码、权重、训练数据库和许可，并验证是否先区分 enzyme/non-enzyme、是否强制给每个输入一个 EC、长度截断、多功能蛋白和训练集近邻泄漏。CLEAN 等模型会给非酶蛋白也分配 EC，因此 ML-only 结果一律为 `C_candidate`，不得单独创建反应；只有与结构域、催化位点、同源、化学和区室至少一个独立维度一致时才升级。

本轮实际执行的是 DeepECtransformer v1.0 官方 Swiss-Prot-enzyme **同源 fallback**，不是其神经网络推理：按官方 ≥50% identity、≥75% query coverage 规则覆盖 420 个 HX-308 genes/474 个 EC calls，经 Rhea/KEGG 展开为 595 条证据。最初提出的 4-gene/3-reaction confidence-2 增量经 simulation state、复合体完整性和定位复核后，只有 2 个新同工酶基因进入 2 个活跃反应的 provisional GPR；R01836 因不完整复合体保持零封、空正式 GPR，并保留 4 个候选基因；另有 63 个新参考外反应只进入 chemistry-review 候选表。A1181 与线粒体 R00515 的定位冲突已阻断后续酶约束参数化。ProteInfer 已固定代码、EC-only 权重和 Python 3.7/TensorFlow 1.15 环境，但全蛋白 CPU 推理在 0/146 batches 时按时间上限终止，因此没有声称任何 ProteInfer prediction；DeepECtransformer 完整 DL 受许可和旧运行环境阻断；CLEAN、Mantis、PRIAM、EFICAz 和 gapseq 经论文、官方代码、许可和物种范围评估后未作为本轮结果。未运行的方法不得写成已完成注释。

### 4.5 蛋白结构域、催化位点与巨型蛋白架构

使用 Pfam `38.2` + HMMER `3.4` 的真实 profile scan，并根据需要使用 InterProScan `5.78-109.0` / InterPro `109.0` 复核 Pfam、PANTHER、Gene3D、SUPERFAMILY、CDD、PROSITE 等成员库。所有 domain 保存蛋白坐标、HMM 坐标、independent E-value、score 和阈值类型。

对以下类别必须审查结构域顺序而非仅统计 domain 存在：PUFA synthase ORF-A/B/C、type I FAS/PKS、NRPS-like、大型氧化还原酶、ABC transporter、呼吸链复合物、多功能 β-氧化蛋白和可能的基因融合/分裂。

催化位点/基序用于支持或否定具体功能，但不得单独创建反应。结构域丢失需区分真实生物学缺失、远缘导致 profile 不命中、GFF/CDS 错误和短读长组装断裂。

当前 Pfam 38.2 定向扫描覆盖 51 个脂质优先蛋白：50 个蛋白检出结构域，共 124 个 gathering-threshold domain hits。`A1592/ORF-A` 恢复 KS、MAT、9 个 ACP、KR 和 PKS-like DH；`A1117/ORF-C` 恢复两个 FabA-like DH。`A1593/ORF-B` 检出 KS + KS-like CLF 候选，但 AT/ER 没有被 Pfam gathering threshold 直接恢复；`A1117` 的末端 ER 也未被 Pfam 直接恢复，需结合全长同源、InterPro 和催化位点判定。`A3492` 检出 12 个 FAS-related domains，支持复杂融合/多功能架构。`A5946` 只有 1,634–1,895 aa 区段检出 FA desaturase，与疑似错误融合一致；新增的 `A4585` 同时检出 AASDHPPT_N 与 ACPS，支持其作为 Pfa 的 phosphopantetheinylation 激活依赖，而不是产物反应 GPR 中的第四个催化亚基。

同一批 51 个蛋白已用 InterProScan 5.78-109.0 的全部可用成员库完成独立复核：51/51 有成员库命中，累计 588 条匹配、176 个唯一 signature、100 个唯一 InterPro entry，49 个蛋白带 GO 术语。该结果用于结构域架构和基因模型审计，不单独创建反应或 GPR。

全部 9,326 个冻结蛋白也已完成 selected-member-database InterProScan：8,788 个蛋白至少有一条成员库命中，7,600 个蛋白有 InterPro entry，6,354 个蛋白有 GO 术语；共保留 93,161 条 matches、12,728 个唯一 signature accession 和 7,580 个唯一 InterPro accession。538 个未命中蛋白仍保留在全蛋白候选空间，不因本次无结构域命中而删除。

### 4.6 亚细胞定位、信号肽与膜拓扑

真核 GEM 至少考虑 extracellular、cytosol、mitochondrion、peroxisome、ER；vacuole、Golgi、lipid droplet 等只有在反应和证据需要时加入。

当前开放可部署主线为 WoLF PSORT + TMbed，并保存多预测冲突。DeepLoc 2.1、TargetP 2.0、SignalP 6.0 和 DeepTMHMM 因 DTU/BioLib 学术许可或账户条款，不绕过许可自动下载；用户取得许可后作为高价值复核层接入。超长蛋白切块推理的结果必须标记低置信，不能把片段拓扑直接解释为整蛋白跨膜结构。

定位证据按以下优先级组合：实验/curated near-neighbour > 明确 targeting peptide + 多工具一致 > 单工具预测 > 参考模型转移。ER 膜去饱和酶、线粒体代谢、过氧化物酶体 β-氧化和跨膜运输必须单独人工复核。

### 4.7 反应候选与化学标准化

反应来源并行使用 KEGG、Rhea、ModelSEED、MetaCyc/可合法访问证据、高质量参考模型和文献。优先把代谢物映射到 ChEBI、MetaNetX、KEGG、BiGG/ModelSEED 交叉 ID；保留名称、式、净电荷、质子化状态、区室和映射置信度。

每条候选反应至少包含：reaction ID、equation、reversibility、compartment、EC/KO/Rhea/MetaCyc/KEGG/ModelSEED ID、gene candidates、proposed GPR、evidence sources、confidence、decision、curator 和 notes。

方向判定顺序为：生化机制/curated 数据库 > conditional thermodynamics > 高质量参考模型 > 网络需求。eQuilibrator 只作为给定 pH、ionic strength、Mg²⁺ 和浓度范围下的方向证据；不能用标准生成自由能替代实际条件，也不能估计没有可靠化合物映射的反应。

### 4.8 转运反应

通过 TCDB/TranSyT/Rhea transport、近缘 reviewed transporter、TMbed/拓扑和细胞器定位组合召回。每条转运必须明确膜、底物、机制、耦联物、方向、亚基组成和 GPR。只知道 TC family 时保留 family-level candidate，不自动创建特定底物反应。

培养基可生长表型用于验证交换和必要转运，但“培养基里有该成分且能生长”不能证明某一个 transporter gene。

当前 TCDB/TMbed/WoLF PSORT 可执行审计覆盖 297 个 exact-accession candidates：107 个基因已在活跃正式 GPR 中，103 个有 TMbed 膜拓扑；47 个 topology-supported、尚未入正式层的基因进入本地 TranSyT 优先队列，另有 47 个 primary-active/ATPase 复合体候选需解析亚基。13 条 incomplete-complex template records（12 clusters）保留为 blank-GPR repair items，没有把缺失 `AND` leaf 改成 `OR`。TranSyT 源码已冻结，但本地 runner 依赖 Maven/Java 11 和服务端组件，且未获授权向网页服务上传 HX 序列，因此本轮实际自动接受的新 transport/complex GPR 均为 0。

### 4.9 多模板反应迁移

优先用近缘、高质量和人工审校模型生成候选，再用 HX-308 证据决定是否迁移。模型间比较必须统一 metabolite/reaction ID 后进行，分别记录：共同反应、近缘特有、HX-308 序列支持但模板缺失、模板有而 HX-308 无证据、无基因反应和反应定义冲突。

旧 SBML 先转换和验证再使用。当前 `iCY1170_DHA` 官方补充文件含旧式/非法 SBML ID，COBRApy 0.31.1 无法无损直接读取，因此它只能经可追溯的解析/修复层提供候选，不能成为直接运行的底模。

在原有 HX-308/Aurli1 全蛋白 RBH 之外，本轮实际运行 OrthoFinder 3.1.5 的两蛋白组 orthogroup/paralog rescue。它把高召回模板层从 1,644 增至 1,657 个 HX genes，并使有 draft GPR 的反应簇从 2,347 增至 2,349；175 条模板反应记录获得额外 isoenzyme 候选。两物种运行只用于 pairwise orthology/paralog 证据，不用于声称可靠的物种树；所有新增仍为 confidence 2、`curated_flag=false`，且 114 条人工脂质 GPR 不变。RAVEN 2.11.2、merlin4、OMA 2.7、MetaDraft 0.9.5 已按主论文/官方实现评估，但分别因 MATLAB/模板序列/多物种 HOG/交互依赖等边界未运行，不能当作独立重建结果。

### 4.10 GPR 证据融合与分级

每个 gene–reaction 候选计算并保存独立证据维度，不用单一总分掩盖冲突：

| 维度 | 代表证据 |
| --- | --- |
| sequence | curated/near-neighbour orthology、identity、双向 coverage、e-value |
| function | experimental annotation、EC、KO、eggNOG、Swiss-Prot、GO |
| architecture | Pfam/InterPro domain、顺序、催化位点、融合/分裂 |
| chemistry | 底物、产物、辅因子、机制、元素/电荷平衡 |
| localization | experimental/curated localization、targeting、TM/topology |
| complex | 亚基组成、stoichiometry、`AND/OR` 依据 |
| context | synteny、pathway neighbourhood、近缘保守性 |
| phenotype | 生长/不生长、营养需求、产物谱、扰动证据 |
| omics support | RNA/protein presence；只作支持，不以低表达删除底模 |

另建 reaction-independent protein roles：`catalytic`, `complex_subunit`, `electron_transfer_partner`, `cofactor_maturation`, `enzyme_activation`, `organelle_import`, `assembly_chaperone`, `regulatory`。只有前两类默认进入 GPR，其余类用于解释缺失活性、设计扰动和后续酶约束，避免把广泛共享的辅助蛋白错误写成大量反应的 `AND`。

项目同时保存 Nature Protocol 0–4 confidence 与本项目证据等级。前者允许 sequence annotation 为 2、modeling hypothesis 为 1；后者描述人工审校成熟度：

- `A_curated`：HX-308/近缘实验或高覆盖 curated orthologue，结构/底物/区室/GPR/化学一致；
- `B_supported`：至少两个独立证据维度一致，无强冲突；
- `C_candidate`：家族/KO/模板支持，但底物、区室或复合体未解决；
- `D_gapfill`：仅为完成明确代谢任务而加入，无可靠 gene；
- `X_rejected`：有可复核的排除理由，如错误底物、缺失关键位点、定位冲突或序列伪影。

`C_candidate` 若已有明确、可计算且平衡的反应化学，并由 KO/EC/同源/参考 GPR 中至少一种标准序列证据支持，可以进入 `full reconstruction draft`，通常对应 confidence 2；它不因此升级为 A/B curated。generic substrate、代谢物 identity conflict、质量/电荷未解或复合体缺叶的反应也进入重建知识库，但默认 `simulation_active=false`，直到修复。`D_gapfill` 必须最小化、加惩罚并与真正 GPR 分开统计。

账本严格区分 `proposed_gpr` 与 `final_gpr`：前者是模板/同源提出的待裁定规则，后者只有在与对应 SBML 正式 GPR 规范化后完全一致时才允许非空。任何 `simulation_active=false` 反应必须同时满足零上下界和空正式 GPR，其候选基因聚合到 `hx308.candidate_gene_ids`；不完整复合体及 processive Pfa/PKS 粒度冲突只保留候选基因，不保存可能被误用的 OR Boolean。覆盖表分别报告 curated/adjudicated active、provisional active、disabled candidate 和 unresolved/nonenzymatic 状态。

### 4.11 脂质和 PUFA 专项加严

脂质专项策略由 `docs/research/hx308-lipid-gpr-policy.md` 和 `config/hx308_gpr_evidence_policy.tsv` 约束。

当前 PUFA synthase 核心候选为 `A1592/ORF-A`、`A1593/ORF-B`、`A1117/ORF-C`。初始复合体规则为：

```text
A1592 and A1593 and A1117
```

`A1592/PfaA` 当前 2,876-aa 模型对近缘 PfaA 为 93.1% identity 且双方全长覆盖；蛋白可完整回贴三个供应方 CDS 外显子，Pfam 检出 KS/MAT、9 个 ACP、KR 和 DH 区域，分类为 `confirmed_complete`。

仅比较人工审校 ATCC 26185 蛋白时，`A1593/PfaB`（当前 2,045 aa）与 `A1117/PfaC`（当前 1,502 aa）看似可得到高覆盖；但进一步把 2025 近缘全长参考回贴 HX-308 基因组后发现了可恢复的 N 端外显子，因此二者均升级为 `likely_truncated_gene_model`：`A1593_reannotated_candidate` 为 2,535 aa，含 6 个外显子、5 个 `GT-AG` 内含子、无内部终止，与近缘 PfaB 双向全覆盖；InterPro 109.0 在修正模型中检出 PANTHER `OMEGA-3 PUFA SYNTHASE PFAB-RELATED`、两套 KS、acyl-transferase superfamily 和 PfaD-like C 端。`A1117_reannotated_candidate_minus_G_at_132498` 为 1,758 aa，但依赖删除 `Contig13:132498` 的一个额外 `G`；InterPro 检出两套 FabA-like DH 和 PfaD-family C 端。两条候选只进入审计和 GPR 证据层，不覆盖供应方原始文件；正式发布前必须用短读段、三代组装和转录剪接共同确认。尤其 A1117 候选在单碱基确认前不得用于 MW、`kcat` 或蛋白成本。

预期架构仍为：ORF-A 为 `KS_A–MAT–多 ACP–KR–DH_PKS`；ORF-B 为 `KS_B–CLF–AT–ER`；ORF-C 为 tandem FabA-like `DH` + `ER_C`。基因模型不完整不会导致相应关键 GPR 被删除。

`A3492` 是已确认完整的 4,075-aa 单链 type-I FAS：连续出现 SAT、Fas1/β-like helical、DH、AT、双 ACP、KR、KS 和末端 PPTase。若化学上拆成多个机制反应，每条 GPR 均为 `A3492`，不能照搬普通真菌并虚构 `alpha and beta`。`A2597` 是冲突的 PKS/FAS-like 候选，保留但不自动定案。`A5946` 当前 1,923-aa 模型分类为 `likely_false_fusion`；独立的 439-aa `A5946_delta5DES_split_candidate` 同时含 Cyt-b5 与 FA_desaturase 域并与近缘 Δ5DES 100% identity。基础模型以可追溯 split alias 表示 Δ5 去饱和候选，同时保留罕见真实融合和上游 1,484-aa 未解析产物的竞争假设。

PUFA synthase 的独立激活候选为 `A4585`（227 aa）：供应方 Swiss-Prot 指向 Thraustochytrium ATCC 26185 PPTase，供应方与 KOfam 一致给出 `K06133`，Pfam 38.2 同时检出 `AASDHPPT_N/PF22624` 和 `ACPS/PF01648`。它进入 holo-ACP activation/enzyme dependency，不直接作为 `A1592 and A1593 and A1117` 产品级 GPR 的第四个 `AND`。`A3492` 另有自身 C 端 ACPS domain，二者的底物范围需区分。

多模型审计证实此处不能照搬模板：iVS1191 把 78 个 PUFA/PKS 机制步骤统一写成 PfaA/B/C/PPTase 四叶 `AND`，而 iCS1079/iCY1170_DHA 的旧规则可含 15 个叶节点的混合 `AND/OR` 或完全缺 GPR。三套规则只作为冲突证据；HX-308 的产品级复合体、域级机制反应和 holo-ACP 激活反应必须分别决定 GPR 粒度。

ELO/DES 即使通路不完整也逐反应保留有证据的基因；甾醇、鞘脂与 PUFA desaturase 分开。TAG/膜脂按 GPAT→AGPAT→PAP→DGAT/PDAT 及脂质 remodeling 审查。脂解与 β-氧化区分底物类别、线粒体/过氧化物酶体和转运入口。

### 4.12 草图生成、gap filling 与人工审校

先由 A/B 级 GPR 和有充分化学依据的无基因反应生成 strict draft，再运行 metabolite/reaction connectivity 和代谢任务。gap filling 只对明确培养基/生物量/关键产物任务执行，使用带证据权重的最小集合，并禁止自动填入质量不平衡、错误区室或高风险能量反应。

所有 gap fill 进入单独 ledger：触发任务、候选来源、成本、是否有基因候选、替代方案、加入前后结果、人工决定。后续获得基因证据时把 D 级反应升级；否则不能伪装成有 GPR 的反应。

### 4.13 核心层、完整 Stage 1 与后续酶约束接口

`high-confidence core` 只用于检查最严格证据链、构建器和 QA，不是最终网络。完整 Stage 1 主重建应纳入所有由标准 genome annotation/KO/EC/同源/参考 GPR 支持的参考内外反应、同工酶、复合体、转运和区室副本；不要求三个参考模型同时存在，也不要求每条 reaction leaf 都有多个独立证据，更不因某个基因被标为 `partial/fusion` 就自动删除。C 级条目只要化学明确即可进入 full draft；化学或复合体未解时保留为 disabled reaction/candidate，以避免非物理通量，同时不从完整知识库中消失。

每个进入主模型的蛋白同时生成酶目录，至少记录 protein sequence/length/MW、EC/KO、反应、区室、GPR 角色（single enzyme、isoenzyme、complex subunit、multifunctional）、gene-model risk 和 evidence grade。下一步 ecGEM 只对 `enzyme_constraint_ready=true` 的反应直接加入蛋白成本；以下情况可以存在于基础 GSMM，但暂不使用可疑蛋白参数：

- `partial/fusion`、截短、单碱基或剪接未确认的 gene model；
- 复合体亚基组成已知但化学计量未知；
- 有合理 GPR 但缺可靠 MW、亚基计量或可迁移 `kcat`；
- spontaneous、exchange、demand、gapfill 或确无 gene 的反应。

因此“进入 GSMM”和“可以做酶容量约束”是两个独立门禁。这样既保留全面代谢能力，又不把错误 MW/`kcat` 强行带入后续模型。

## 5. 模型质量控制与生物学验证

### 5.1 结构和格式

- SBML Level 3 FBC 可由 libSBML 5.21.1 和 COBRApy 0.31.1 往返读取；
- ID、compartment、formula、charge、annotation 和 GPR 语法合法；
- MEMOTE 0.17.0 作为持续门禁：每个可发布模型版本保存完整 HTML 和机器可读 JSON，记录命令、模型 SHA-256、MEMOTE 版本、总分及各测试分项，并在版本间比较分数变化；
- MEMOTE 总分不得单独作为通过条件。质量守恒、GPR、注释完整性、blocked/orphan/dead-end、无底物能量生成和下述脂质专项任务必须分别通过或在未决表中给出解释；
- 旧参考模型错误不得传播到 HX-308。

### 5.2 化学与网络

- 元素/电荷、质子、水、ATP、NAD(P)H、CoA/ACP 和氧化还原平衡；
- duplicate、dead-end、blocked、orphan、thermodynamically impossible cycle；
- ATP/NAD(P)H/质子梯度和生物量不能在无底物条件下凭空生成；
- 可逆性与区室/转运成对一致；
- GPR gene ID 全部存在于冻结 gene set，布尔表达式可解析。

### 5.3 代谢任务

至少测试：四种已确认可生长培养基、基础生物量前体、ATP maintenance、脂肪酸和 TAG 合成、DHA/DPA/EPA 候选合成、磷脂/甾醇/鞘脂、线粒体呼吸、过氧化物酶体与线粒体 β-氧化、关键辅因子和氨基酸/核苷酸合成。阳性任务与负对照都需保存。

实验室通常使用 `HX308_seed_v2` 种子培养基，因此它是当前默认生理验证条件；GPYS、SD 和 YPD 保留为独立阳性生长交叉检查。种子培养基交换上限是基于配方的有限、保守可用性边界，并不等于由摄取率实验拟合出的定量通量；DHA/EPA demand 通过只表示网络可达，不等于产量或滴度预测。

### 5.4 GPR 专项指标

报告而不追求虚假最大化：

- 总反应、酶促反应、有 GPR 反应和 orphan reaction 数；
- 进入模型的 unique genes、每基因反应数、每反应 isoenzyme/complex 数；
- A/B/C/D/X 各等级及证据来源覆盖；
- 参考模型迁移反应中具有 HX-308 独立证据的比例；
- gene essentiality / reaction essentiality 与已知扰动或近缘证据一致性；
- PUFA/FAS/ELO/DES/TAG/β-氧化的专项覆盖和未决项；
- 有 KO 但无反应、无 KO 但有可靠 GPR、模板有反应但 HX-308 无证据、HX-308 有证据但模板无反应的数量。

## 6. Stage 1 交付目录

最终至少包含：

```text
models/hx308/stage1/
  iHX308-GEM-v0.1.xml
  iHX308-GEM-v0.1.json
  iHX308-GEM-v0.1.mat              # 仅在需要 MATLAB/RAVEN 互操作时
data/processed/hx308/stage1/
  genes.tsv
  proteins.tsv
  reaction_candidates.tsv
  gpr_evidence.tsv
  gpr_decisions.tsv
  transport_candidates.tsv
  localization_consensus.tsv
  gapfill_ledger.tsv
  metabolite_mapping.tsv
reports/hx308-stage1/
  summary.md
  gpr_coverage.json
  lipid_gpr_audit.md
  metabolic_tasks.tsv
  memote.html
  memote.json.gz
  memote.scored.json.gz
  memote_scorecard.tsv
  unresolved.tsv
```

实际文件名若调整，必须同步更新本文档、README 和 CHANGELOG。

Stage 1.1 化学修复模型位于 `data/processed/hx308/model/stage1_chemistry_repair/`：完整 GENRE 为 `iHX308-GENRE-v0.1-chemistry-repaired.xml`，simulation-ready GEM 为 `iHX308-GEM-v0.1-chemistry-repair-simulation-ready.xml`。前者保留所有候选证据，后者只纳入通过当前入模门禁的反应，两者不再是相同内容的别名。逐反应裁决为 `chemistry_repair_decisions.tsv`，对应 QA 位于 `reports/hx308-stage1-chemistry-repair/`。旧的高置信子集仍保留为证据层；完成发布验收前，不覆盖 `models/hx308/stage1/`。COBRApy/libSBML 重写时内部 XML/meta 标识可能改变字节 SHA，即使生物内容 fingerprint 不变；因此每次重新序列化后仍须按新文件 SHA 重跑 MEMOTE/任务并更新 manifest，不能手工沿用旧哈希。

## 7. 论文 Methods 对照模板

论文中建议按以下顺序描述，并从本节提取实际数值：

1. HX-308 genome/gene-set version and sequence consistency audit；
2. supplier annotation normalization and provenance-preserving merge；
3. full-proteome KOfam and eggNOG orthology searches；
4. targeted near-neighbour homology and Pfam/InterPro domain architecture；
5. subcellular localization and transmembrane topology consensus；
6. reaction/transport evidence from KEGG, Rhea, ModelSEED, TCDB/TranSyT and curated references；
7. multi-template reaction candidate generation without direct model renaming；
8. evidence-ranked GPR construction and manual lipid/PUFA curation；
9. weighted gap filling and explicit orphan/gapfill ledger；
10. chemical, SBML/FBC, MEMOTE, metabolic-task and phenotype validation。

论文不得笼统写“genes were annotated against public databases”。应报告数据库 release、访问日期、软件版本、阈值、全蛋白数量、接受命中数、冲突处理、人工审校模块和输出模型版本。

## 8. 当前执行状态（2026-07-17）

| 工作项 | 状态 |
| --- | --- |
| 基因组/GFF/CDS/protein 审计 | 完成 |
| 两张供应方注释合并 | 完成 |
| KEGG/KOfam 全蛋白搜索与 KO–reaction 映射 | 完成 |
| eggNOG-mapper 2.1.15 / eggNOG 5.0.2 全蛋白搜索 | 完成：9,326 查询、7,524 seed ortholog（80.68%）、4,172 genes/3,527 unique KO；新增 962 个有 KO genes、2,994 gene-KO pairs；582 个 disjoint KO conflicts 单列；51 个脂质优先基因全部保留，PfaABC 无 KO 但有同源/多域证据 |
| Swiss-Prot 2026_02 全蛋白独立同源 | 完成：5,968 genes 有 hit；4,115 为供应方新增；2,044 partial/fusion 待分层审计 |
| 2025 近缘 PUFA/ELO/DES 参考序列靶向同源 | 完成：375 条参考、9,326 全蛋白查询、2,398 alignments、59 HX genes；关键位点已独立基因模型审计 |
| Pfam 38.2 targeted giant/lipid protein scan | 完成：51 蛋白、50 有结构域、124 hits；A4585 新增 AASDHPPT_N + ACPS |
| InterProScan 5.78 / InterPro 109.0 | 全蛋白扫描完成：9,326 查询、8,788 有命中、7,600 有 InterPro entry、6,354 有 GO，93,161 matches；脂质优先 51 蛋白全成员库与 Pfa/FAS/DES 修正候选专项扫描均完成 |
| WoLF PSORT/TMbed 定位与拓扑 | 完成：9,326/9,326；471 signal peptides、1,855 含 TM、1,430 multipass；380 个脂质候选专表；旧 fungi profile/许可边界已明确降级 |
| Rhea 141 / ModelSEED 1.1.2 / TCDB | eggNOG KO 补并后全量重映射完成：5,489 反应候选行/1,447 genes，其中 3,625 有 Rhea chemistry、5,076 有 ModelSEED cross-reference；297 TCDB accession；TranSyT 仅冻结元数据，未外传蛋白运行 |
| 多模板反应迁移 | iVS1191、iCS1079、iCY1170_DHA 及两个 iVS1191 草图均已从作者正式补充来源取得并校验；最终 Wiley model-components workbook 仍待合法取得 |
| 全网 GPR ledger 与交付文件 | 5,474 个 reaction records/3,487 clusters、参考外 981 个 KEGG reactions、KO/EC/同源/InterPro/定位和人工脂质证据已合并为同一可追溯知识库。Stage 1.1 将 comprehensive 交付拆成两个实际内容状态：完整 GENRE 为 4,046 reactions/3,646 metabolites/1,650 genes，simulation-ready GEM 为 2,988 reactions/2,553 metabolites/1,650 genes；另保留 2,191-reaction/576-gene 高置信子集作为严格证据层。活跃正式层仍为 2,126 GPR reactions，正式加候选证据层合计保留 1,944 genes。1,058 条 repair-disabled 反应全部有逐条裁决：5 条完成数据库化学标准化、1 条判定为现有活跃反应的重复，1,052 条保留在 GENRE repair queue 而不进入 simulation-ready GEM。 |
| Conventional high-recall template GPR + OrthoFinder | Nature Protocol draft 原始高召回层为 1,644 genes/2,347 covered clusters；OrthoFinder 3.1.5 两蛋白组 rescue 后为 1,657 genes/2,349 clusters，新增 13 genes、2 clusters，并给 175 个模板 reaction records 增加 isoenzyme 候选。1,657 个 authoritative template genes 中 1,563 个出现在活跃正式 GPR，全部 1,657 个都保留在正式或候选证据层；94 个只作为 disabled/unresolved 或 Pfa/FAS 粒度候选，不冒充正式 Boolean 规则。 |
| 参考模型外反应化学与 DeepEC 同源补充 | 981 个 KO-linked KEGG reactions/759 genes 全部保留；517 个反应实现为平衡 SBML patch，其中 490 个 simulation-active、491 个保持 disabled/ledger-only。DeepECtransformer 官方 Swiss-Prot-enzyme homology fallback 实际搜索全 9,326 蛋白，得到 420 genes/474 EC calls；经复核后对 2 个活跃外部反应新增 2 个 provisional 同工酶，R01836 保持 candidate-only，并提出 63 个新 chemistry-review candidates。未把该同源 fallback 写成神经网络预测，也未让 ML-only 或不完整复合体证据自动改正式 GPR。 |
| 转运与复合体补全 | 297 个 exact TCDB candidates 中 107 个已在活跃正式 GPR，47 个 topology-supported 基因进入本地 TranSyT 优先队列；13 条 incomplete-complex records/12 clusters 进入 repair queue。TranSyT 源码已冻结但 runner 未执行；本轮自动接受的新 transport/complex GPR 为 0，未由 family name 虚构底物反应，也未把缺失 `AND` leaf 改成 `OR`。 |
| Stage 1 模型构建器与 ecGEM 接口 | 完整 GENRE 为 4,046 reactions/3,646 metabolites，simulation-ready GEM 为 2,988 reactions/2,553 metabolites；两者均为 1,650 genes/2,126 GPR reactions。SBML Level 3 FBC/libSBML/COBRApy 往返 PASS 且 0 个 GPR 改变。full enzyme catalog 中 1,021 genes 暂为 `enzyme_constraint_ready=yes`，629 因 gene-model/MW/complex/localization 问题暂缓。另有候选证据只进入 repair ledger，不直接进入酶约束。旧 471/202 核心和 2,191-reaction 高置信子集只作为严格证据层及 provenance，不是全面模型的入模门槛。 |
| SBML/FBC、MEMOTE、任务与 phenotype QA | iVS1191 工具基线 MEMOTE=0.901243475；旧核心历史分数仅作工具链对照。当前 simulation-ready 草图 SHA-256 为 `45b1161cea932e305316bd08378101e20ca7c3b6497cbfed172cdc247281e51b`，17 项任务为 10 PASS/0 FAIL/7 NOT_CONFIGURED；种子、GPYS、SD、YPD 生长，4 个无底物负对照，以及常用 `HX308_seed_v2` 下 DHA/EPA 精确胞质 demand 通过。MEMOTE 0.17.0 全量运行正常退出，总分 0.895874，89 tests passed、118 failed、11 skipped；consistency、metabolite/reaction/gene/SBO annotation sections 分别为 0.953460/0.589919/0.762327/0.333333/0.997526。化学计量一致性和电荷平衡测试通过；仍有 7 条活跃反应质量平衡失败。HX biomass precursor、TAG、DPA、代表性 FAS、两区室 beta-氧化和净脂肪酸降解仍未配置，故门禁为 INCOMPLETE。 |

## 9. 迭代记录规则

每次修改本文档，在本节追加：日期、Stage 1 子版本、变更原因、输入版本、影响的 gene/reaction/GPR 数、是否需要重跑模型和验证结果。任何影响 gene set、reaction equation、compartment 或 GPR 的变化均更新模型 patch/minor 版本；只有文字修订可只更新文档。

当前迭代：

- `2026-07-16 / stage1-v0.0.1-method`: 建立 Stage 1 living protocol；固定高召回候选/高精度入模分离、GPR 证据维度、脂质加严、gapfill ledger 和论文 Methods 对照。上游证据与模型草图尚在构建，数值将在实际完成后回填。
- `2026-07-16 / stage1-v0.0.2-evidence`: 加入完整 Swiss-Prot/KOfam、近缘脂质同源、Pfam、Rhea/ModelSEED/TCDB、作者参考模型和初始 iVS1191 GPR 候选统计；根据蛋白回贴与外显子审计，将 A1593/A1117 改判为 probable truncated、A5946 改判为 probable false fusion、A1592/A3492 判定完整；新增版本化 MEMOTE HTML/JSON/scorecard 门禁。
- `2026-07-16 / stage1-v0.0.3-core-not-complete`: 完成 9,326 蛋白 InterPro、扩展非脂质与脂质人工 GPR，生成 471-reaction/202-gene 高置信脚手架内核心并实跑 MEMOTE。明确纠正范围：脂质是必须加严的专项而非全模型边界；该核心不是完整 Stage 1。后续主线扩展到全部 reaction-linked 候选、参考模型外反应、转运和细胞器反应，再重建并评分。
- `2026-07-17 / stage1-v0.1-draft-not-accepted`: 按 Nature Protocol 高召回草图原则完成三个交付文件、两个 SBML 内容状态：full/simulation-ready aliases 为 4,046 reactions、3,634 metabolites 且内容相同，活跃正式层为 1,650 genes/2,126 GPR reactions，正式加候选证据层保留 1,944 genes；独立高置信子集为 2,191 reactions/576 genes。2,988 reactions 标记 active、2,750 有非零默认 bounds、1,296 默认零封（1,058 repair-disabled + 238 active-flag/closed）。执行 OrthoFinder 3.1.5 与 DeepECtransformer 官方同源 fallback；full enzyme catalog 有 1,021 ready/629 not-ready。常用种子培养基作为 DHA/EPA 默认验证条件，任务为 10 PASS/0 FAIL/7 NOT_CONFIGURED；冻结模型 MEMOTE=0.708706（80 passed/126 failed/12 skipped），整体门禁保持 INCOMPLETE。
- `2026-07-17 / stage1-v0.1.1-chemistry-repair`: 对 1,058 条 repair-disabled 反应执行 Rhea 141、同步 ChEBI、ModelSEED v1.1.2 和 MNXref 4.5 精确标识符/方程交叉核对；5 条完成事务式化学标准化，1 条判定为重复，1,052 条保留为未解决证据。将完整 GENRE 与 simulation-ready GEM 拆为实际不同内容状态，后者排除全部 1,058 条未验收反应。SBML/FBC 往返 PASS，任务仍为 10 PASS/0 FAIL/7 NOT_CONFIGURED；MEMOTE 提升至 0.895874（89 passed/118 failed/11 skipped），化学计量一致性和电荷平衡通过，仍有 7 条活跃反应质量平衡失败，整体门禁保持 INCOMPLETE。

## 10. 未决限制

- 当前是二代组装；巨型 FAS/PKS、重复区、基因分裂和 `A6800` 需要三代/全长转录组复核；
- 当前二代组装未确认线粒体基因组；这会直接影响复合体 I、III、IV 和 ATP synthase 的完整 GPR，需要三代组装或原始 reads 补回；
- DeepLoc/TargetP/SignalP/DeepTMHMM 受许可或账户条款限制，当前不绕过授权；
- iVS1191/iCS1079 等作者 bioRxiv 补充文件已取得；Wiley 最终版 `iVS1191_model_components.xlsx` 仍因 403 未取得。现有材料足以继续草图，但在最终出版级证据核对前需要项目所有者提供该合法副本或出版商恢复访问；
- 当前模型仍沿用参考模型 biomass 结构，尚无 HX-308 实测生物量组成；7 项脂质/β-氧化/biomass 任务未配置，不能用反应数量或 DHA/EPA demand 可达性替代这些验证；
- Stage 1.1 simulation-ready 草图的 MEMOTE 0.17.0 已完整运行并保存 HTML/JSON/scorecard；总分 0.895874 不能掩盖 118 个逐项失败，其中仍包括 7 条活跃反应质量不平衡、blocked/dead-end、注释覆盖、biomass、重复化学和 MEMOTE energy-carrier tests。项目自定义的无底物 ATP/NADH/NADPH/biomass 负对照通过，但两套测试定义不同，不能用前者给后者做无依据豁免；
- 即使种子培养基下 DHA/EPA demand 可达，也只表示网络可行性，不代表定量产率、滴度或完整脂质表型已经验证；
- Stage 1 完成并不等于条件特异 ecGEM 完成。RNA、蛋白、`kcat`、培养阶段和动态过程进入后续阶段，不能反向污染 Stage 1 知识底模。
