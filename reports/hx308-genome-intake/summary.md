# HX-308 二代基因组与注释输入审计

- 菌株：Schizochytrium sp. HX-308
- 数据类型：second_generation_short_read（项目所有者确认）
- 接收/审计日期：2026-07-16
- `iHX308-v0.1-draft` 输入门禁：**PASS_WITH_ACTIONS**

## 结论

基因组、GFF、CDS、蛋白和两张功能注释表彼此高度一致，可作为 `iHX308-v0.1-draft` 的候选主输入。GFF、CDS、蛋白和功能注释表均覆盖 9,326 个相同 ID；GFF 坐标全部落在基因组范围内；由基因组和 GFF 重建的 CDS 与提供的 CDS 逐条完全一致；9,325/9,326 个蛋白可由 CDS 完整重译，仅 `A6800` 为 contig 边界上的不完整转座元件候选。

该结论只允许启动草稿重建，不等于最终注释已经冻结。当前是二代结果，尚缺平台、组装/抛光流程、BUSCO、污染/冗余和 reads 回贴报告；未来全长转录组到位后必须重新核对基因结构和蛋白序列。

## 组装统计

| 指标 | 结果 |
| --- | ---: |
| contig 数 | 21 |
| 总长度 | 39,968,085 bp |
| 最大 contig | 4,111,668 bp |
| N50 / L50 | 2,056,684 bp / 6 |
| N90 / L90 | 1,092,721 bp / 17 |
| GC | 56.7242% |
| N | 0.000000% |

21 条序列均只含 A/C/G/T，无重复 FASTA ID，也没有未知碱基 `N`。这说明文件本身整洁，但不能代替 BUSCO、污染、杂合冗余或 reads 支持度检查。

## 注释结构与跨文件一致性

| 检查 | 结果 |
| --- | ---: |
| GFF mRNA | 9,326 |
| GFF CDS features | 18,293 |
| CDS FASTA | 9,326 |
| protein FASTA | 9,326 |
| 功能注释表基因 | 9,326 |
| GFF 坐标越界 | 0 |
| GFF 格式错误行 | 0 |
| GFF 重建 CDS 精确匹配 | 9,326/9,326 |
| CDS→蛋白匹配 | 99.9893% |

文件名虽为 `.gff`，内容使用 9 列和 `ID`/`Parent` 属性，属于 GFF3-like；但没有 `##gff-version 3` 声明，也没有显式 `gene` feature。首版将 mRNA ID（`A####`）暂作 gene ID，不能静默生成另一套名称。

`HX.308.AnnoSummary.xls` 实际是 14 列制表符文本，不是二进制 Excel。它可直接解析，且 9,326 行 ID 与 protein FASTA 一一对应。

后续接收的 `Gene.Description.Anotation.xls` 实际是 15 列制表符文本；其 9,326 个 ID、染色体、链方向、起止坐标和长度全部与 GFF 一致。它提供更高的 KO 覆盖，但与旧表存在 142 个基因级 KO 冲突，故作为并列证据源而非静默替换旧表。

## 现有功能注释覆盖

| 注释来源 | 有注释基因 | 覆盖率 |
| --- | ---: | ---: |
| `{nr}` | 2,079 | 22.293% |
| `{SwissProt}` | 1,853 | 19.869% |
| `{KEGG}` | 1,975 | 21.177% |
| `{KOG}` | 1,633 | 17.510% |
| `{TCDB}` | 297 | 3.185% |
| `{GO}` | 6,721 | 72.067% |
| `{Pfam}` | 6,721 | 72.067% |

KEGG、Swiss-Prot 和 NR 仅覆盖约五分之一基因，不能直接依赖现有 Excel 生成完整 GSMM。下一阶段需要对 9,326 个蛋白执行专门的代谢功能重注释、转运蛋白复核、亚细胞定位和近缘模型同源映射。

## 异常与处理决定

- `A6800`：Contig5:1-1935 (-)，CDS 1480 nt，除以 3 余 1，蛋白末端为 `X`。

`A6800` 位于 `Contig5` 起始边界，现有注释指向 transposon/reverse transcriptase，缺少 KEGG/Swiss-Prot 代谢功能证据。首版保留原始记录，但从代谢 GPR 候选集中排除；未来只有在长读长转录本或其他独立证据恢复完整 CDS 时才重新纳入。

## 门禁与下一步

### 现在可以做

1. 固定这套二代 genome/GFF/CDS/protein 的 SHA-256 和 provisional gene ID；
2. 以 9,325 条非异常蛋白启动代谢功能注释与多模板同源映射；
3. 将 `A6800` 保留在异常台账，不进入代谢 GPR；
4. 生成 `iHX308-v0.1-draft` 候选反应，而不是直接发布模型。

### 最终注释冻结前仍需补充

- exact short-read sequencing platform；
- assembly software and parameters；
- read polishing procedure；
- raw-read paths and read-mapping QC；
- BUSCO or equivalent completeness report；
- contamination and haplotig/redundancy report；
- mitochondrial assembly status；
- 三代全长转录组到位后，与二代注释逐基因协调。

这些缺项不阻塞草稿，但会限制最终基因完整性、污染排除和同工酶判断。
