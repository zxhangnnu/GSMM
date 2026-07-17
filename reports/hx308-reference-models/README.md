# HX-308 参考模型接收状态

## 已取得

`iCY1170_DHA` 已从论文的 Europe PMC 官方补充包下载并校验，放置于：

`data/external/hx308/reference_models/models/iCY1170_DHA.xml`

结构审计确认它是 SBML Level 2 Version 1，含 3 个区室、1,659 个代谢物、1,769 个反应和 1,170 个唯一基因规则标识，与论文报告一致。SHA-256 为 `0d88cd5399c8e9c82c105bcfed3b66a892e21a16d2e15d3ab31065fbe60d1491`。

随后找到同一 `iVS1191` 研究的 bioRxiv 官方补充页，已取得并校验：

| 模型 | 反应 | 代谢物 | genes | SHA-256 | COBRApy 0.31.1 |
| --- | ---: | ---: | ---: | --- | --- |
| `iVS1191` | 2,095 | 1,657 | 1,191 | `7dc70852cbdf9d2bf80ed214986c956e6e3cddb2ffd0f9e497b80ce28f9eb1be` | 可读 |
| `iCS1079` | 1,610 | 1,454 | 1,079 | `c1106ebb65991945e4a9c52221f1e0b170edd5e91fec8cbf539a323f4572c8d5` | 可读 |
| iVS1191 preprint draft | 1,835 | 1,684 | 1,154 | `ab1c3202d69031d0b65c0b70073b382c423078d79ea1221c8e962919b964ff09` | 待正式使用前复核 |
| iVS1191 KEGG draft | 1,455 | 1,556 | 1,090 | `dd40a2aceac2b4c8789cb9f82d13185fd658d191ef3091ea0cfcaf0fff463b09` | 待正式使用前复核 |

同时取得 preprint biomass composition 和 gene reannotation workbook。所有文件来自作者的 bioRxiv 补充材料，许可为该 preprint 标明的 CC BY-NC-ND 4.0；只作本地研究证据和模型比较，不改写后再分发原文件。

## 仍待取得

Wiley 最终正式版的 `iVS1191_model_components.xlsx` 仍因 HTTP 403 未取得。bioRxiv 的 `SuppInfo_Gene_reannotation.xlsx` 已可用于初步人工注释证据，但不能声称它与最终 637.4 KB model-components workbook 完全相同。准确文件名和目标路径见 `config/hx308_reference_models.tsv`。

目前唯一仍需项目所有者在有合法浏览器访问时补充的是：

1. `bit27726-sup-0008-SuppInfo_iVS1191_model_components.xlsx`

`iVS1191` 用作高质量反应/代谢物/区室骨架，`iCY1170_DHA` 用作 HX-308 近缘菌株的基因与 DHA 生化基线，`iCS1079` 作独立比较。任何模板反应都必须重新绑定 HX-308 证据，不进行模型换名。

## 重建命令

```bash
python scripts/fetch_hx308_reference_models.py
python scripts/inventory_reference_model.py \
  --model data/external/hx308/reference_models/models/iCY1170_DHA.xml \
  --model-id iCY1170_DHA \
  --source-url https://www.ebi.ac.uk/europepmc/webservices/rest/PMC4609125/supplementaryFiles \
  --accessed 2026-07-16 \
  --output reports/hx308-reference-models/iCY1170_DHA.inventory.json
```
