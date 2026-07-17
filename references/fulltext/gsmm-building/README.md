# GSMM method full-text library

本目录保存构建 GSMM、酶约束模型、深度学习酶参数和模型质量控制所需的本地文献副本。二进制正文与附件默认不进入 Git；可追溯元数据、校验和和完整性状态见 [`../../gsmm_method_library.tsv`](../../gsmm_method_library.tsv)。

## 目录布局

- `2010-thiele-palsson/`：经典高质量 GSMM 重建 protocol。
- `2020-memote/`：GSMM 标准化质量测试。
- `2022-dlkcat/`：深度学习 `kcat` 预测及 ecGEM 参数化。
- `2024-gecko3/`：GECKO 3.0 酶约束模型 protocol 和 v3.0.0 代码快照。
- `2026-xomicstomodel/`：组学整合与热力学一致的情境特异模型 protocol。

## 完整性状态

五篇核心方法文献的出版社正文和期刊页面列出的补充附件均已归档。`10.1038/nprot.2009.203` 的出版社正文由项目所有者通过机构访问提供，保存为：

```text
2010-thiele-palsson/article_version-of-record_user.pdf
```

该正文共 29 页，SHA-256 为 `bbcb98d00c1dcd42d19dc42255c63d841e44d391b878282935cb9a1f10290966`。它与本次聊天附件逐字节一致；论文的两个官方补充附件也已验证。

## 范围说明

“补充材料完整”在这里指期刊文章页面列出的 Supplementary Information、Reporting Summary 和 Source Data 附件。DLKcat 另有 Zenodo 复现数据集（记录 `10.5281/zenodo.6438262`，约 19.5 GB），不属于期刊附件，尚未镜像；其文件级清单和下载地址已记入来源表的备注。
