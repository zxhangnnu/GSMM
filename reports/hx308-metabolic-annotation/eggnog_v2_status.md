# HX-308 全蛋白 eggNOG 正交注释状态

- 查询集合固定为供应方 `HX.308.pep` 的全部 9,326 条唯一蛋白，不按既有注释、KO 或蛋白长度预筛。
- 生产版本固定为正式稳定版 eggNOG-mapper 2.1.15 与 eggNOG 5.0.2；未采用尚未正式发布的 v3。
- 官方压缩下载共 12,058,580,877 bytes：`eggnog.db.gz` 6,776,977,123 bytes、`eggnog_proteins.dmnd.gz` 5,208,806,170 bytes、taxonomy 72,797,584 bytes；本机有约 8.9 TB 可用空间、125 GiB 内存和 128 CPU，资源满足本地整库运行。
- 软件、数据库与结果放在 Git 忽略目录；版本、来源、输入哈希、运行脚本、总结代码和单元测试进入版本控制。
- 搜索完成后，`summarize_hx308_eggnog.py` 强制校验查询 ID、统计 KO/EC/功能覆盖，并单列脂质/PUFA 候选。无 KO 的 ORF-A/B/C、超大多结构域蛋白及可能 fragmented/partial 基因仍保留人工审校。

当前状态：整库检索和功能注释均已完成。全部 9,326 条蛋白都进入独立搜索；7,524 条（80.68%）获得 eggNOG seed ortholog 并形成注释记录，1,802 条没有 seed hit。完整搜索产生 52,332 条原始比对；为避免 41 GB SQLite 数据库随机读成为瓶颈，功能转移阶段从经核验的 7,524 条最佳 seed 表在 tmpfs 上重跑，7,524/7,524 全部成功处理。最终输出哈希和输入哈希记录在忽略目录中的 `run_manifest.json`。

最终 eggNOG 覆盖：4,172 个基因获得 KO，共 3,527 个唯一 KO。相对既有 KO consensus，eggNOG 为 962 个原先无 KO 的基因新增 KO，并提供 2,994 个新的 gene-KO pair；2,628 个共享基因至少有一个一致 KO，另有 582 个共享基因的 KO 集合完全不相交，必须进入冲突审校，不能直接覆盖原注释。基于功能描述、KO、EC 和 Pfam 关键词保留了 224 个脂质/PUFA 候选供后续域结构、定位和 GPR 复核。

KO 审计表保留了并集中的 5,473 个基因：1,898 个 exact concordance、730 个 partial concordance、582 个 disjoint conflict、962 个 eggNOG-only gene 和 1,301 个 consensus-only gene。人工定义的 51 个脂质优先基因全部获得 eggNOG 注释记录，其中 27 个有 KO；ORF-A/B/C 虽没有 KO，但均保留同源种子、功能描述和多结构域证据，不能因缺 KO 从 PUFA synthase GPR 中删除。

并行的近缘脂质靶向检索已完成：从 PMC11951076 官方 Table S2 提取 375 条蛋白，用正式版 DIAMOND 2.2.4 对全部 9,326 条查询搜索，产生 2,398 条比对，59 个 HX-308 基因至少有一个命中。该通道明确保留 partial/fusion 命中，不能替代结构域、定位、系统发育和底物特异性复核。

当前 UniProtKB/Swiss-Prot 2026_02 独立全蛋白检索也已完成：全部 9,326 条查询对 575,503 条 reviewed 蛋白进行 DIAMOND 2.2.4 very-sensitive iterative 搜索，5,968 个基因有命中，比供应方已有 Swiss-Prot accession 多覆盖 4,115 个基因；其中 870 个新增基因达到 strong 或 remote-full-length 等级。其余局部命中继续保留为 partial/fusion/weak 候选，不能自动转成 GPR。
