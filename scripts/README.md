# Scripts

保存薄的命令行入口和项目维护脚本。可复用逻辑应位于 `src/gsmm/`，脚本应支持非交互运行并返回明确退出码。

- `audit_hx308_genome_inputs.py`：重建 GFF CDS、重译蛋白并生成 HX-308 二代输入清单、异常表和审计报告。
- `build_hx308_v02_baseline.py`：校验 v0.1 tag、manifest、蛋白输入和冻结 QA，生成 v0.2 Step 0/1 的逐反应基线、unresolved 对账和优先队列。
- `freeze_hx308_v02_references.py`：按固定版本下载或复用参考模型，执行格式、化学、GPR、区室、许可与光合实体排除审计，并生成绑定哈希的参考库报告。
- `build_hx308_v02_localization.py`：将全蛋白 WoLF PSORT/TMbed 已运行结果与 DeepLoc/TargetP/SignalP 未授权运行账本汇总为 v0.2 canonical 状态、保守共识、冲突和强制复核队列。
