# Scripts

保存薄的命令行入口和项目维护脚本。可复用逻辑应位于 `src/gsmm/`，脚本应支持非交互运行并返回明确退出码。

- `audit_hx308_genome_inputs.py`：重建 GFF CDS、重译蛋白并生成 HX-308 二代输入清单、异常表和审计报告。
