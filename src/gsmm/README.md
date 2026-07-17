# Core package

核心可复用代码目录。当前 Python 模块以标准库优先实现输入审计；后续正式代谢建模依赖将在环境审计后锁定。

- `intake/genome_audit.py`：FASTA/GFF/功能注释解析、CDS 重建、蛋白重译和审计输出。
- `model_build/v02_baseline.py`：构建 iHX308 v0.2 的不可变 v0.1 反应/QA/输入基线，复用冻结 MEMOTE 逐反应证据并执行行数、集合和来源门禁。
- `model_build/v02_references.py`：物化并审计 v0.2 分层参考模型，执行有界下载/解压、SBML/COBRA JSON、化学、标识符、区室和实体级光合排除门禁。
- `model_build/v02_localization.py`：生成 v0.2 全蛋白定位运行账本、canonical 状态、保守共识、冲突及强制复核集合，显式保留授权缺口。
