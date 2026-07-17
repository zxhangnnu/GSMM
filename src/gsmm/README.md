# Core package

核心可复用代码目录。当前 Python 模块以标准库优先实现输入审计；后续正式代谢建模依赖将在环境审计后锁定。

- `intake/genome_audit.py`：FASTA/GFF/功能注释解析、CDS 重建、蛋白重译和审计输出。
