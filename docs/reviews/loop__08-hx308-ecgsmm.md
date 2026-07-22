# 变更验收记录：loop/08-hx308-ecgsmm

## 范围

- 分支：`loop/08-hx308-ecgsmm`
- 验收对象：本分支 major 提交的独立 tree/message 绑定审查
- 目标：审查通用 ecGSMM 协议，构建并验证 provisional eciHX308，部署并实际运行可复用的外部参数工具，完成不确定性与独立定性验收
- 不在范围内：HX-308 蛋白池实验拟合、`13C`-MFA 校准、定量表型拟合、模型发布或合并

## 验证证据

| 检查 | 命令或方法 | 结果 | 日期 |
| --- | --- | --- | --- |
| 工作区范围 | `git diff --check` 与明确路径暂存 | 通过 | 2026-07-22 |
| 新增单元测试 | prediction/consensus/task translation/sensitivity/independent validation 聚焦测试 | 通过；含 ML 适用域、冻结共识、端点原位替换与完整 builder 数值等价、独立证据失败/缺失回归 | 2026-07-22 |
| 全仓自动化测试 | `PYTHONPATH=src .venv/modeling/bin/python -m pytest -q` | 320 passed；7 subtests passed；2 expected warnings | 2026-07-22 |
| canonical 数值验证 | `opensyn4090/bin/python scripts/validate_hx308_ecgsmm.py` | `PASS_WITH_DECLARED_GAPS` | 2026-07-22 |
| bounds/目标/化学结构 | crosswalk 与 SBML arm 逐方向核验 | 2,607 个方向组均保留聚合 bounds；目标系数、化学计量均通过 | 2026-07-22 |
| canonical 代谢任务 | v0.2 任务翻译到 direction-capacity arms 后运行 | 17/17 PASS；负对照 4/4 为零；无 FAIL/ERROR | 2026-07-22 |
| 能量安全 | 关闭真实边界并仅留开 2,608 个登记的内部伪边界 | 10/10 可构造耗散测试 PASS_NO_CYCLE；0 error | 2026-07-22 |
| kcat 生产预测 | CatPred 官方 10-checkpoint ensemble 与 TurNuP 完整批次 | CatPred 316/316、TurNuP 675/675；710 参数整合、288 默认保留 | 2026-07-22 |
| kcat 证据链 | 校验准备/预测收据、逐行序列与化学摘要、版本化 run manifest | 冻结政策、底模/参数/FASTA、两套预测输入输出及共识输出均由 SHA-256 串联；raw sequence payload 不入 Git | 2026-07-22 |
| 参数敏感性 | 5 个并行端点、三档蛋白池、任务/target 并行 | 11/11 objective optimal；68/68 endpoint tasks PASS | 2026-07-22 |
| 独立文献验证 | 未参与参数拟合的 HX-308 发酵观察映射预声明任务 | 4/4 PASS；`PASS_QUALITATIVE_WITH_QUANTITATIVE_GAPS` | 2026-07-22 |
| geckopy 表示对齐 | `hx308-geckopy3/bin/python scripts/validate_hx308_geckopy_compatibility.py ...` | `PASS`；1,480 proteins；差值 `7.79e-10` | 2026-07-22 |
| 字节级重建 | 最终配置重新运行 `build_hx308_ecgsmm.py` 并计算 SHA-256 | 重建前后均为 `d5fb8ec3319574ae680613a67b8874f63ddc5b2fd82e3415fbe2ea777c11b5f4` | 2026-07-22 |

## 提交审查概况

- 状态：本记录不自报逐提交结论；实际 PASS 与 tree/message 绑定以提交元数据为准
- 提交数：计划 1
- `routine` 提交数及自动范围检查结果：0
- `major` 提交数：计划 1
- 含有效 `Review-Agent` / `Review-Verdict` / `Reviewed-Tree` / `Reviewed-Message` 的 `major` 提交数：提交完成后由钩子和提交元数据确认
- 异常：无；Conda 克隆冲突已回滚并改用隔离 venv；全量测试所需 worktree-local modeling 路径以 Git 忽略符号链接复用既有环境

## 分支级检查

- 状态：本轮不申请合并或发布，累计差异验收留待合并前新的独立子智能体
- 验收方：待定
- 日期：待定
- 检查结论：待定
- 已知限制：无 HX-308 总蛋白/绝对蛋白组、`13C`-MFA 登记和 uptake-normalized 定量 ecGSMM 验证数据；现有独立验证仅支持定性通路能力

## 项目所有者合并决定

- 状态：待决定
- 决定人：项目所有者
- 日期：待定
- 明确结论或原话：尚未请求或获得合并授权
- 附加条件：不得把 provisional 参数化状态解释为生物学验证或发布

## 合并门禁

- [ ] 所有提交分类有效，所有 `major` 提交均通过独立子智能体审查
- [x] 所有 `routine` 提交均通过自动范围检查且未包含实质变更（本分支无 routine）
- [ ] 合并前新的分支级累计差异验收和 CI 通过
- [ ] 检查后无实质修改
- [ ] 项目所有者明确允许合并
