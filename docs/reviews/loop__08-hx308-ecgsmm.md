# 变更验收记录：loop/08-hx308-ecgsmm

## 范围

- 分支：`loop/08-hx308-ecgsmm`
- 验收对象：本分支 major 提交的独立 tree/message 绑定审查
- 目标：审查通用 ecGSMM 协议，构建并验证 provisional eciHX308，部署可复用的外部参数工具
- 不在范围内：HX-308 蛋白池拟合、`13C`-MFA 校准、独立表型验证、模型发布或合并

## 验证证据

| 检查 | 命令或方法 | 结果 | 日期 |
| --- | --- | --- | --- |
| 工作区范围 | `git diff --check` 与明确路径暂存 | 通过 | 2026-07-22 |
| 新增单元测试 | `PYTHONPATH=src opensyn4090/bin/python -m pytest -q tests/test_enzyme_constraints.py` | 9 passed；包含双同工酶共享上界与正/反向非零下界回归 | 2026-07-22 |
| 全仓自动化测试 | `PYTHONPATH=src .venv/modeling/bin/python -m pytest -q` | 307 passed；7 subtests passed；2 warnings | 2026-07-22 |
| canonical 数值验证 | `opensyn4090/bin/python scripts/validate_hx308_ecgsmm.py` | `PASS_WITH_DECLARED_GAPS` | 2026-07-22 |
| bounds/目标/化学结构 | crosswalk 与 SBML arm 逐方向核验 | 2,607 个方向组均保留聚合 bounds；目标系数、化学计量均通过 | 2026-07-22 |
| geckopy 表示对齐 | `hx308-geckopy3/bin/python scripts/validate_hx308_geckopy_compatibility.py ...` | `PASS`；1,480 proteins；差值 `3.13e-17` | 2026-07-22 |
| 字节级重建 | 连续两次运行 `build_hx308_ecgsmm.py` 并计算 SHA-256 | 两次均为 `1c7afc1311a6fb11a119675079b0c962fbcc99c00fcdebb1487b92609768093a` | 2026-07-22 |
| CatPred 部署 | 官方归档 SHA-256、GPU import、production kcat checkpoint load | `PASS_CHECKPOINT_GPU_LOAD` | 2026-07-22 |
| TurNuP 部署 | Zenodo MD5/SHA-256、GPU import、单条本地预测 | `PASS_GPU_PREDICTION`；6.728155 s^-1 self-test | 2026-07-22 |

## 提交审查概况

- 状态：本记录不自报逐提交结论；实际 PASS 与 tree/message 绑定以提交元数据为准
- 提交数：计划 1
- `routine` 提交数及自动范围检查结果：0
- `major` 提交数：计划 1
- 含有效 `Review-Agent` / `Review-Verdict` / `Reviewed-Tree` / `Reviewed-Message` 的 `major` 提交数：提交完成后由钩子和提交元数据确认
- 异常：无；Conda 克隆冲突已回滚并改用隔离 venv

## 分支级检查

- 状态：本轮不申请合并或发布，累计差异验收留待合并前新的独立子智能体
- 验收方：待定
- 日期：待定
- 检查结论：待定
- 已知限制：无 HX-308 总蛋白/绝对蛋白组、`13C`-MFA 登记和独立 ecGSMM 验证数据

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
