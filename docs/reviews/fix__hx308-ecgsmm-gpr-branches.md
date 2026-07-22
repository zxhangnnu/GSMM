# 变更验收记录：fix/hx308-ecgsmm-gpr-branches

## 范围

- 分支：`fix/hx308-ecgsmm-gpr-branches`
- 目标：修复历史 v0.5 的部分 GPR 分支裁剪，并将 ML-kcat 身份从位置编号
  加固为 reaction+direction+genes 稳定键，发布独立的 provisional v0.5.1
  candidate，并重新执行基因必需性与全套 ecGSMM 工程门禁
- 不在范围内：HX-308 定量生理拟合、蛋白池实验标定、`13C`-MFA、
  calibrated model 发布或合并

## 验证证据

| 检查 | 结果 | 日期 |
| --- | --- | --- |
| 工作区卫生 | `git diff --check` PASS；仅明确任务路径进入暂存范围 | 2026-07-22 |
| 聚焦回归 | GPR 分支保留、缺序列整反应回退、稳定 ML branch key、真实 COBRA 删除结果、阈值可行性见证均通过 | 2026-07-22 |
| 全仓测试 | 331 passed；7 subtests passed；2 expected warnings | 2026-07-22 |
| 字节级重建 | 重建前后 SBML SHA-256 均为 `0b3d1f807ae9a15075447426a8583b8eba11f8544213d54ae448c1d76f86f8e0` | 2026-07-22 |
| 显式膨胀不变量 | `3,015−2,106+10,505+2,946+1,644+1=16,005` reactions；`2,576+2,946+1,644+1=7,167` metabolites；构建时硬断言 PASS | 2026-07-22 |
| GPR 结构 | 7,887 个 eligible branches 全部约束；0 partially pruned reactions；逐方向 DNF 与底模相同 | 2026-07-22 |
| 参数绑定 | 710 个冻结 ML 参数按 reaction+direction+genes 稳定匹配；BRENDA 优先级不变 | 2026-07-22 |
| canonical 数值验证 | `PASS_WITH_DECLARED_GAPS`；无限池恢复底模；化学、objective、bounds、round-trip、蛋白使用均通过 | 2026-07-22 |
| canonical 任务 | 17/17 PASS | 2026-07-22 |
| 参数敏感性 | 11/11 objectives optimal；68/68 endpoint tasks PASS；GLPK presolve+dual、`1e-9` tolerance 和任务模式写入 summary | 2026-07-22 |
| 能量安全 | 10/10 可构造耗散测试 PASS_NO_CYCLE；0 error | 2026-07-22 |
| 独立定性验证 | 4/4 PASS；`PASS_QUALITATIVE_WITH_QUANTITATIVE_GAPS` | 2026-07-22 |
| geckopy | 隔离 `hx308-geckopy3` 环境 PASS；1,644 proteins；objective 差值 `3.84e-10` | 2026-07-22 |
| v0.5 历史删除对照 | 8,240 solves optimal；1%/10% 无限池比底模多 `A1893/A8211/A8521`；预期 FAIL | 2026-07-22 |
| v0.5.1 删除门禁 | schema v2 对任一非 optimal 删除硬失败并排除其分类；本次 8,240 solves optimal；1%/10% 五场景均为同一 42 genes；base/infinite Jaccard 1.0；PASS | 2026-07-22 |

## 环境决定

- `opensyn4090` 保持现有 COBRA/NumPy/Pandas/PyTorch 栈，无新增冲突。
- 论文版 geckopy 继续使用既有 `hx308-geckopy3` 隔离环境；未把其旧
  NumPy/Pandas pins 合入主环境。
- CatPred/TurNuP 外部环境、模型权重与 v0.5 哈希绑定预测载荷复用不变。

## 提交审查概况

- 风险分类：`major`
- 提交数：计划 1
- 独立逐提交审查：实际 PASS 与 tree/message 绑定以提交元数据为准
- 本记录不自报审查结论；审查后任何 tree 或核心备注变化均必须重审

## 分支级检查与合并状态

- 本轮不申请合并、推送或发布。
- 合并前仍需新的累计差异验收、CI 和项目所有者明确授权。
- 已知限制：无 HX-308 总蛋白、绝对蛋白组、uptake-normalized 定量表型
  或 `13C`-MFA；未知复合体 copy number 仍按每 AND leaf 一份处理。

## 合并门禁

- [ ] 当前 major 提交获得与最终 tree/message 一致的独立子智能体 PASS
- [ ] 合并前新的分支级累计差异验收和 CI 通过
- [ ] 项目所有者明确允许合并
