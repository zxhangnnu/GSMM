# 变更验收记录：model/hx308-v01-main-reviewed

## 范围

- 分支：`model/hx308-v01-main-reviewed`
- 基线：`main` 的 `4249a411734afdeea294eee56f85e14a8750a825`
- 验收对象：内容 tree `023fa161281ad7a0dcbfcf0c7c29aa84a746d167`
- 来源分支：`loop/02-hx308-repair-disabled-chemistry` 的 `4d32d38`
- 目标：以一个受审查的 squash 集成提交，把完整可复现项目以及 `models/hx308/stage1/v0.1/` 的 full GENRE、simulation-ready GEM、XML/JSON、完整参数表、相关证据表、QA、manifest 和 README 纳入本地 `main`
- 不在范围内：公开仓库、发布正式生物学版本、声称 7 项未配置任务已通过、自动修复或激活剩余 1,052 条候选反应

## 验证证据

| 检查 | 命令或方法 | 结果 | 日期 |
| --- | --- | --- | --- |
| 内容一致性 | 比较 staged tree 与来源分支 tree；核对 522 文件路径集合 | PASS；均为 `023fa161281ad7a0dcbfcf0c7c29aa84a746d167` | 2026-07-17 |
| 自动化测试 | `PYTHONPATH=src .venv/modeling/bin/python -m pytest -q` | PASS；200 passed、2 warnings、4 subtests passed，含 5 项逐提交 CI 历史卫生回归测试 | 2026-07-17 |
| 双模型结构 | 独立加载 XML/JSON，比较 ID 集合、bounds、GPR、stoichiometry 和 annotation | PASS；full 为 4,046/3,646/1,650，simulation-ready 为 2,988/2,553/1,650；共同 2,988 条反应完全一致 | 2026-07-17 |
| 候选层隔离 | 比较 full−simulation、`hx308.simulation_active=false` 和 1,058 行裁决集合 | PASS；三者为同一 1,058 条反应，未经完整门禁重新激活为 0 | 2026-07-17 |
| 完整参数表 | 对逐反应、代谢物、基因和 summary 表执行行数、唯一 ID、字段和值复核 | PASS；与两个 COBRA 模型完全一致 | 2026-07-17 |
| QA 与来源 | 复核 23/23 manifest SHA-256/bytes、SBML、任务、MEMOTE、MNXref 与数据库资源 manifest | PASS；任务门禁保持 INCOMPLETE，MEMOTE=0.8958743038684406 | 2026-07-17 |
| 大文件 | Git LFS pointer/OID/size、物化 XML SHA-256、`git lfs fsck` | PASS；两个 v0.1 XML 均由 LFS 管理 | 2026-07-17 |
| 安全与许可 | 常见密钥模式、大文件、外部数据库 payload 和来源/许可记录 | PASS；未发现凭据，外部大载荷未入 Git，仓库仍须保持私有 | 2026-07-17 |
| 远端状态检查 | 新增与保护规则同名的 GitHub Actions workflow；本地执行相同脚本 | PASS；逐提交检查 review tree/message、diff、敏感路径、大文件和 LFS pointer，包含中间加入后删除场景 | 2026-07-17 |

## 分支级检查

- 状态：PASS
- 验收方：`/root/branch_review_v01_main`
- 日期：2026-07-17
- 绑定内容 tree：`023fa161281ad7a0dcbfcf0c7c29aa84a746d167`
- 检查结论：两个模型角色、完整参数、证据表、重建步骤、模型差集、QA、LFS、来源、安全和本地主分支集成范围均通过；内容验收后只增加本记录及远端保护规则要求的同名 CI workflow/验证脚本，模型与参数内容未改变；每个新增提交仍须由新的独立子智能体绑定最终 tree 和提交备注。
- 明确排除：外部产生的 `e677aa93e25cf8756a31d0e7cad4d4491fa50cca` 提交元数据未被审查、认可或用于 main 合并。

## 已知限制

- 两个模型仍是 Stage 1.1 草图，不是最终生物学验收版。
- 7 项任务尚未配置，7 条活跃反应仍未通过 MEMOTE mass balance。
- HX-308 实测 biomass、TAG/DPA 分子身份、代表性脂肪酸任务、净脂肪酸降解及两区室 beta-氧化任务仍待完善。
- full GENRE 中仍有 1,052 条反应需要数据库与人工审校。
- SBML 存在非致命的初始量和单位声明警告。
- 完整重建依赖未纳入 Git 的外部数据库载荷；检出两个大型 XML 需要 Git LFS。
- 仓库尚未完成公开发布所需的总许可证和第三方许可审计，必须保持私有。
- 部分证据 annotation 保留本机绝对来源路径，影响跨机器可移植性，但不包含凭据。

## 项目所有者合并决定

- 状态：明确允许本地 `main` 集成
- 决定人：项目所有者 zxhangnnu
- 日期：2026-07-17
- 原话一：“先把这两个版本对应的模型、相关的数据表格以及具体步骤的readme放到主分支里，并且放到v0.1文件夹中”
- 原话二：“同时告诉我一下这两个模型的完整相关参数”
- 解释：授权把本记录范围内的完整可复现项目和 v0.1 双模型包合并到本地 `main`；不授权公开仓库或把草图标记为正式发布版。

## 合并门禁

- [x] 内容 tree 通过独立分支级审查
- [x] 自动化测试、模型 QA、LFS 与安全检查通过
- [x] 检查后只有本验收记录及合并所需的 CI 治理文件新增，模型内容未改变
- [x] 最终集成提交将在合并前通过新的独立子智能体审查
- [x] 项目所有者明确允许合并到本地 `main`
