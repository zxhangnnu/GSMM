# 变更验收记录：loop/04-hx308-v02-evidence-evolution

## 范围

- 分支：`loop/04-hx308-v02-evidence-evolution`
- 基线：`main` 与 `origin/main` 的 `b47fa90ae056467189ab4030154eb3eb2d1b5c24`
- 验收对象：`d9d8290ecf39cdb188cc2a05456df7cb80cff379`
- 绑定内容 tree：`bfc254c304494db5d392335bcb3a09cb3e99589c`
- 目标：冻结并本地集成 iHX308 Stage 1 v0.2 的证据演化、授权本地定位、脂质/过氧化物酶体网络裁决、三层模型、任务、MEMOTE、QA 和可复现发布工件
- 不在范围内：公开仓库或推送到当前公开远端、HX308 实测 biomass/产率校准、酶容量模型、SignalP slow_sequential、把 Candidate 反应升级为实验支持

## 验证证据

| 检查 | 命令或方法 | 结果 | 日期 |
| --- | --- | --- | --- |
| 工作区范围 | `git diff main...d9d8290`、merge-base 与远端同步检查 | PASS；基线为共同祖先，267 个文件，工作区 clean | 2026-07-18 |
| 提交历史 | `scripts/git/validate-reviewed-history.sh main d9d8290` | PASS；14/14 major，14 个不同 Review-Agent，tree/message 绑定全部有效 | 2026-07-18 |
| 自动化测试 | `.venv/modeling/bin/python -m pytest -q` | PASS；298 passed、2 个已知非阻塞 warnings、7 subtests passed | 2026-07-18 |
| 模型与 manifest | 独立重算 14 个模型工件、67 个 QA 工件、28 个输入的 bytes/SHA-256 | PASS；109/109 匹配 | 2026-07-18 |
| 模型结构 | 三层 SBML 独立 load/write/read；比较集合、化学、bounds、GPR 和 FBA | PASS；simulation-ready 默认 biomass objective `0.5662252452469283` | 2026-07-18 |
| 代谢任务与网络 QA | 用冻结 definition/binding 独立重跑 Full 与 simulation-ready | PASS；两层均 17/17，能量、活跃普通反应平衡、层间不变量与 round-trip 均通过 | 2026-07-18 |
| MEMOTE | 核对 MEMOTE 0.17.0 exit code、模型 SHA 和 score | PASS；Full `0.7250392840656895`、simulation-ready `0.9136866854188498`、high-confidence `0.5097693539641105` | 2026-07-18 |
| 注释无损 | 父版本到最终模型逐实体原始 annotation 字符串比较并核对 12,798 行账本 | PASS；实体删除、化学/bounds/GPR 漂移及原字符串损失均为 0 | 2026-07-18 |
| 授权定位边界 | 重算授权包/许可证 SHA，执行 gzip/tar path-safety，核对仓库路径和 9,326 条运行覆盖 | PASS；受限软件、权重、许可证、持有人信息和 HX308 序列未进入 Git | 2026-07-18 |
| 外部数据与敏感性 | 核对 MNXref/Rhea 等外部载荷哈希、Git 跟踪范围与 credential patterns | PASS；大型载荷仅登记来源/版本/bytes/SHA，未进入 reviewed tree | 2026-07-18 |
| 远端状态 | `git fetch --prune origin`、`gh repo view` | `main` 已同步；origin 当前为 PUBLIC，因此本轮禁止 push/PR，远端 CI 未触发；同名本地历史检查及更完整测试均 PASS | 2026-07-18 |

## 提交审查概况

- 状态：PASS
- 提交数：14
- `routine` 提交数及自动范围检查结果：0
- `major` 提交数：14
- 含有效 `Review-Agent` / `Review-Verdict` / `Reviewed-Tree` / `Reviewed-Message` 的 `major` 提交数：14/14
- 独立审查者：14 个，不重复
- 异常：无；全部提交实际涉及治理、协议、代码、数据、模型、QA 或版本化工件，major 分类真实

## 分支级检查

- 状态：PASS
- 验收方：`/root/branch_review_v02`
- 日期：2026-07-18
- 基线：`b47fa90ae056467189ab4030154eb3eb2d1b5c24`
- 验收头：`d9d8290ecf39cdb188cc2a05456df7cb80cff379`
- 绑定内容 tree：`bfc254c304494db5d392335bcb3a09cb3e99589c`
- 检查结论：Stage 1 v0.2 的累计差异、逐提交审查、来源、授权边界、三层模型、任务、MEMOTE、QA、manifest、安全与文档声明均通过；`technical_build_status=PASS`、`release_status=RELEASE_READY`，无 release blockers。
- 合并建议：提交并独立审查本记录后，可将分支 fast-forward 合并到本地 `main`；不得把分支、main 或 v0.2 工件推送到当前公开 origin。

## 已知限制

- `RELEASE_READY` 仅表示 Stage 1 v0.2 的网络化学、拓扑、证据追踪和工程 QA 通过，不代表 HX308 实测 biomass、脂质组成、增长率、产率或酶容量已经校准。
- 27 条 PBOX 新反应仍为 C 级 Candidate topology completion，未验证 GPR 不进入 high-confidence 或 ecGEM 解释。
- high-confidence 仅 15 条反应，17 项任务均明确为 `NOT_CONFIGURED`；其角色与 simulation-ready 不同。
- SignalP slow_sequential 模型未提供；定位仍有 5,433 条冲突进入复核队列。
- 完整重建依赖仓库外冻结的公共数据库、原始输入和授权环境；manifest 已登记版本与哈希，但载荷不随 Git 分发。
- 当前 origin 为 PUBLIC，与未完成公开发布审查的治理要求冲突；本轮合并授权不等于公开或推送授权。

## 项目所有者合并决定

- 状态：明确允许本地 `main` 合并
- 决定人：项目所有者 zxhangnnu
- 日期：2026-07-18
- 原话：“完成分支级累计验收，拉取提交。合并到主分支做v0.2”
- 解释：授权在累计验收和验收记录逐提交审查通过后，把本分支 fast-forward 合并到本地 `main`，形成 iHX308 Stage 1 v0.2 稳定线；不授权在当前公开 origin 上推送、创建 PR 或公开发布 v0.2。

## 合并门禁

- [x] 所有提交分类有效，14/14 major 提交均通过不同独立子智能体审查
- [x] 分支级累计检查通过，内容 tree 已绑定
- [x] 本地 required-history 检查和完整自动化测试通过；远端因公开状态未推送或触发 CI
- [x] 分支级检查后模型、数据、代码和科学结论无实质修改；仅新增本验收记录及对应 changelog
- [x] 项目所有者明确允许合并到本地 `main`
