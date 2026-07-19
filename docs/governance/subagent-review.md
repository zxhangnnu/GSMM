# 提交风险分级与子智能体审查协议

## 目标

通过 `Review-Scope` 把提交分为 `routine` 和 `major`，只对重大变更执行逐提交独立子智能体审查，同时保留所有分支合并前的独立累计验收。项目所有者不需要逐条验收提交，只负责分支最终是否合并。

## 分类规则

`routine` 仅适用于严格白名单内的小型、非实质修正：不改变可执行行为、模型/数据/参数、科学结论、协议、治理、测试判定或发布状态，并通过 `scripts/git/validate-routine-change.sh` 的路径、普通文件模式、Git LFS pointer、规模和 diff 检查。当前白名单仅含顶层 `README.md`、`CHANGELOG.md`、`reports/figures/README.md` 和 `reports/tables/README.md`；研究、数据、协议、治理、模型和 QA 文档一律不属于 routine。提交必须记录：

```text
Review-Scope: routine
Review-Reason: <why this is demonstrably non-substantive>
```

以下变更一律为 `major`：代码、脚本、工作流、配置、测试语义、模型、数据、参考资源、研究协议、治理、决策、验收、CI/钩子、版本化工件、manifest、QA/发布状态，以及超过 routine 阈值或无法明确判定的变更。不得把同一实质变更拆成多个 routine 提交规避审查。

## 重大提交审查

### 主代理必须提供

- 当前分支和任务目标；
- 已暂存文件列表及 `git diff --cached`；
- `git write-tree` 得到的完整 tree SHA-1；
- `prepare-review.sh` 根据拟定备注得到的 SHA-256 `Reviewed-Message`；
- 实际运行的检查、命令和结果；
- 拟定的 `Subject`、`Changes`、`Method` 和 `Validation`；
- 已知限制、未解决事项和明确不在范围内的内容。

### 子智能体检查清单

1. 独立读取暂存差异，不只依赖主代理摘要。
2. 检查修改范围是否单一、完整，是否混入无关或危险内容。
3. 检查代码、脚本、研究来源、数据处理和模型变更的正确性与可复现性。
4. 复核运行过的验证是否足以覆盖风险；必要时自行运行非破坏性检查。
5. 逐项对照提交备注，确认没有遗漏、夸大、错误归因或虚假“通过”。
6. 检查敏感信息、大文件、许可证和数据来源风险。

### 结论格式

只有不存在阻塞问题时才返回：

```text
Verdict: PASS
Reviewed-Tree: <40-character tree SHA-1>
Reviewed-Message: <64-character message SHA-256>
Review-Agent: <canonical subagent id>
Checks: <independently verified evidence>
Commit-Message: MATCH
```

存在问题时返回 `Verdict: FAIL`，列出具体文件、原因和修正要求，不得给出带条件的 `PASS`。主代理修正后必须重新暂存、重新计算 tree，并启动新的子智能体复核；旧结论自动失效。

### 强制绑定

提交钩子会把 `Reviewed-Tree` 与提交瞬间的 `git write-tree` 比较，并重算 `Subject`、`Changes`、`Method`、`Validation` 的 `Reviewed-Message`。任何文件、模式、暂存范围或核心提交备注在审查后改变都会导致提交失败。主代理只能在获得真实 `PASS` 后写入 `Review-Agent` 和 `Review-Verdict`，不得伪造或复用其他提交的审查结果。

## 分支级门禁

`routine` 只豁免逐提交子智能体审查，不豁免验证、提交说明、历史卫生检查、CI 或分支级独立验收。准备合并、发布模型、创建大版本或公开仓库时，新的独立子智能体必须检查累计差异和所有 routine/major 分类是否真实。
