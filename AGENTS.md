# GSMM Agent Rules

本文件适用于仓库中的所有自动化代理与后续 Codex 会话。

## 修改前

1. 阅读 `README.md`、`CONTRIBUTING.md` 和 `docs/governance/version-control.md`。
2. 执行 `git status --short --branch`，保留所有不属于当前任务的用户修改。
3. 每个独立目标从 `main` 新建一个分支；完整工程循环优先使用 `loop/<序号>-<目标>`，不得直接修改 `main`。
4. 分支名必须使用 `loop/`、`feat/`、`fix/`、`docs/`、`research/`、`data/`、`model/`、`refactor/`、`test/`、`build/`、`ci/` 或 `chore/` 前缀。

## 修改中

- 原始数据只读保存；派生数据必须能够由脚本或工作流重建。
- 任何下载的数据、文献、参数和模型都要记录来源、版本、许可证或访问日期。
- 核心逻辑进入 `src/gsmm/`，一次性命令入口进入 `scripts/`，探索性工作进入 `notebooks/`。
- 不得把密钥、访问令牌、个人凭据、受限数据或未授权的大文件加入 Git。
- 不得为方便而跳过测试、删除已有验证或覆盖用户工作。

## 修改后

1. 运行与变更风险相称的检查并记录结果。
2. 更新相关说明、决策记录和 `CHANGELOG.md`。
3. 使用 Conventional Commits，并在正文分别写明 `Changes:`、`Method:`、`Validation:`。
4. 暂存明确的文件范围，准备完整的提交备注，并按 `docs/governance/subagent-review.md` 将提交分为 `routine` 或 `major`。
5. `routine` 只允许自动白名单内、不改变可执行行为、模型/数据/参数、科学结论、协议、治理或发布状态的小型文字、格式和链接修正；必须记录 `Review-Scope: routine` 和 `Review-Reason:`，通过自动范围检查后可直接提交。
6. `major` 包括影响模型或科学结论、数据/参数、可执行逻辑、测试语义、协议/治理、版本化工件/发布，以及超过 routine 自动阈值的提交。每个 `major` 提交前必须启动新的独立子智能体审查；只有返回 `PASS` 后才能提交，并记录 `Review-Scope: major`、`Review-Agent:`、`Review-Verdict: PASS`、`Reviewed-Tree:` 和 `Reviewed-Message:`。审查后 tree 或提交备注变化必须重新审查。
7. 主代理不得把实质变更拆小或误标为 `routine` 以规避审查；有疑问时按 `major` 处理。
8. 完成一个逻辑单元后主动提交；不把无关修改混入同一提交。
9. 变更分支可以自动推送并创建 PR，供持续检查和讨论。

## 合并门禁

- 每个提交都有合法 `Review-Scope`；所有 `major` 提交都有与其 tree 一致的子智能体 `PASS` 记录，所有 `routine` 提交均通过自动范围检查。
- 分支检查、CI 和讨论均已完成，且 `docs/reviews/` 中存在分支级验收记录。
- 每个准备合并或发布的分支仍必须由新的独立子智能体执行累计差异验收，不因其中只有 `routine` 提交而豁免。
- 只有项目所有者明确决定“可以合并”后，才允许合并或启用自动合并；沉默不视为授权。
- 禁止直接提交或推送 `main`。
- 仓库公开属于独立发布变更，必须另开分支、通过子智能体审查，并由项目所有者决定是否合并和执行公开。
