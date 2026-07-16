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
4. 暂存明确的文件范围，计算 `git write-tree`，准备完整的提交备注。
5. 为每次提交启动一个新的独立子智能体，按 `docs/governance/subagent-review.md` 检查暂存差异、验证证据和拟定备注。主代理不得代替子智能体自审。
6. 只有子智能体返回 `PASS` 后才能提交；提交必须记录 `Review-Agent:`、`Review-Verdict: PASS`、`Reviewed-Tree:` 和 `Reviewed-Message:`。审查后 tree 或提交备注发生变化必须重新审查。
7. 完成一个逻辑单元后主动提交；不把无关修改混入同一提交。
8. 变更分支可以自动推送并创建 PR，供持续检查和讨论。

## 合并门禁

- 每个提交都有与其 tree 一致的子智能体 `PASS` 记录。
- 分支检查、CI 和讨论均已完成，且 `docs/reviews/` 中存在分支级验收记录。
- 只有项目所有者明确决定“可以合并”后，才允许合并或启用自动合并；沉默不视为授权。
- 禁止直接提交或推送 `main`。
- 仓库公开属于独立发布变更，必须另开分支、通过子智能体审查，并由项目所有者决定是否合并和执行公开。
