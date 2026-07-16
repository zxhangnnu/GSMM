# GSMM Agent Rules

本文件适用于仓库中的所有自动化代理与后续 Codex 会话。

## 修改前

1. 阅读 `README.md`、`CONTRIBUTING.md` 和 `docs/governance/version-control.md`。
2. 执行 `git status --short --branch`，保留所有不属于当前任务的用户修改。
3. 每个独立变更从 `main` 新建一个分支；不得直接修改 `main`。
4. 分支名必须使用 `feat/`、`fix/`、`docs/`、`research/`、`data/`、`model/`、`refactor/`、`test/`、`build/`、`ci/` 或 `chore/` 前缀。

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
4. 完成一个逻辑单元后主动提交；不把无关修改混入同一提交。
5. 推送变更分支可以自动进行，但不得创建 PR，直到双人验收记录完整。

## 合并门禁

- 项目所有者明确表示验收通过。
- Codex/技术验收确认检查通过且工作区范围正确。
- `docs/reviews/` 中存在对应变更的验收记录。
- 上述条件满足前，禁止创建 PR、合并、启用自动合并或直接推送 `main`。
- 仓库公开属于独立发布变更，必须另开分支并再次双人验收。
