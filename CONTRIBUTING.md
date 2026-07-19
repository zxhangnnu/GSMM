# 贡献与验收流程

## 一项修改的完整生命周期

1. 保持工作区干净，从 `main` 创建一个单一目的的分支。
2. 修改代码、研究资料或配置，并同步补充来源和测试。
3. 运行验证，更新 `CHANGELOG.md`，暂存明确的修改范围并拟定详细提交备注。
4. 按风险和影响把提交标为 `routine` 或 `major`。`routine` 通过自动范围检查后直接提交；`major` 交给新的独立子智能体复核暂存差异、验证证据和备注。
5. `major` 只有在子智能体返回 `PASS` 且暂存 tree 未变化后才能提交；失败则修正并重新审查。不得拆分或误标实质变更以规避审查。
6. 将分支推送到私有 GitHub 仓库；分支达到可评审状态时可以创建 PR。
7. CI、讨论和分支级检查完成后，由项目所有者决定是否最终合并。
8. 获得明确合并授权后才能合并；合并后删除变更分支并开始下一项修改。

可用 `scripts/git/start-change.sh <type/slug>` 创建分支。重大提交使用 `scripts/git/commit-change.sh`，符合自动范围限制的小修使用 `scripts/git/commit-routine.sh`。

## 分支命名

格式为 `<type>/<short-description>`：

- `feat/`：新增用户可见能力
- `fix/`：修复错误
- `loop/`：围绕一个明确验收目标的完整工程或研究循环
- `research/`：调研、证据或实验设计
- `data/`：数据获取、清洗或数据定义
- `model/`：代谢模型或酶参数变更
- `docs/`：仅文档
- `refactor/`、`test/`、`build/`、`ci/`、`chore/`：相应工程变更

一个分支只解决一个可独立验收的目标。`loop/` 分支允许包含调研、代码、模型、测试和文档等多个检查点提交，只要它们共同服务于同一个循环目标；不要为每次微小编辑创建分支。不同验收目标必须拆分。

## 提交格式

标题遵循 Conventional Commits，长度不超过 100 个字符：

```text
model(reconstruction): add draft biomass reaction

Changes: Add the first evidence-backed biomass reaction definition.

Method: Map measured composition to model metabolites and normalize coefficients.

Validation: Mass-balance checks pass and coefficients sum to the documented basis.

Review-Scope: major

Review-Agent: /root/commit_review_model_biomass

Review-Verdict: PASS

Reviewed-Tree: 0123456789abcdef0123456789abcdef01234567

Reviewed-Message: 0123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef
```

每次提交都必须说明改了什么、如何改、如何验证，并记录 `Review-Scope`。`major` 绑定独立子智能体审查过的 Git tree 和提交备注哈希；`routine` 记录为什么不改变行为、模型、数据、科学结论、协议、治理或发布状态。阶段性未完成内容使用分支提交保存，不用含糊的 `update`、`misc` 或 `fix stuff`。

`routine` 默认只允许自动检查确认的 `README.md`、`CHANGELOG.md` 和通用图表索引 README 小修，并限制文件数、改动行数、普通文件模式和 Git LFS pointer；研究、数据、协议、治理、模型和 QA 文档不在白名单内。以下任一情况必须标为 `major`：

- 修改 `src/`、`scripts/`、`workflow/`、`config/`、`tests/`、`models/`、`data/`、`references/`、CI、钩子或依赖；
- 修改研究协议、治理、决策、验收记录、模型 manifest、QA 门禁或发布状态；
- 改变科学结论、模型行为、数据/参数含义、测试判定语义或可复现流程；
- 超出 routine 自动阈值，包含删除/重命名、二进制或 Git LFS 文件；
- 无法确定是否属于非实质小修。

## 验收定义

`major` 提交级验收由独立子智能体负责，关注范围、可复现性、测试、数据来源、风险，以及提交备注和实际差异是否一致；`routine` 由自动范围检查和提交者声明约束。每个分支准备合并时仍由新的独立子智能体验收累计差异。项目所有者不逐条验收提交，只在分支准备合并时决定是否合并；沉默或未回复不视为合并授权。

## 私有与公开

远端仓库初始必须为 `private`。改为 `public` 前需独立进行发布审查，至少确认许可证、第三方数据许可、敏感信息扫描、文档完整性、可复现性及引用信息；对应分支通过子智能体审查后，仍需项目所有者明确决定合并并授权公开。
