# 贡献与验收流程

## 一项修改的完整生命周期

1. 保持工作区干净，从 `main` 创建一个单一目的的分支。
2. 修改代码、研究资料或配置，并同步补充来源和测试。
3. 运行验证，更新 `CHANGELOG.md`，形成带详细正文的提交。
4. 将分支推送到私有 GitHub 仓库，供双方查看；此时不创建 PR。
5. 在 `docs/reviews/` 建立验收记录：项目所有者和技术验收方都标记为通过。
6. 双方验收后才创建 PR；PR 仍需检查通过并解决讨论后才能合并。
7. 合并后删除变更分支，开始下一项修改。

可用 `scripts/git/start-change.sh <type/slug>` 创建分支，使用 `scripts/git/commit-change.sh` 生成规范提交。

## 分支命名

格式为 `<type>/<short-description>`：

- `feat/`：新增用户可见能力
- `fix/`：修复错误
- `research/`：调研、证据或实验设计
- `data/`：数据获取、清洗或数据定义
- `model/`：代谢模型或酶参数变更
- `docs/`：仅文档
- `refactor/`、`test/`、`build/`、`ci/`、`chore/`：相应工程变更

一个分支只解决一个可独立验收的问题。细小但属于同一验收目标的修改可以放在同一分支；不同目标必须拆分。

## 提交格式

标题遵循 Conventional Commits，长度不超过 100 个字符：

```text
model(reconstruction): add draft biomass reaction

Changes: Add the first evidence-backed biomass reaction definition.

Method: Map measured composition to model metabolites and normalize coefficients.

Validation: Mass-balance checks pass and coefficients sum to the documented basis.
```

每次提交必须说明改了什么、如何改、如何验证。阶段性未完成内容使用分支提交保存，不用含糊的 `update`、`misc` 或 `fix stuff`。

## 验收定义

项目所有者验收关注目标、结果和研究方向；技术验收关注范围、可复现性、测试、数据来源与风险。两项都必须有明确的“通过”记录，沉默或未回复不视为通过。

## 私有与公开

远端仓库初始必须为 `private`。改为 `public` 前需独立进行发布审查，至少确认许可证、第三方数据许可、敏感信息扫描、文档完整性、可复现性及引用信息；公开动作本身也必须经过双方验收。
