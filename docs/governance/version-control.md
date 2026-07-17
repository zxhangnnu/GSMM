# 版本控制与发布规范

## 不可绕过的原则

- `main` 是经项目所有者明确批准合并的稳定线，不是日常开发分支。
- 每个可独立验收的目标对应一个分支；完整循环使用 `loop/<序号>-<目标>`，提交按可回滚检查点细分。
- 修改完成并验证后主动准备提交，提交正文必须记录内容、方法和验证。
- 每个提交必须记录 `Review-Scope: routine|major`。只有不改变行为、模型/数据/参数、科学结论、协议、治理或发布状态且通过自动范围检查的小修可用 `routine`；其他提交均为 `major`。
- 每个 `major` 提交必须由新的独立子智能体审查暂存差异、验证证据和拟定备注，并绑定其审查过的 Git tree；不得通过拆分或错误分类规避审查。
- 变更分支可以推送到私有远端作为备份和审阅材料。
- 子智能体门禁和分支检查通过后可以创建 PR；PR 不等于允许合并。
- 只有项目所有者明确决定该分支可以合并后，才能执行合并。
- 直接提交或推送 `main` 被本地钩子禁止，远端还需启用分支保护。

## 标准流程

```text
main
  └─ type/change-name
       ├─ 修改与验证
       ├─ 暂存范围、计算 tree、拟定备注
       ├─ 判定 Review-Scope
       ├─ routine → 自动范围检查 → 规范提交
       ├─ major → 独立子智能体审查 → PASS 后规范提交
       ├─ 推送私有远端并创建 PR
       ├─ CI、分支检查与讨论
       └─ 项目所有者决定 → 合并或继续修改
```

重大提交由 `commit-change.sh` 写入 `Review-Scope: major` 和完整审查绑定。符合 routine 限制的小修使用：

```bash
./scripts/git/commit-routine.sh \
  'docs(readme): fix protocol link text' \
  'Correct one protocol link label.' \
  'Edit documentation text only.' \
  'git diff --cached --check passed.' \
  'Non-substantive wording correction; no behavior, model, data, protocol, governance, or release change.' \
  README.md CHANGELOG.md
```

安装本仓库的钩子：

```bash
./scripts/git/install-hooks.sh
```

创建下一项修改：

```bash
./scripts/git/start-change.sh loop/001-literature-baseline
```

生成规范提交时必须显式传入本次文件范围：

```bash
./scripts/git/commit-change.sh \
  'research(scope): document literature search plan' \
  'Add the first literature-search protocol.' \
  'Define databases, queries, inclusion criteria, and evidence fields.' \
  'Reviewed the protocol against the project traceability checklist.' \
  '/root/commit_review_literature' \
  '0123456789abcdef0123456789abcdef01234567' \
  '0123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef' \
  docs/protocols/literature-search.md CHANGELOG.md
```

重大提交示例中的审查者、tree 和备注哈希不能手工编造。正确流程是先暂存文件，运行 `scripts/git/prepare-review.sh` 生成审查包，再把该包、`git diff --cached` 和验证证据交给新子智能体。`routine` 只开放顶层 README/CHANGELOG 和通用图表索引 README，由辅助脚本和提交钩子检查普通文件模式、Git LFS pointer、文件数、改动行数及删除/重命名/二进制风险；政策标记存在后，历史检查不再接受缺失 `Review-Scope` 的提交。完整规则见 `subagent-review.md`，循环级策略见 `loop-engineering.md`。

仓库不设置 10 MiB 的自定义单文件上限，也不因文件大小强制 Git LFS。科学模型、证据和序列不得为缩小文件而降低分辨率、删减内容或改变结论；是否提交大型载荷由来源许可、敏感性、可重建性和实际托管平台硬限制决定。外部数据库、原始数据和可重建中间载荷仍优先保存在仓库外，并以版本、许可证、哈希和构建命令登记。

## 自动提交的含义

Codex 在完成并验证一个逻辑修改后应主动判定 `Review-Scope`：`routine` 通过自动范围检查后提交，`major` 主动发起子智能体审查并在通过后提交，无需等待额外的“请提交”指令。自动提交不等于自动合并。工作区存在无关修改时只提交当前范围的文件。失败、不可复现或尚未验证的内容必须如实标注，不能以“已完成”提交掩盖风险。

## 验收证据

每个准备合并的分支在 `docs/reviews/` 中复制 `TEMPLATE.md`。逐提交审查证据保存在提交正文；分支级检查结果和项目所有者最终的合并决定保存在验收记录。最终检查后又发生实质修改时，必须重新检查并由项目所有者重新决定。

## GitHub 远端设置

首次创建仓库时选择 `private`，推送空 `main` 基线和变更分支。随后对 `main` 设置：

- 必须通过 PR 才能合并；
- 禁止强制推送和删除；
- 要求讨论全部解决；
- 有 CI 后要求状态检查通过；
- 不启用绕过保护或自动合并。

重大提交的子智能体审查以提交中的 agent 标识、`PASS` 结论、`Reviewed-Tree` 和 `Reviewed-Message` 为证据；routine 提交以 `Review-Reason` 和自动范围检查为证据。二者都不能伪造为 GitHub 人类审批。项目所有者的合并决定仍需明确记录。

## 公开发布门禁

私有仓库改为公开必须作为单独变更处理，并至少完成：许可证选择、第三方许可审计、历史密钥扫描、敏感数据检查、引用文件、复现说明、发布版本、子智能体审查和项目所有者合并/公开授权。在此之前仓库保持私有。
