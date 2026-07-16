# 版本控制与发布规范

## 不可绕过的原则

- `main` 是已共同验收的稳定线，不是日常开发分支。
- 每个可独立验收的目标对应一个分支；提交可按逻辑步骤细分。
- 修改完成并验证后主动提交，提交正文必须记录内容、方法和验证。
- 变更分支可以推送到私有远端作为备份和审阅材料。
- 双方验收前不得创建 PR；创建 PR 不等于允许合并。
- 直接提交或推送 `main` 被本地钩子禁止，远端还需启用分支保护。

## 标准流程

```text
main
  └─ type/change-name
       ├─ 修改与验证
       ├─ 规范提交
       ├─ 推送私有远端（无 PR）
       ├─ 项目所有者验收
       ├─ 技术验收
       └─ 创建 PR → 检查/讨论 → 合并 main
```

安装本仓库的钩子：

```bash
./scripts/git/install-hooks.sh
```

创建下一项修改：

```bash
./scripts/git/start-change.sh research/literature-baseline
```

生成规范提交时必须显式传入本次文件范围：

```bash
./scripts/git/commit-change.sh \
  'research(scope): document literature search plan' \
  'Add the first literature-search protocol.' \
  'Define databases, queries, inclusion criteria, and evidence fields.' \
  'Reviewed the protocol against the project traceability checklist.' \
  docs/protocols/literature-search.md CHANGELOG.md
```

## 自动提交的含义

Codex 在完成并验证一个逻辑修改后应主动提交，无需等待额外的“请提交”指令；自动提交不等于自动合并。工作区存在无关修改时只提交当前范围的文件。失败、不可复现或尚未验证的内容必须如实标注，不能以“已完成”提交掩盖风险。

## 验收证据

每个准备进入 PR 的分支在 `docs/reviews/` 中复制 `TEMPLATE.md`。项目所有者的明确通过话语、日期和范围，以及技术检查结果，都要写入记录。验收后又发生实质修改时，原验收失效，必须重新验收。

## GitHub 远端设置

首次创建仓库时选择 `private`，推送空 `main` 基线和变更分支，但不创建 PR。随后对 `main` 设置：

- 必须通过 PR 才能合并；
- 禁止强制推送和删除；
- 要求讨论全部解决；
- 有 CI 后要求状态检查通过；
- 不启用绕过保护或自动合并。

由于 Codex 不是独立 GitHub 人类账号，“双方验收”以仓库内验收记录和实际检查证据为准，不能伪造第二个 GitHub 审批。

## 公开发布门禁

私有仓库改为公开必须作为单独变更处理，并至少完成：许可证选择、第三方许可审计、历史密钥扫描、敏感数据检查、引用文件、复现说明、发布版本和双方验收。在此之前仓库保持私有。
