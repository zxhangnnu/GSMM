# 变更验收记录：<branch>

## 范围

- 分支：`<type/change-name>`
- 验收对象：`<commit SHA or immutable tag>`
- 目标：<single acceptance goal>
- 不在范围内：<explicit exclusions>

## 验证证据

| 检查 | 命令或方法 | 结果 | 日期 |
| --- | --- | --- | --- |
| 工作区范围 | `git diff main...HEAD` | 待检查 | YYYY-MM-DD |
| 自动化测试 | `<command>` | 待检查 | YYYY-MM-DD |
| 研究/模型复核 | `<method>` | 待检查 | YYYY-MM-DD |

## 项目所有者验收

- 状态：待验收
- 验收人：
- 日期：
- 明确结论或原话：
- 附加条件：

## 技术验收

- 状态：待验收
- 验收方：Codex
- 日期：
- 检查结论：
- 已知限制：

## PR 门禁

- [ ] 项目所有者验收通过
- [ ] 技术验收通过
- [ ] 验收后无实质修改
- [ ] 允许创建 PR
