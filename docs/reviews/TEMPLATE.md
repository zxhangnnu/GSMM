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

## 提交审查概况

- 状态：待检查
- 提交数：
- `routine` 提交数及自动范围检查结果：
- `major` 提交数：
- 含有效 `Review-Agent` / `Review-Verdict` / `Reviewed-Tree` / `Reviewed-Message` 的 `major` 提交数：
- 异常：

## 分支级检查

- 状态：待验收
- 验收方：独立子智能体
- 日期：
- 检查结论：
- 已知限制：

## 项目所有者合并决定

- 状态：待决定
- 决定人：
- 日期：
- 明确结论或原话：
- 附加条件：

## 合并门禁

- [ ] 所有提交分类有效，所有 `major` 提交均通过独立子智能体审查
- [ ] 所有 `routine` 提交均通过自动范围检查且未包含实质变更
- [ ] 分支级检查和 CI 通过
- [ ] 检查后无实质修改
- [ ] 项目所有者明确允许合并
