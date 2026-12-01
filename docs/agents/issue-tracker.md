# Issue Tracker: GitHub

本仓库的 Issue 和 Spec 统一托管在 GitHub Issues（`Omni-S-n/Omni-S`）中，所有操作均通过 `gh` CLI 完成。

## 操作约定

- **创建 Issue**：`gh issue create --title "..." --body "..."`。多行正文请使用 heredoc 或文件传入。
- **查看 Issue**：`gh issue view <number> --json number,title,body,labels,comments`。
- **列出 Issue**：`gh issue list --state open --json number,title,body,labels,comments --jq '[.[] | {number, title, body, labels: [.labels[].name], comments: [.comments[].body]}]'`，按需配合 `--label` 与 `--state` 过滤。
- **建立父子关系（sub-issue）**：使用 `gh issue create --parent <parent> ...`，或事后执行 `gh issue edit <parent> --add-sub-issue <child>`（需要 `gh` 2.94+）。旧版 `gh` 可回退至：`gh api --method POST repos/<owner>/<repo>/issues/<parent>/sub_issues -F sub_issue_id=<child-db-id>`（这里的 id 为数字类型的 database id，见下方 **Blocking** 说明）。若平台未开启 sub-issue，则在子 Issue 正文顶部注明 `Part of #<parent>`。
- **阻塞依赖（Blocking）**：优先使用 GitHub 原生的 **issue dependencies**（在 UI 中可视化展示）。添加阻塞边：`gh issue create --blocked-by <n>,<n> ...` 或 `gh issue edit <child> --add-blocked-by <blocker>`（`gh` 2.94+）。旧版 `gh` 使用：`gh api --method POST repos/<owner>/<repo>/issues/<child>/dependencies/blocked_by -F issue_id=<blocker-db-id>`，其中 `<blocker-db-id>` 为阻塞 Issue 的数字 **database id**（通过 `gh api repos/<owner>/<repo>/issues/<n> --jq .id` 获取，注意不是 `#number` 也不是 `node_id`）。若原生依赖不可用，回退至在子 Issue 正文顶部写 `Blocked by: #<n>, #<n>`。当某个 Ticket 的所有前置阻塞 Issue 均已关闭时，该 Ticket 视为解除阻塞（unblocked）。
- **统计未关闭的阻塞项**：`gh api repos/<owner>/<repo>/issues/<n> --jq .issue_dependencies_summary.blocked_by`（仅统计 open 状态的 blocker，返回 `0` 表示可开始）。注意 `gh issue view <n> --json blockedBy` 会包含已关闭的 blocker，需过滤：`--jq '[.blockedBy.nodes[] | select(.state == "OPEN")] | length'`。
- **评论 Issue**：`gh issue comment <number> --body "..."`
- **添加 / 移除标签**：`gh issue edit <number> --add-label "..."` / `--remove-label "..."`
- **关闭 Issue**：先用 `gh issue comment <number> --body "..."` 写明关闭说明，再执行 `gh issue close <number>`（对已关闭的 Issue 直接使用 `gh issue close --comment` 会静默丢弃评论且返回 0）。

在本地克隆仓库内运行 `gh` 时，会自动从 `git remote -v` 推断目标仓库。

**安全红线**：只向用户自己的仓库（`Omni-S-n/Omni-S`）提交 Issue，严禁提交到 `mattpocock/skills` 或其他非本人拥有的仓库。若仓库为 fork，首次执行 `gh issue create` 前需先用 `gh repo view --json nameWithOwner` 确认目标仓库，如非用户本人仓库需先与用户确认。

## 将 Pull Request 作为 Triage 入口

**PRs as a request surface: no.** _（若本仓库需要将外部 PR 视作功能请求纳入 `/triage` 队列，可改为 `yes`。）_

当设为 `yes` 时，PR 沿用与 Issue 相同的标签和状态流转，使用对应的 `gh pr` 命令：

- **查看 PR**：先 `gh pr view <number>`，再 `gh pr view <number> --comments`（非 TTY 环境下 `--comments` 仅输出评论不含正文），以及 `gh pr diff <number>` 查看改动。
- **列出待 Triage 的外部 PR**：`gh api --paginate 'repos/{owner}/{repo}/pulls?state=open' --jq '.[] | select(.author_association | IN("OWNER","MEMBER","COLLABORATOR") | not) | {number, title, author: .user.login, author_association, labels: [.labels[].name]}'`。
- **评论 / 打标 / 关闭**：`gh pr comment`、`gh pr edit --add-label`/`--remove-label`、`gh pr close`。

GitHub 的 Issue 与 PR 共用同一套编号空间，遇到裸编号 `#42` 时，可先尝试 `gh pr view 42`，失败再回退到 `gh issue view 42`。

## 当 Skill 要求 "publish to the issue tracker"

创建对应的 GitHub Issue。

## 当 Skill 要求 "fetch the relevant ticket"

按上方 **查看 Issue** 的命令读取内容。

## Wayfinding 操作规范（供 `/wayfinder` 使用）

**Map（决策地图）** 对应单个主 Issue，其下的决策 Ticket 为该 Issue 的子 Issue（child issues）。

- **Map**：带有 `wayfinder:map` 标签的单个 Issue，正文包含 Destination / Notes / Decisions so far / Not yet specified / Out of scope。创建命令：`gh issue create --label wayfinder:map`。
- **Child ticket**：作为 Map 的 GitHub sub-issue 挂载（见上方 **建立父子关系**）。若未开启 sub-issue，则在 Map 正文的 task list 中列出，并在子 Issue 顶部写 `Part of #<map>`。标签为 `wayfinder:<type>`（`research` / `prototype` / `grilling` / `task`）。认领时指派给当前推进的开发者。
- **Blocking**：见上方 **阻塞依赖** 约定。
- **Frontier 查询**：查询 Map 下所有 open、无 assignee 且 open blocker 数为 0 的子 Issue（按 Map 顺序，取第一个）：`gh api --paginate repos/{owner}/{repo}/issues/<map>/sub_issues --jq '.[] | select(.state == "open" and (.assignees | length) == 0 and .issue_dependencies_summary.blocked_by == 0) | "#\(.number) \(.title)"'`。若未开启 sub-issue，则从 Map 的 task list 读取并过滤掉已有 assignee 或 `Blocked by` 仍有 open Issue 的项。
- **认领（Claim）**：会话的第一次写操作必须是 `gh issue edit <n> --add-assignee @me`。
- **解决（Resolve）**：先 `gh issue comment <n> --body "<answer>"` 记录结论，再 `gh issue close <n>` 关闭，最后在 Map 正文的 `Decisions so far` 中追加一条带链接的一句话摘要（context pointer）。
