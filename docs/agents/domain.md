# 领域文档（Domain Docs）消费规范

本文件约定各工程 Skill 在探索 `Omni-S` 代码库时如何读取与遵循领域文档。

## 探索代码前优先阅读

- 仓库根目录的 **`GLOSSARY.md`**（单上下文布局）；若存在 **`GLOSSARY-MAP.md`**，则按需阅读其中指向的各子上下文 `GLOSSARY.md`。
- **`docs/adr/`**：阅读与当前改动模块相关的架构决策记录（ADR）。若为 multi-context 仓库，也需检查对应子上下文的 `docs/adr/`。

如果上述文件或目录尚不存在，**请静默跳过**，不要报错也不要提前催促创建。`GLOSSARY.md` 和 `docs/adr/` 由 `/domain-modeling`（通常经由 `/grill-with-docs` 或 `/improve-codebase-architecture` 触发）在术语和架构决策真正落地时按需懒创建。

## 目录结构

本仓库采用 **single-context**（单上下文）布局：

```text
Omni-S/
├── GLOSSARY.md              # 领域术语表（按需创建）
├── docs/
│   ├── adr/                 # 架构决策记录（按需创建）
│   │   ├── 0001-xxx.md
│   │   └── 0002-xxx.md
│   └── agents/              # Agent 工程协作配置
└── components/
```

## 遵循术语表（Glossary）词汇

在输出中提及领域概念时（包括 Issue 标题、Spec、重构方案、假设或测试用例命名），统一使用 `GLOSSARY.md` 中定义的规范术语，避免飘移到已明确弃用的同义词。

如果需要的概念尚未收录在 `GLOSSARY.md` 中，这通常意味着：要么正在引入项目未约定的新词（需谨慎），要么术语表存在真实缺口（可记录下来供 `/domain-modeling` 补充）。

## 显式标出 ADR 冲突

如果新方案与已有 ADR 相矛盾，必须显式提示，严禁静默覆盖：

> _与 ADR-000X（决策标题）存在冲突，建议重新评估，因为……_
