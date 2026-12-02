# 预处理边界：校验对齐归数据层，算法专属变换留算法内部

`components/dataprocess/` 仅负责与算法无关的基础有效性校验（文件可读性、维度一致性、无 NaN 坐标、非负计数、`slice_id` 合法性）以及多输入间的基因名交集对齐；诸如 `log-normalization`、Top-G 高变基因筛选、坐标归一化等与算法数学假设强绑定的变换保留在各算法目录（如 `components/algorithms/stinr/`）内部，并在 `preprocessing_requirements.md` 中显式声明。

## Considered Options

- **统一在数据层做完归一化与高变基因筛选**：看似减少重复代码，但不同空间组学算法对输入分布假设迥异（例如 STINR 的 Poisson 反卷积损失需要原始计数 `Y`，而重构损失需要式 (1) 归一化矩阵 `X`），强行前置会破坏算法语义并导致重复归一化。

## Consequences

- `AnnData`（`.h5ad`）在数据层与算法层之间始终传递**原始非负计数矩阵 `X`**，保证下游任意算法都能拿到无损原始计数。
- 每个新接入算法必须在 `preprocessing_requirements.md` 中写清内部自行完成的变换，避免工作流重复执行。
