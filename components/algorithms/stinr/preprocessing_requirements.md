# 前置预处理需求说明（遵循 ADR-0001）

依据 `docs/adr/0001-preprocessing-boundary.md` 与 `contracts/data/spatial_data_schema.md`（v0.2），STINR 算法的预处理边界划分如下：

## 1. 由数据层（`components/dataprocess/`）完成的前置步骤

1. **格式与结构校验**：确保输入 `.h5ad` 可正常读取，维度一致，且包含 `adata.obs["sample_id"]`、`adata.obs["slice_id"]`（从 1 开始的整数）、`adata.obsm["spatial"]`（形状 `(N, 2)`，无 NaN/Inf）及 `adata.uns["omni_s"]`。
2. **原始计数保留**：`adata.X` 必须保持为**原始非负 RNA 计数矩阵 `Y`**（严禁提前做 log-normalization 或 z-score），因为 STINR 的 Poisson 反卷积负对数似然损失直接依赖原始计数与 spot 文库大小 `sum(Y)`。
3. **跨输入基因交集对齐**：若提供可选单细胞参考矩阵 `sc_ref`（`.csv`，第一列为 `cell_type`），由数据层先行完成与 `adata.var_names` 的基因名交集对齐（算法内部亦会在列顺序/子集上做二次对齐保护）。

## 2. 保留在 STINR 算法内部自行执行的变换

1. **式 (1) 对数归一化（Log-Normalization）**：在 `run.py` 内部对原始非负计数 `Y` 计算 `X_norm = log(scale_factor * Y / sum(Y) + 1)`（默认 `scale_factor = 10000.0`，对全零 spot 做防除零安全保护），同时将原始计数 `Y` 与 `X_norm` 分别写入输出 `layers["raw_counts"]` 与 `layers["log_norm"]`。
2. **3D 空间坐标归一化**：将二维坐标 `(x, y)` 与离散切片编号 `slice_id` 分别线性归一化到 `[-1, 1]` 区间（单切片或常值轴安全置 `0.0`），拼接为 SIREN INR 的 3D 输入 `V`（形状 `(N, 3)`）。
3. **单细胞参考行归一化**：若提供 `sc_ref`，在模型构建时对每个细胞类型的参考表达谱按行归一化为基因概率分布，保证 Poisson 率参数的数值稳定性。
