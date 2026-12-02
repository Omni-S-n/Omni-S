# 项目级空间组学数据契约（v0.2 - Demo1 扩展）

**主责**：数据层成员  
**协同评审**：算法层成员、科研1、科研2、项目负责人  
**目标里程碑**：M2 正式定稿（本版补充 Demo1 `AnnData` 键名与基础校验约定）

---

## 1. 核心数据语义约束

1. **明确观测粒度**：每份数据集必须显式标明观测单位（`bin` / `spot` / `cell` / `transcript`），禁止将 `spot` 级数据未经证据直接宣称为单细胞级结论。
2. **对象唯一标识**：保留原始对象 ID 并建立统一 `cell_id` / `object_id`，保证基因表达、空间坐标、细胞分割结果可精确一一关联。
3. **坐标系与单位**：显式记录坐标系来源（像素坐标 vs 物理微米坐标 `µm`）及像素-物理换算比例。
4. **三维条件显式声明**：明确标注是否存在真实 `Z` 坐标或多张连续组织切片，禁止将人为拉伸厚度标记为真实 3D 坐标。

---

## 2. 细胞级分析与 3D 展示的核心字段约定

| 字段名 | 必需 | 说明 |
|---|---|---|
| `sample_id` | 是 | 样本唯一编号 |
| `cell_id` | 是 | 细胞（或观测对象）唯一标识 |
| `coordinates` | 是 | 空间坐标（2D 为 `x, y`；真实 3D 为 `x, y, z`，需注明单位） |
| `gene_expression` | 是 | 与 `cell_id` 对齐的基因表达矩阵（优先采用 `AnnData` / `.h5ad`） |
| `cell_type` | 可选 | 细胞类型注释 |
| `segmentation` | 可选 | 细胞边界多边形或分割掩膜引用 |

---

## 3. Demo1 `AnnData`（`.h5ad`）键名与辅助输入规范

主输入采用标准 `AnnData`（`.h5ad`），在数据层与算法层之间始终传递**原始非负计数矩阵**（见 `docs/adr/0001-preprocessing-boundary.md`）：

| AnnData 位置 | 必需 | 类型 / 形状 | 说明 |
|---|---|---|---|
| `adata.X` | 是 | `float32/int32` `(N, G)` | 原始非负 RNA count 矩阵 `Y`（Spot × Gene） |
| `adata.obs_names` | 是 | `str` 长度 `N` | 全局唯一观测对象 ID（`cell_id` / `object_id`） |
| `adata.var_names` | 是 | `str` 长度 `G` | 唯一基因名 |
| `adata.obs["sample_id"]` | 是 | `str` | 样本唯一编号 |
| `adata.obs["slice_id"]` | 是 | `int`（从 `1` 开始） | 切片编号（多切片场景与 2D 坐标组合为 3D 输入 `V`） |
| `adata.obs["ground_truth_domain"]` | 可选 | `str / category` | 已知空间域标注（用于计算 ARI 评估指标） |
| `adata.obsm["spatial"]` | 是 | `float32` `(N, 2)` | 二维空间坐标 `(x, y)`，严禁包含 NaN/Inf |
| `adata.uns["omni_s"]` | 是 | `dict` | 显式元数据：`schema_version`、`granularity`（如 `"spot"`）、`coord_unit`（如 `"pixel"`/`"um"`）、`pixel_to_um`、`is_true_3d`（`bool`） |

### 可选辅助输入：单细胞参考表达矩阵 `B`

- 文件格式：标准 `.csv`（UTF-8，第一列为细胞类型名 `cell_type` 作为索引，其余列为基因名，单元格为非负表达值，形状 `C × G_ref`）。
- 若提供，数据层在 `dataprocess` 阶段执行与 `adata.var_names` 的基因交集对齐；若不提供，算法可优雅降级为跳过反卷积模块。

---

## 4. 待 M2 补充细化的内容

- 各平台（Xenium / Stereo-seq / Visium HD / CosMx / MERFISH）原始字段到统一字段的映射表（依赖科研1交付）。
- 面向更多平台的自动化读取器与大规模数据分块校验策略。
