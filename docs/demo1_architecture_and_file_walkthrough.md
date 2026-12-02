# Omni-S Demo1（STINR）全流程与逐文件超详细编写解析

> 本解析按**真实开发顺序（第 0 阶段 → 第 6 阶段）**，把 `demo1` 分支里的**每一个核心文件**拆开讲透：它**为什么存在**、**怎么写出来的**、**关键函数在干什么**、以及**数据如何交给下一个文件**。你可以对照着它完整走完一遍全流程。

---

## 全景数据与控制流（先建立上帝视角）

```mermaid
flowchart TD
    subgraph S0["第 0 阶段：契约与规矩（先签合同再开工）"]
        G["GLOSSARY.md<br/>统一术语表"]
        ADR["docs/adr/0001-preprocessing-boundary.md<br/>预处理边界决策"]
        DS["contracts/data/spatial_data_schema.md<br/>v0.2 AnnData 契约"]
        ES["contracts/error/error_schema.json<br/>v1.0 错误报告契约"]
    end

    subgraph S1["第 1 阶段：数据层"]
        GEN["tests/fixtures/generate_synthetic_st.py<br/>生成双切片模拟数据 + SC 参考"]
        CONV["components/data/converters/dlpfc_to_omni_s.py<br/>真实 DLPFC/Visium 数据转换"]
        VAL["components/dataprocess/validate_and_align.py<br/>基础校验 + 基因交集对齐（不动原始计数）"]
    end

    subgraph S23["第 2 & 3 阶段：双层包装 + STINR 算法核心"]
        WRAP["components/runtime/wrapper/wrapper.py<br/>通用 Runtime Wrapper（抓日志/查输出/映错误码）"]
        RUN["components/algorithms/stinr/run.py<br/>STINR 专属入口（log-norm / 坐标归一化 / GMM）"]
        MOD["src/original_algorithm/model.py & networks.py<br/>SIREN INR + Encoder-Decoder + Poisson 反卷积"]
        SPEC["三类交付物：config / input_spec / output_spec /<br/>error_mapping / requirements / runtime 等"]
    end

    subgraph S5["第 5 阶段：科研分析与可视化（完全解耦）"]
        EVAL["components/analysis/evaluate_stinr.py<br/>计算 MSE / ARI / NMI / MAE"]
        PLOT["components/visualizations/plot_stinr_results.py<br/>绘制 4 合 1 综合可视化 PNG"]
    end

    subgraph S46["第 4 & 6 阶段：编排、容器与验收"]
        NF["workflows/nextflow/main.nf + modules/*.nf<br/>Nextflow DSL2 流水线 + docker/stinr/Dockerfile"]
        LOC["tests/run_demo1_local.py<br/>本机一键试跑器"]
        E2E["tests/test_e2e_stinr.py<br/>全链路 + 3 类故障注入验收测试"]
    end

    S0 -.约束全队.-> S1
    S0 -.约束全队.-> S23
    S0 -.约束全队.-> S5

    GEN -->|synthetic_st.h5ad + sc_reference.csv| VAL
    CONV -.真实数据路径.-> VAL
    VAL -->|aligned.h5ad + aligned_sc_reference.csv| WRAP
    WRAP -->|subprocess 调用| RUN
    SPEC -.提供参数/输出清单/错误映射.-> WRAP
    RUN -->|调用训练与推理| MOD
    MOD -->|X_rec, Z, P| RUN
    RUN -->|reconstructed_expression.h5ad + CSV/NPY| EVAL
    RUN -->|reconstructed_expression.h5ad + CSV| PLOT
    EVAL -->|metrics.json| PLOT
    WRAP -->|stinr_report.json v1.0| E2E
    NF -.生产环境编排上述全部步骤.-> WRAP
    LOC -.本机环境编排上述全部步骤.-> WRAP
```

---

## 第 0 阶段：契约、术语与架构决策（写第一行代码前必须先写完的 5 个文件）

> **为什么先写这 5 个文件？** 多人协作如果先写代码，最后一定接不上。这 5 个文件就是全队的“合同”。

| 文件 | 编写内容与核心设计 | 谁来消费它 |
|---|---|---|
| [GLOSSARY.md](../GLOSSARY.md) | 定义 5 个核心领域词：`Spot`、`Slice`、`Spatial Domain`、`Cell-type Deconvolution`、`Two-Layer Wrapper`，并明确列出 `_Avoid_` 禁用同义词（防止把 Spot 叫成单细胞、把多切片吹成真 3D）。 | 全体成员（代码命名、图表标题、文档） |
| [0001-preprocessing-boundary.md](../docs/adr/0001-preprocessing-boundary.md) | 记录架构决策 **ADR-0001**：`dataprocess/` 只做校验和基因对齐，始终传递**原始非负计数矩阵**；`log-normalization`、坐标缩放留在算法内部，避免破坏 Poisson 计数假设或重复归一化。 | 数据层、算法层 |
| [spatial_data_schema.md](../contracts/data/spatial_data_schema.md) | 升级到 **v0.2**，精确规定 `.h5ad` 每个键位：`X`（原始非负计数）、`obs_names`（唯一 Spot ID）、`obs["sample_id"]`、`obs["slice_id"]`（≥1 整数）、`obsm["spatial"]` `(N,2)`、`uns["omni_s"]`（含 `granularity`/`coord_unit`/`is_true_3d`），以及可选单细胞参考 `.csv` 格式。 | 数据层、算法层、分析可视化层 |
| [error_schema.json](../contracts/error/error_schema.json) | 仓库原有 v1.0 JSON Schema：规定每个任务报告必须含 `schema_version="1.0"`、`run_id`、`task_id`、`sample_id`、`algorithm`、`execution`、`diagnostics`、`outputs`、`error`（9 大错误码枚举）。 | 异常捕获层、工作流层、E2E 测试 |
| [error_codes.py](../components/runtime/common/error_codes.py) | 仓库原有枚举定义：`ErrorCode`（9 种）与 `DEFAULT_RETRYABLE`（仅 `RESOURCE_ERROR` 默认可重试）。 | `wrapper.py` |

---

## 第 1 阶段：数据层（从零造数据 → 外部数据翻译 → 基础校验与基因对齐）

### 1.1 极小模拟数据生成器：[generate_synthetic_st.py](../tests/fixtures/generate_synthetic_st.py)

- **编写目的**：让全队在无需下载 GB 级真实数据时，1 秒生成一份 < 100 KB、结构完全合法、且带有真实答案（Ground Truth）的双切片测试数据。
- **关键编写逻辑**：
  1. `_build_sc_reference(rng)`（[L55-L63](../tests/fixtures/generate_synthetic_st.py#L55-L63)）：构造 `4 × 60` 的单细胞参考表达矩阵 `B`。每种细胞类型分配 15 个高表达 marker 基因（表达值 `8.0~15.0`，背景 `0.4~1.2`），让反卷积任务有清晰的生物信号。
  2. `_generate_slice(slice_id, b_mat, rng)`（[L66-L118](../tests/fixtures/generate_synthetic_st.py#L66-L118)）：
     - 生成 `16 × 12 = 192` 个网格 Spot，间距 10 像素；第 2 张切片故意加入微小平移（`+1.5, -1.0`）与高斯抖动，模拟真实多切片未严格对齐的场景。
     - 按 2D 象限划出 4 个连续空间域 `Domain_0..Domain_3`。
     - 用高斯核平滑距离 + 区域主导权重构造真实细胞类型占比 `p_true`（每行和为 1）。
     - 通过 `mu = p_true @ b_mat` 叠加空间正弦渐变和测序深度因子，再用 `rng.poisson(lam)` 采样出**非负整数原始计数**，并随机把 20% 的元素置零模拟空间转录组常见的 dropout 缺失！
  3. 组装并写出 `synthetic_st.h5ad`（含 `obs["slice_id"]`、`obs["ground_truth_domain"]`、`obsm["spatial"]`、`obsm["ground_truth_proportions"]`、`uns["omni_s"]`）与 `sc_reference.csv`。

### 1.2 真实数据转换器：[dlpfc_to_omni_s.py](../components/data/converters/dlpfc_to_omni_s.py)

- **编写目的**：打通真实公开数据（如论文 Section 3.3 的人类大脑皮层 DLPFC 10x Visium）。
- **关键编写逻辑**：
  - 自动识别输入是 `.h5ad` 文件还是 10x Visium 文件夹（优先 `scanpy.read_visium`，缺少图像文件时优雅回退到 `read_10x_h5` / `read_10x_mtx` + 读取 `spatial/tissue_positions*.csv`）。
  - 自动补齐 `obs["sample_id"]`、`obs["slice_id"]`、`uns["omni_s"]`，如果原数据含 `layer_guess`/`ground_truth`/`Region` 列则映射为 `obs["ground_truth_domain"]`。
  - 原样保留原始计数矩阵，绝不做归一化。

### 1.3 基础有效性校验与对齐：[validate_and_align.py](../components/dataprocess/validate_and_align.py)

- **编写目的**：作为进入算法前的“安检门”，把脏数据挡在门外，并在提供单细胞参考时完成基因对齐。
- **关键函数拆解**：
  - `_validate_expression_matrix`（[L70-L83](../components/dataprocess/validate_and_align.py#L70-L83)）：同时兼容稀疏矩阵（`scipy.sparse`）和稠密矩阵，检查无 `NaN/Inf`、无负数。
  - `_validate_spatial`（[L86-L95](../components/dataprocess/validate_and_align.py#L86-L95)）：确认 `obsm["spatial"]` 存在、形状严格为 `(N, 2)`、全有限值。
  - `_validate_obs_metadata`（[L98-L124](../components/dataprocess/validate_and_align.py#L98-L124)）：确认 `slice_id` 为 `>= 1` 的整数（排除布尔值/NaN），`sample_id` 非空。
  - `_validate_omni_s_uns`（[L127-L140](../components/dataprocess/validate_and_align.py#L127-L140)）：确认 `uns["omni_s"]` 包含 `granularity`、`coord_unit`、`is_true_3d`。
  - 基因交集对齐：若传入 `--sc-ref`，检查参考表非负有限，按 `adata.var_names` 顺序取交集（若交集 `< 10` 个基因则直接报 `ValidationError` 并以非零退出码终止），分别写出 `aligned.h5ad` 和 `aligned_sc_reference.csv`。

### 1.4 数据层单元测试：[test_data_layer.py](../tests/test_data_layer.py)

- **编写目的**：用 8 个 `unittest` 用例锁死数据层质量，覆盖：模拟数据契约合规、稀疏/稠密矩阵对齐且原始计数零改动、负数/NaN/缺字段拦截、DLPFC `.h5ad` 与 Visium 目录转换并联动 `validate_and_align.py`。

---

## 第 2 阶段：算法层 STINR（从论文公式到标准工程封装）

严格复制 `components/algorithms/_template/` 的目录结构，放在 `components/algorithms/stinr/` 下。

### 2.1 核心神经网络定义：[networks.py](../components/algorithms/stinr/src/original_algorithm/networks.py)

- **编写目的**：忠实实现论文 Section 2.2 & 2.3 的数学结构。
- **逐类拆解**：
  1. `DenseLayer`（[L12-L26](../components/algorithms/stinr/src/original_algorithm/networks.py#L12-L26)）与 `SineLayer`（[L29-L55](../components/algorithms/stinr/src/original_algorithm/networks.py#L29-L55)）：实现 $\sin(\omega_0 (Wx + b))$ 周期激活层，赋予网络论文 Remark 1 所述的 Lipschitz 空间/切片平滑性。
  2. `_build_inr`（[L58-L83](../components/algorithms/stinr/src/original_algorithm/networks.py#L58-L83)）：构造 3D 坐标到基因表达的 SIREN MLP $f_\theta: \mathbb{R}^3 \to \mathbb{R}^G$（默认宽度 200、深度 4，末层前含瓶颈层）。
  3. `DeconvNet`（[L86-L246](../components/algorithms/stinr/src/original_algorithm/networks.py#L86-L246)）：
     - `self.inr` ($f_\theta$)：输入 `(x, y, slice_id)`，输出重构表达 `x_rec`；
     - `self.gene_encoder` ($g_\omega$)：2 层 Sine-MLP，将 `x_rec` 压缩为低维隐空间 `z`；
     - `self.decoder` ($q_\kappa$)：辅助重构网络，逼迫 `z` 保留全局表达信息；
     - `self.deconv_beta_layer` ($h_\phi$) + `Softmax`：仅当 `n_celltypes > 0` 时创建，输出每行和为 1 的细胞类型占比 `beta`（即论文矩阵 $P$）；
     - `self.slice_emb` + `self.deconv_alpha_layer` + `self.gamma`：建模 Spot/切片/基因级批次效应 $\beta$；
     - `forward(...)`（[L175-L231](../components/algorithms/stinr/src/original_algorithm/networks.py#L175-L231)）：计算总损失 $\mathcal{L}_{\text{total}} = \mathcal{L}_{\text{rec}} + w_{\text{reg}}\mathcal{L}_{\text{reg}} + w_{\text{deconv}}\mathcal{L}_{\text{deconv}}$。当 `basis is None`（无单细胞参考）时，自动跳过 $\mathcal{L}_{\text{deconv}}$ 优雅降级。

### 2.2 训练与推理管理器：[model.py](../components/algorithms/stinr/src/original_algorithm/model.py)

- **编写目的**：把 PyTorch 设备管理、随机种子固定、基矩阵行归一化、训练循环与异常检查封装成干净的 `STINRModel`。
- **关键函数**：
  - `set_seed(seed)`（[L15-L24](../components/algorithms/stinr/src/original_algorithm/model.py#L15-L24)）：同时固定 Python、NumPy、PyTorch CPU/CUDA 随机种子。
  - `resolve_device(device)`（[L27-L38](../components/algorithms/stinr/src/original_algorithm/model.py#L27-L38)）：`auto` 时自动启用 RTX 5060 CUDA，无 GPU 时自动回退 CPU，绝不硬编码 `cuda:0`。
  - `STINRModel.fit_predict()`（[L132-L175](../components/algorithms/stinr/src/original_algorithm/model.py#L132-L175)）：执行 `epochs` 轮优化；每轮检测 `torch.isfinite(loss)`，一旦出现 NaN/Inf 立刻抛出 `RuntimeError`（绝不静默产出垃圾结果），训练完切换 `eval()` 返回 `STINRTrainResult(x_rec, latent_z, cell_proportions, final_loss, device)`。

### 2.3 算法标准 CLI 入口：[run.py](../components/algorithms/stinr/run.py)

- **编写目的**：作为 `Omni-S` 的“第一层包装（算法专属 Wrapper）”，把统一文件契约翻译成 `STINRModel` 需要的张量，再把结果写回标准文件。
- **执行流程（一步步看）**：
  1. `parse_args()`（[L47-L59](../components/algorithms/stinr/run.py#L47-L59)）：接收 `--input`、`--output`、`--config`、`--sc-ref`。
  2. 校验输入文件存在：不存在则向 `stderr` 打印 `FileNotFoundError: ...` 并返回退出码 `1`。
  3. `load_and_validate_config()`（[L62-L144](../components/algorithms/stinr/run.py#L62-L144)）：加载 YAML 配置并逐项检查 `epochs > 0`、`n_domains >= 2`、`inr_width > 0`、`lr > 0` 等，非法直接抛 `ValueError`（被外层映射为 `PARAMETER_ERROR`）。
  4. **算法内部预处理（遵守 ADR-0001）**：
     - 对原始计数 `Y` 做论文式 (1) log-normalization：$\log\left(\frac{M \cdot Y_{i,g}}{\sum_g Y_{i,g}} + 1\right)$（对全零 Spot 做防除零保护）；
     - 将 `(x, y, slice_id)` 用 `_normalize_to_minus1_1` 分别缩放到 `[-1, 1]` 组成 3D 坐标 `V`。
  5. 调用 `STINRModel(...).fit_predict()` 完成训练与推理。
  6. 用 `GaussianMixture(n_components=n_domains, random_state=seed)` 对隐空间 `Z` 聚类得到 `spatial_domain`。
  7. 写出 5 个标准产物到 `--output` 目录：
     - `reconstructed_expression.h5ad`（`X`=`X_rec`，`layers["raw_counts"]`=`Y`，`layers["log_norm"]`=`X_norm`，`obsm["latent_Z"]`=`Z`，`obs["spatial_domain"]`，可选 `obsm["cell_proportions"]`）
     - `spatial_domains.csv`
     - `latent_representation.npy`
     - `cell_proportions.csv`（仅当传入 `--sc-ref` 时写出）
     - `run_summary.json`

### 2.4 算法三类交付物清单（全部位于 `components/algorithms/stinr/`）

| 交付类别 | 文件 | 作用 |
|---|---|---|
| **一、工作流接口清单** | [config.yaml](../components/algorithms/stinr/config.yaml)、[input_spec.yaml](../components/algorithms/stinr/input_spec.yaml)、[output_spec.yaml](../components/algorithms/stinr/output_spec.yaml)、[preprocessing_requirements.md](../components/algorithms/stinr/preprocessing_requirements.md)、[runtime.md](../components/algorithms/stinr/runtime.md) | 声明默认超参数、输入要求、**必选/可选输出清单**（供 `wrapper.py` 校验！）、预处理边界说明和资源估算。 |
| **二、依赖与环境清单** | [requirements.txt](../components/algorithms/stinr/requirements.txt)、[system_dependencies.md](../components/algorithms/stinr/system_dependencies.md)、`weights/.gitkeep` | 供项目负责人构建 Docker 镜像；说明无预训练权重需下载，严禁向 `weights/` 提交大文件。 |
| **三、原始异常映射** | [error_mapping.yaml](../components/algorithms/stinr/error_mapping.yaml) | 声明异常翻译规则：`FileNotFoundError → INPUT_ERROR`、`ValueError → PARAMETER_ERROR`、`CUDA out of memory → RESOURCE_ERROR (retryable: true)`、`ModuleNotFoundError → ENVIRONMENT_ERROR`、`RuntimeError → ALGORITHM_ERROR`。 |

---

## 第 3 阶段：异常捕获与双层包装层（平台级“安全气囊”）

### 3.1 通用 Runtime Wrapper：[wrapper.py](../components/runtime/wrapper/wrapper.py) & [__init__.py](../components/runtime/wrapper/__init__.py)

- **编写目的**：实现 **Two-Layer Wrapper（双层包装）** 的外层。无论将来接入 10 个还是 100 个算法，都不需要在每个算法里重写日志收集、输出校验和 JSON 报告逻辑。
- **逐函数拆解执行链路**：
  1. `parse_args`（[L43-L61](../components/runtime/wrapper/wrapper.py#L43-L61)）：接收平台追踪元数据（`--run-id`、`--task-id`、`--sample-id`、`--attempt`）与路径参数（`--algorithm-dir`、`--input`、`--output-dir`、`--report-path`、`--log-dir`、`--config`、`--extra-args`）。
  2. `load_algorithm_metadata`（[L73-L90](../components/runtime/wrapper/wrapper.py#L73-L90)）：自动合并 `algorithm_dir/config.yaml` 和 `--config`，提取算法名、版本、语言。
  3. `split_extra_args`（[L93-L104](../components/runtime/wrapper/wrapper.py#L93-L104)）+ `build_command`（[L107-L126](../components/runtime/wrapper/wrapper.py#L107-L126)）：用 `shlex.split(..., posix=False)` 正确拆解含空格的 Windows 路径（如 `--sc-ref "D:\...\aligned_sc_reference.csv"`），拼出 `[sys.executable, ".../run.py", ...]`。
  4. **启动子进程 & 诊断落盘**：用 `subprocess.run` 执行并把 `stdout`/`stderr` 全量写入 `<log_dir>/<task_id>.stdout.log` 和 `.stderr.log`；调用 `extract_traceback`（[L129-L160](../components/runtime/wrapper/wrapper.py#L129-L160)）检测 Python `Traceback`，命中时单独另存 `.traceback.log`。
  5. **防“假成功”输出校验（核心亮点）**：如果子进程返回 `exit_code == 0`，自动读取 `algorithm_dir/output_spec.yaml`，核对所有 `required: true` 的文件在 `output_dir` 下是否存在且字节数 `> 0`。只要少任何一个，强行改判为 `FAILED`、`error_code = "OUTPUT_ERROR"`、返回退出码 `2`！
  6. **错误码映射**：如果子进程返回非零退出码，按顺序匹配 `algorithm_dir/error_mapping.yaml` 的 `match_exception` 与 `match_stderr_regex`；都未命中则兜底 `UNKNOWN_ERROR`。
  7. **写出合规 JSON 报告 & 转发退出码**：严格按 `error_schema.json` v1.0 写出 `--report-path`，并把非零退出码原样返回给调用方（Nextflow 或本地脚本）。

---

## 第 4 阶段：工作流编排与容器层（面向服务器的工业级交付）

### 4.1 Nextflow DSL2 模块与主入口

- [dataprocess.nf](../workflows/nextflow/modules/dataprocess.nf)：定义 `DATAPROCESS` Process，调用 `validate_and_align.py`，通过 `optional: true` 输出可选单细胞参考通道 `aligned_ref_csv`。
- [stinr.nf](../workflows/nextflow/modules/stinr.nf)：定义 `RUN_STINR` Process，严格走双层包装链调用 `wrapper.py`，把 `${task.attempt}` 传入 `--attempt`；并在 `errorStrategy` 中检查 `stinr_report.json` 的 `retryable` 字段（不可重试错误立即 `terminate`，可重试资源错误自动 `retry`）。
- [visualize.nf](../workflows/nextflow/modules/visualize.nf)：定义 `ANALYZE_AND_VISUALIZE` Process，串联 `evaluate_stinr.py` 与 `plot_stinr_results.py`，发布 `metrics.json` 和 `stinr_demo1_overview.png`。
- [main.nf](../workflows/nextflow/main.nf)：串联 `DATAPROCESS -> RUN_STINR -> ANALYZE_AND_VISUALIZE`，用 `.ifEmpty([])` 保证无 `sc_ref` 时流程不中断，并在 `workflow.onComplete` 自动写出 `metadata.json`。
- [nextflow.config](../workflows/nextflow/nextflow.config) + [local.config](../workflows/nextflow/conf/local.config) + [server.config](../workflows/nextflow/conf/server.config)：实现本地 Conda（关闭 Docker）与服务器 Docker + GPU（`--gpus all` + 随重试递增内存）一键切换。

### 4.2 算法容器定义

- [Dockerfile](../docker/stinr/Dockerfile)：基于 `pytorch/pytorch:2.5.1-cuda12.4-cudnn9-runtime`，安装 `libgomp1`、`components/algorithms/stinr/requirements.txt` 与 `matplotlib`，打上 `omni-s/stinr:0.1.0` 标准标签。
- [docker/stinr/README.md](../docker/stinr/README.md)：记录构建、单步运行、Nextflow 集成和离线 `.tar` 归档命令。

---

## 第 5 阶段：科研分析与可视化层（彻底解耦的下游消费端）

> **设计精髓**：这两个脚本完全不 `import` STINR 的任何代码，只读标准文件！将来换成 GraphST、STAGATE 等任意算法，只要输出符合契约，它们可以直接复用。

### 5.1 定量评估脚本：[evaluate_stinr.py](../components/analysis/evaluate_stinr.py)

- `_compute_reconstruction_metrics`（[L48-L72](../components/analysis/evaluate_stinr.py#L48-L72)）：对比 `adata.layers["log_norm"]` 与 `adata.X`，计算 `recon_mse`、`recon_rmse`、`recon_pearson_r`。
- `_compute_spatial_domain_metrics`（[L75-L94](../components/analysis/evaluate_stinr.py#L75-L94)）：当 `obs` 同时含 `ground_truth_domain` 和 `spatial_domain` 时，计算 `spatial_domain_ari` 与 `spatial_domain_nmi`。
- `_compute_deconvolution_metrics`（[L130-L140](../components/analysis/evaluate_stinr.py#L130-L140)）：通过 `_align_proportions` 按 Spot ID 和细胞类型列名严格对齐后，计算 `deconv_mae` 与 `deconv_pearson_r`。
- 输出格式化 `metrics.json` 并在终端打印评估摘要。

### 5.2 4 合 1 综合可视化脚本：[plot_stinr_results.py](../components/visualizations/plot_stinr_results.py)

- 强制使用 `matplotlib.use("Agg")` 非交互后端（保证无图形界面的 Linux 服务器也能正常出图），全英文标题与标签避免 Windows 缺中文字体乱码。
- `_select_slice`（[L62-L75](../components/visualizations/plot_stinr_results.py#L62-L75)）：统一标准化 `1 / 1.0 / "1"` 并过滤出指定切片。
- `_select_gene`（[L78-L93](../components/visualizations/plot_stinr_results.py#L78-L93)）：未指定 `--gene` 时自动挑选该切片内方差最高的高变基因。
- 绘制 `2×2`（4 合 1）科研图：
  - **Panel A**：原始/含噪表达（`layers["log_norm"]`）
  - **Panel B**：STINR 重构去噪表达（`adata.X`，与 Panel A 共享色标范围，方便肉眼直观看去噪效果，角标显示 `Gene MSE`）
  - **Panel C**：空间域识别结果（离散调色板 + 图例 + 角标 `ARI`）
  - **Panel D**：主导细胞类型空间占比热力图（色标严格锁定 `[0, 1]`）；若未提供单细胞参考，自动对隐空间 `Z` 做 PCA 画出 `Latent Z (PC1)` 并明确标注 `No scRNA-seq Reference`。
- 主标题显式标注 `Slice 1 (2D Multi-slice View, Spot-level)`，严格遵守 `GLOSSARY.md`。

---

## 第 6 阶段：本机一键运行器与端到端验收测试

### 6.1 本机一键试跑脚本：[run_demo1_local.py](../tests/run_demo1_local.py)

- **编写目的**：在未安装 Nextflow/Docker 的 Windows 电脑上，用纯 Python 1:1 复现 Nextflow 的 4 步执行顺序（生成模拟数据 → `validate_and_align.py` → `wrapper.py -> stinr/run.py` → `evaluate_stinr.py` + `plot_stinr_results.py`），并将所有运行产物归档到 `runs/<run_id>/`（已被 `.gitignore` 忽略）。

### 6.2 端到端 + 故障注入验收测试：[test_e2e_stinr.py](../tests/test_e2e_stinr.py)

- **编写目的**：用 5 个自动化测试用例给整个 `demo1` 上“质量保险”：
  1. `test_01_full_e2e_pipeline_success`：走完完整 4 步，调用 `validate_error_report_schema` 严格校验 JSON 报告符合 `error_schema.json` v1.0，校验 5 个算法输出、评估指标与 PNG 图全部生成。
  2. `test_02_fault_injection_missing_input`：故意给不存在的文件 → 断言非零退出码 + `error_code == "INPUT_ERROR"`。
  3. `test_03_fault_injection_invalid_parameter`：故意把 `epochs` 改为 `0` → 断言非零退出码 + `error_code == "PARAMETER_ERROR"`。
  4. `test_04_fault_injection_missing_required_output`：构造一个只打印成功并返回 `0` 但不写文件的假算法 → 断言 `wrapper.py` 成功拦截为 `error_code == "OUTPUT_ERROR"` 并返回非零退出码。
  5. `test_05_nextflow_and_docker_static_consistency`：静态核查 Nextflow 全部 `.nf`/`.config` 与 `Dockerfile` 引用的脚本路径和镜像名与代码库一致。

---

## 附：顺手发现的一个小优化点（供你过代码时留意）

在刚刚逐行核对 [run.py](../components/algorithms/stinr/run.py#L29-L44) 时，发现 `DEFAULT_PARAMS` 里还保留着初版默认值 `"omega_0": 1.0, "deconv_weight": 5.0, "reg_weight": 2.0`，这会覆盖 [model.py](../components/algorithms/stinr/src/original_algorithm/model.py#L68-L71) 中已经调优的 `omega_0=3.0, deconv_weight=0.1, reg_weight=1.0`。如果后续想让基因重构 MSE 更低、Panel B 细节更锐利，只需把 `run.py` 的这 3 个默认值同步对齐即可（很适合当作给算法层成员的第一个“热身 PR”任务！）。
