# Omni-S Demo1（STINR）零基础手把手操作指南

> 本指南面向**零基础或刚接触空间组学与工作流工程**的同学。你可以把它当作一份“照着复制命令就能跑通”的操作说明书，每一步都会说明**为什么做、怎么操作、以及成功长什么样**。

---

## 0. 先用 1 分钟看懂我们在跑什么

论文 **STINR**（*Deciphering Spatial Transcriptomics via Implicit Neural Representation*, CVPR 2025）用隐式神经表示（INR）把空间转录组数据变成一个连续函数：输入每个 **Spot（观测点）** 的二维空间坐标 `(x, y)` 和 **Slice（组织切片）** 编号 `slice_id`，神经网络就能同时完成 3 件事：
1. **基因表达重构与去噪**（输出 `reconstructed_expression.h5ad`）
2. **空间域识别（Spatial Domain Detection）**（对隐空间 `Z` 做高斯混合聚类，输出 `spatial_domains.csv`）
3. **细胞类型反卷积（Cell-type Deconvolution）**（结合单细胞参考表达矩阵 `B`，推断每个 Spot 内各细胞类型占比，输出 `cell_proportions.csv`）

在 `Omni-S` 项目中，我们把 STINR 严丝合缝地放进了团队标准的 **5 阶段工程链路**：

```text
[1. 数据层] 原始/模拟数据 (.h5ad + 可选单细胞参考 .csv)
     │
     ▼
[2. 预处理校验] components/dataprocess/validate_and_align.py
     │  (只做基础校验 + 基因对齐，绝不破坏原始计数，见 ADR-0001)
     ▼
[3. 双层包装执行] components/runtime/wrapper/wrapper.py
     │  └── 调用 components/algorithms/stinr/run.py (STINR 核心训练与推理)
     │  └── 自动收集日志、校验必选输出、写出标准 JSON 报告
     ▼
[4. 科研分析评估] components/analysis/evaluate_stinr.py (计算 MSE / ARI / MAE)
     │
     ▼
[5. 可视化出图] components/visualizations/plot_stinr_results.py (生成 4 合 1 综合图)
```

---

## 1. 准备工作：打开终端并切到 `demo1` 分支

### 第 1 步：打开终端（PowerShell）并进入仓库目录

按键盘 `Win + X`，选择 **终端（Terminal）** 或 **Windows PowerShell**，输入下面两行命令（每输一行按回车）：

```powershell
cd D:\Omni-S
git status
```

- **预期看到**：`On branch demo1`。
- 如果你当前不在 `demo1` 分支，运行：
  ```powershell
  git checkout demo1
  ```

### 第 2 步：激活已经配好的 `pytorch` Conda 环境

你的电脑上已经装好了带有 PyTorch + CUDA（RTX 5060 GPU）+ `scanpy` / `anndata` 的 `pytorch` 环境：

```powershell
conda activate pytorch
```

验证环境是否正常（复制整行运行）：

```powershell
python -c "import torch, anndata, scanpy, sklearn, matplotlib, yaml; print('PyTorch:', torch.__version__, 'CUDA可用:', torch.cuda.is_available())"
```

- **预期看到**：`PyTorch: 2.8.0+cu128 CUDA可用: True`（不报错即表示环境完全就绪！）。
- 如果你在另一台新电脑上从零配置环境，只需执行：
  ```powershell
  conda create -n omni-s-stinr python=3.10 -y
  conda activate omni-s-stinr
  pip install -r components/algorithms/stinr/requirements.txt matplotlib
  ```

---

## 2. 一键跑通 Demo1（零下载门槛：模拟双切片数据）

为了让你不用折腾几百 MB 的真实数据下载就能立刻看到完整效果，我们准备了自动生成极小模拟数据的脚本和一键运行入口：

```powershell
python tests/run_demo1_local.py --run-id run_demo1
```

### 运行过程说明（约 15–30 秒）
屏幕会依次打印 4 个阶段：
1. **Step 1/4**：如果 `tests/fixtures/synthetic_st/` 下还没有模拟数据，自动生成 2 张切片（共 384 个 Spot、60 个基因、4 个空间域、4 种细胞类型）。
2. **Step 2/4**：执行 `validate_and_align.py`，确认数据无 NaN、无负值、元信息完整，并对齐单细胞参考矩阵的基因列。
3. **Step 3/4**：通过通用 `Runtime Wrapper` 启动 STINR，在 RTX 5060 GPU 上训练 300 轮，校验全部必选输出文件并写出 `stinr_report.json`。
4. **Step 4/4**：计算量化评估指标（`metrics.json`），并画出 **4 合 1 预期可视化图**。

### 运行完成后，去哪里看结果？
全部产物都保存在 `D:\Omni-S\runs\run_demo1\`（该目录已被 `.gitignore` 忽略，不会污染 Git 仓库）：

| 文件路径 | 作用说明 |
|---|---|
| `runs/run_demo1/reports/stinr_report.json` | 平台级统一运行报告（符合 `error_schema.json` v1.0），确认 `"status": "SUCCESS"` |
| `runs/run_demo1/logs/stinr/stinr_demo1_synthetic.stdout.log` | STINR 训练过程的标准输出日志 |
| `runs/run_demo1/outputs/stinr/reconstructed_expression.h5ad` | STINR 重构后的标准 `AnnData` 文件（含重构表达 `X`、原始计数、隐空间 `Z`、空间域） |
| `runs/run_demo1/outputs/stinr/spatial_domains.csv` | 每个 Spot 的空间坐标与预测空间域编号表格（可用 Excel 打开） |
| `runs/run_demo1/outputs/stinr/cell_proportions.csv` | 每个 Spot 内 4 种细胞类型的反卷积占比表格（每行之和 = 1） |
| `runs/run_demo1/outputs/analysis/metrics.json` | 量化评估指标（重构 MSE、相关系数、空间域 ARI/NMI、反卷积 MAE） |
| `runs/run_demo1/outputs/figures/stinr_demo1_overview.png` | **4 合 1 综合可视化结果图**（双击即可看图！） |

---

## 3. 如何看懂 4 合 1 预期可视化图片

![STINR Demo1 4-in-1 Expected Visualization](assets/stinr_demo1_overview.png)

图片包含 4 个子图（展示 Slice 1 的 2D 多切片视图，严格标注为 Spot 级）：
- **Panel A（左上）Observed / Noisy Gene Expression**：原始观测的基因表达（包含约 20% 随机 dropout 缺失与泊松噪声），能看到明显的“麻点/空洞”。
- **Panel B（右上）STINR Reconstructed / Denoised Expression**：经过 STINR 隐式神经表示重构后的同一基因表达，原本缺失的噪点被平滑恢复，且边界保持清晰（右上角标出 `Gene MSE`）。
- **Panel C（左下）Spatial Domain Detection**：基于隐空间 `Z` 做高斯混合模型（GMM）聚类的空间分区结果，角标显示与真实标注的一致性指标 **ARI**（越接近 `1.0` 说明分区越准确）。
- **Panel D（右下）Cell-type Deconvolution**：主导细胞类型在组织切片上的空间占比分布（色条范围 `0` 到 `1`）。如果你后续跑真实数据时没有提供单细胞参考表，该面板会自动降级展示隐空间主成分 `Latent Z (PC1)`。

---

## 4. 运行自动化验收测试（验证正常链路 + 3 类报错拦截）

如果你想一次性验证“正常能跑通 + 出错能精准报错不吞异常”，直接运行：

```powershell
python -m unittest -v tests/test_e2e_stinr.py
```

你会看到 5 项测试全部 `ok`：
1. `test_01_full_e2e_pipeline_success`：端到端全链路跑通
2. `test_02_fault_injection_missing_input`：故意给不存在的文件 → 自动归类为 `INPUT_ERROR`
3. `test_03_fault_injection_invalid_parameter`：故意把 `epochs` 设为 `0` → 自动归类为 `PARAMETER_ERROR`
4. `test_04_fault_injection_missing_required_output`：模拟算法假成功（返回 0 但漏写文件）→ 自动拦截为 `OUTPUT_ERROR` 并返回非零退出码
5. `test_05_nextflow_and_docker_static_consistency`：核对 Nextflow 流程和 Dockerfile 路径一致

另外也可以运行数据层专项单元测试：

```powershell
python -m unittest -v tests/test_data_layer.py
```

---

## 5. 进阶：接入真实公开数据集（人类 DLPFC 10x Visium）

等你把模拟数据玩熟了，想跑论文 Section 3.3 的真实人类大脑皮层 **DLPFC** 数据（如切片 `#151673`），按下面 3 步操作即可（**注意：真实大文件必须放在仓库外部目录，例如 `D:\SpatialData\`，切勿放进 `D:\Omni-S\`**）：

### 步骤 A：下载真实数据
从 spatialLIBD（`http://spatial.libd.org/spatialLIBD/`）或 10x Genomics 官网下载任意 DLPFC 切片的 Visium 目录（包含 `filtered_feature_bc_matrix.h5` 和 `spatial/` 文件夹）或 `.h5ad` 文件，放到 `D:\SpatialData\DLPFC_151673\`。

### 步骤 B：转换为 Omni-S 标准格式（`.h5ad` v0.2）

```powershell
python components/data/converters/dlpfc_to_omni_s.py `
  --input D:\SpatialData\DLPFC_151673 `
  --output D:\SpatialData\DLPFC_151673_omni_s.h5ad `
  --sample-id DLPFC_151673 `
  --slice-id 1
```

### 步骤 C：用一键脚本跑真实数据（无需单细胞参考也可直接跑空间域识别！）

```powershell
python tests/run_demo1_local.py `
  --run-id run_dlpfc_151673 `
  --sample-id DLPFC_151673 `
  --input D:\SpatialData\DLPFC_151673_omni_s.h5ad
```

*(如果你也准备好了单细胞参考矩阵 `sc_ref.csv`，只需在命令末尾加上 `--sc-ref D:\SpatialData\sc_ref.csv` 即可同时启用细胞类型反卷积！)*

---

## 6. 未来上 Linux 服务器：用 Nextflow + Docker 跑标准工作流

本仓库已经把服务器部署所需的全部工作流与镜像文件准备好了，迁到安装了 Docker 和 Nextflow 的 Linux 服务器后，只需两步：

```bash
# 1. 构建 STINR 算法镜像
docker build -f docker/stinr/Dockerfile -t omni-s/stinr:0.1.0 .

# 2. 用 Nextflow 启动完整 DAG 流程（支持 -resume 断点续跑）
nextflow run workflows/nextflow/main.nf \
  -profile server \
  -resume \
  --run_id run_server_001 \
  --sample_id demo1_synthetic \
  --input tests/fixtures/synthetic_st/synthetic_st.h5ad \
  --sc_ref tests/fixtures/synthetic_st/sc_reference.csv
```

---

## 7. 目录速查表（遵循 `main` 仓库结构）

| 目录 / 文件 | 负责角色 | Demo1 内容 |
|---|---|---|
| `GLOSSARY.md` | 领域建模 | 项目统一规范术语表 |
| `docs/adr/0001-preprocessing-boundary.md` | 架构决策 | 预处理边界决策记录 |
| `contracts/data/spatial_data_schema.md` | 数据契约 | v0.2 `AnnData` 键位与辅助参考表规范 |
| `components/data/converters/dlpfc_to_omni_s.py` | 数据层 | 真实 DLPFC / Visium 数据转换器 |
| `components/dataprocess/validate_and_align.py` | 数据层 | 基础有效性校验与基因交集对齐 |
| `components/algorithms/stinr/` | 算法层 | STINR 核心实现、Wrapper `run.py` 与三类交付物 |
| `components/runtime/wrapper/wrapper.py` | 异常捕获 | 通用双层 Runtime Wrapper 与 JSON 报告生成 |
| `workflows/nextflow/` & `docker/stinr/` | 工作流/基建 | Nextflow DSL2 模块化流程与 STINR Dockerfile |
| `components/analysis/evaluate_stinr.py` | 科研分析 | 重构 / 空间域 / 反卷积量化指标计算 |
| `components/visualizations/plot_stinr_results.py` | 可视化 | 4 合 1 综合可视化结果图生成脚本 |
| `tests/fixtures/generate_synthetic_st.py` | 测试样例 | 极小体积双切片模拟数据生成器 |
| `tests/test_e2e_stinr.py` & `tests/run_demo1_local.py` | 联调验收 | 全链路 + 故障注入验收测试 & 本机一键试跑脚本 |
