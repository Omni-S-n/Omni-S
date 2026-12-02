# Omni-S 从零搭建与团队协作完整指南（Demo1 团队宣讲手册）

> **本文档定位**：不是“怎么敲命令跑通脚本”的使用说明（那是 [demo1_step_by_step_guide.md](demo1_step_by_step_guide.md)），而是面向团队全体成员的**从零建站蓝图 + 角色分工手册 + 工程协作规范**。
> 哪怕成员是第一次参与多人科研工程项目，照着这份手册也能搞懂：**为什么要这么设计、自己的模块从零怎么写、如何与上下游对接、以及日常怎么用 Git 协作不踩坑。**

---

## 一、先讲清楚：为什么不能“每人写个脚本最后拼起来”？

很多科研小组做项目，习惯是“A 写个数据脚本，B 跑通论文代码，C 画几张图”，最后拼在一起时必然崩盘：
- 文件格式对不上（你输出 `.csv`，我读 `.h5ad`）；
- 报错找不着原因（算法悄悄吞掉异常返回成功，下游画出一堆全 0 废图）；
- 换台电脑就跑不起来（环境依赖没记录、大文件硬塞进 Git 把仓库撑爆）；
- 换一个新算法就得把整个流程重写一遍。

**`Omni-S` 的解法只有一句话：先定“插座标准”（契约），再各造各的“电器”（模块），最后用“配电箱”（工作流 + 双层包装）串起来。**

```text
  [契约层 contracts/ + GLOSSARY.md + docs/adr/]   ← 全队共同遵守的“插座标准”
                         │
   ┌─────────────────────┼─────────────────────┐
   ▼                     ▼                     ▼
数据层 (data/dataprocess) 算法层 (algorithms/stinr) 异常层 (runtime/wrapper)
   │                     │                     │
   └─────────────────────┼─────────────────────┘
                         ▼
         工作流与镜像层 (workflows/nextflow + docker)
                         │
                         ▼
         科研分析与可视化层 (analysis + visualizations)
```

---

## 二、从零搭建 Omni-S Demo1 的 6 步建造全流程

下面按**真实的从零建造顺序**，拆解每个角色具体怎么一步步把 `demo1` 搭出来：

### 第 0 步：搭骨架、定术语、签契约（项目负责人牵头，全员对齐）

**为什么必须最先做？** 如果接口没对齐就开工，5 个人写出来的代码必然互相接不上。

1. **初始化仓库目录结构**（见 `README.md`）：明确每人只改自己负责的目录，互不踩脚。
2. **确立数据与代码分离铁律**：
   - GitHub 只放代码、配置、契约、文档、极小测试样例（KB 级）；
   - 原始大文件（`.h5ad` / `.tif` / 模型权重 `.pt` / 运行产物 `runs/`）全部被 `.gitignore` 拦截，统一放服务器 `/Dataset/spatial-project/` 或本地仓库外目录。
3. **沉淀领域术语与架构决策**：
   - 写 [GLOSSARY.md](../GLOSSARY.md)：统一全队叫法（例如 `Spot` 不能随便叫单细胞 `Cell`，多切片 `Slice` 在无真实 Z 轴前不能吹成真 3D）。
   - 写 [ADR-0001（预处理边界）](adr/0001-preprocessing-boundary.md)：定死“校验与对齐归数据层，归一化/高变基因筛选等算法专属变换留在算法内部”。
4. **签定两份核心契约**：
   - 数据契约 [contracts/data/spatial_data_schema.md](../contracts/data/spatial_data_schema.md)：规定标准 `.h5ad` 必须包含哪些字段（`X` 存原始非负计数、`obsm["spatial"]` 存坐标、`obs["slice_id"]` 存切片号、`uns["omni_s"]` 存元数据）。
   - 错误契约 [contracts/error/error_schema.json](../contracts/error/error_schema.json)：规定所有任务无论成败都必须吐出统一格式的 JSON 报告，且错误只能归入 9 大标准错误码之一。

> **里程碑信号**：契约一签，下面 **第 1–5 步就可以 5 个人完全并行开工，不用互相干等！**

---

### 第 1 步：数据层从零怎么建？（数据层成员）

**负责目录**：`components/data/`、`components/dataprocess/`、`tests/fixtures/`

**从零建造 3 件事**：
1. **先造一份极小体积模拟数据生成器**（`tests/fixtures/generate_synthetic_st.py`）
   - *为什么要造假数据？* 真实空间组学数据动辄几百 MB～几 GB，下载慢、训练慢。先造一份只有 ~90 KB 的双切片模拟数据（384 spots × 60 genes，带已知 4 个空间域和 4 种细胞类型），全队成员几秒钟就能跑完联调。
   - *注意*：只把生成脚本提交进 Git，`.h5ad` 文件由脚本按需本地生成（遵守不提交大文件原则）。
2. **写基础校验与对齐脚本**（`components/dataprocess/validate_and_align.py`）
   - 检查文件可读、矩阵非空、无 NaN/Inf、无负值、坐标形状 `(N, 2)`、切片号合法、`uns["omni_s"]` 元数据齐全；
   - 如果传入单细胞参考矩阵 `sc_reference.csv`，做基因名交集对齐；
   - **红线**：绝不对 `adata.X` 做 log-normalization，原样保留原始计数（遵守 `ADR-0001`）。
3. **写外部真实数据转换器**（`components/data/converters/dlpfc_to_omni_s.py`）
   - 把 10x Visium / DLPFC 原始目录或外部 `.h5ad` “翻译”成符合 Omni-S v0.2 契约的 `.h5ad`。
4. **写单元测试**（`tests/test_data_layer.py`）：故意喂给它缺字段、含 NaN、含负数的脏数据，确认它能准确报错拦截。

---

### 第 2 步：算法层从零怎么建？（算法层成员）

**负责目录**：`components/algorithms/stinr/`

**从零建造的标准 4 步套路（未来接入任何新算法都照搬这 4 步！）**：
1. **复制模板**：把 `components/algorithms/_template/` 完整复制一份，改名为 `stinr/`。
2. **迁入核心源码**：把论文官方仓库（`YisiLuo/STINR`）的核心模型放进 `src/original_algorithm/`（`networks.py`、`model.py`），做好 PyTorch 新版本与 GPU/CPU 自动回退兼容，去掉硬编码路径和 GPU 编号。
3. **编写标准入口 `run.py`**：
   - 统一接收 `--input <aligned.h5ad> --output <output_dir> [--config config.yaml] [--sc-ref <ref.csv>]`；
   - 内部完成 STINR 专属的 `log-normalization` 和 3D 坐标归一化；
   - 训练并写出标准化产物（`reconstructed_expression.h5ad`、`spatial_domains.csv`、`latent_representation.npy`、`run_summary.json` 以及可选 `cell_proportions.csv`）；
   - **红线**：严禁 `try...except: pass` 吞掉报错！输入缺失或参数非法必须打印清晰异常到 `stderr` 并返回**非零退出码**。
4. **补齐三类必须交付的说明书**（缺一不可，直接决定上下游能不能接上）：
   - **给工作流成员**：`config.yaml`、`input_spec.yaml`、`output_spec.yaml`、`runtime.md`、`preprocessing_requirements.md`
   - **给项目负责人（打 Docker 镜像）**：`requirements.txt`、`system_dependencies.md`
   - **给异常捕获成员**：`error_mapping.yaml`（告诉平台：看到 `FileNotFoundError` 映射为 `INPUT_ERROR`，看到 `CUDA out of memory` 映射为可重试的 `RESOURCE_ERROR`）。

---

### 第 3 步：异常捕获与回溯从零怎么建？（异常捕获与回溯成员）

**负责目录**：`components/runtime/wrapper/`、`components/runtime/common/`

**核心概念：双层包装（Two-Layer Wrapper）**
- 算法成员只管写好 `run.py`，不需要关心日志怎么归档、JSON 报告怎么写；
- 工作流调用的是通用 `components/runtime/wrapper/wrapper.py`，再由它去启动任意算法的 `run.py`。

**从零建造 `wrapper.py` 的 4 个核心逻辑**：
1. **拉起子进程并抓全量现场**：记录 `stdout.log`、`stderr.log`，如果发现 Python 崩溃栈则单独抽出 `traceback.log`。
2. **抓“假成功”**（最容易漏掉的工程防线！）：即使 `run.py` 返回退出码 `0`，`wrapper.py` 也会自动读取该算法的 `output_spec.yaml`，逐一核对每个 `required: true` 的输出文件是否存在且非空。只要少了一个，立刻改判为 `FAILED` + `OUTPUT_ERROR` 并返回非零退出码！
3. **翻译错误码**：如果子进程返回非零退出码，读取该算法的 `error_mapping.yaml` 匹配异常名或正则；匹配不到绝不瞎猜，统一兜底为 `UNKNOWN_ERROR`。
4. **吐出标准 JSON 报告 & 转发退出码**：按 `contracts/error/error_schema.json` v1.0 写出报告，并把非零退出码原样抛给 Nextflow（这样 Nextflow 才知道要触发重试或中断）。

---

### 第 4 步：工作流与容器基础设施从零怎么建？（工作流编排 + 项目负责人）

**负责目录**：`workflows/nextflow/`、`docker/stinr/`

**从零建造 3 件事**：
1. **拆分子模块（`workflows/nextflow/modules/`）**：
   - `dataprocess.nf`：封装 `validate_and_align.py`；
   - `stinr.nf`：封装 `wrapper.py -> stinr/run.py`，并配置 `errorStrategy`（读取报告的 `retryable` 字段决定是否重试）；
   - `visualize.nf`：封装分析与出图脚本。
2. **写主流程与双环境配置**：
   - `main.nf` 用 DSL2 把 3 个 Process 串成 `DATAPROCESS -> RUN_STINR -> ANALYZE_AND_VISUALIZE`，自动生成 `metadata.json`，天然支持 `-resume` 断点续跑；
   - `conf/local.config` 关闭 Docker 供本地 Conda 调试，`conf/server.config` 开启 Docker + GPU 供 Linux 服务器正式运行。
3. **写算法镜像（`docker/stinr/Dockerfile`）**：
   - 基于官方 PyTorch CUDA 镜像，安装 `components/algorithms/stinr/requirements.txt`，镜像统一命名 `omni-s/stinr:0.1.0`，并在 `docker/stinr/README.md` 写好离线 `.tar` 归档规范。

---

### 第 5 步：科研分析与可视化从零怎么建？（科研1 & 科研2）

**负责目录**：`components/analysis/`、`components/visualizations/`

**核心原则：只消费标准输出文件，与算法内部完全解耦！**
1. **定量评估脚本**（`components/analysis/evaluate_stinr.py`）：
   - 读取 `reconstructed_expression.h5ad` 与 `cell_proportions.csv`，自动计算重构 MSE/RMSE/Pearson r、空间域 ARI/NMI、反卷积 MAE/Pearson r，输出 `metrics.json`。
2. **科研可视化脚本**（`components/visualizations/plot_stinr_results.py`）：
   - 读取标准结果文件，画出 4 合 1 综合对比图（原始表达 vs 去噪重构 vs 空间域识别 vs 细胞类型反卷积）；
   - 严格遵守 `GLOSSARY.md`，标题明确写 `Slice 1 (2D Multi-slice View, Spot-level)`，无单细胞参考时优雅降级为展示隐空间主成分 `Latent Z (PC1)`。

---

### 第 6 步：全员合体联调与故障注入验收（项目负责人统筹）

**负责目录**：`tests/`

1. 写本机一键试跑入口（`tests/run_demo1_local.py`）：让还没装 Nextflow/Docker 的 Windows 队员也能一键跑完 4 步全链路。
2. 写自动化验收套件（`tests/test_e2e_stinr.py`）：
   - **正向测试**：全链路跑通，校验 JSON 报告 `status == "SUCCESS"`、文件齐全、出图成功；
   - **反向故障注入测试**：故意制造「缺输入文件」「非法超参数」「假成功漏输出」3 种故障，确认都能精准拦截为 `INPUT_ERROR` / `PARAMETER_ERROR` / `OUTPUT_ERROR`；
   - **静态一致性测试**：自动检查 Nextflow 和 Dockerfile 引用的脚本路径有没有写错。

---

## 三、团队日常协作规范（手把手教成员怎么配合）

### 1. Git 分支协作模型（千万别直接在 `main` 上写代码！）

```text
main  ●───────────────────────────────● (阶段里程碑合并，受保护，严禁直推)
       \                             /
dev     ●───────●───────────●───────●   (日常联调集成分支，通过 PR 合入)
         \     / \         /
feat/a    ●───●   \       /             (数据层成员功能分支)
feat/b             ●─────●              (算法层成员功能分支)
```

> **本次 `demo1` 分支定位**：是全队的“第一版参考样板间”。后续队员正式开发新算法或新模块时，统一从 `dev` 切自己的 `feat/<模块>-<功能>` 分支。

### 2. 每个成员日常开发的 5 步标准动作

```bash
# ① 每次开工前，先同步最新的 dev 分支
git checkout dev
git pull origin dev

# ② 切出自己的功能分支（命名：feat/角色或模块-简短描述）
git checkout -b feat/algo-add-graphst

# ③ 只在自己负责的目录里写代码 + 跑本地测试
python -m unittest -v tests/test_e2e_stinr.py

# ④ 检查 git status，确认没有把 .h5ad / .pt / runs/ 等大文件加进去
git status
git add <你的文件>
git commit -m "feat(algo): add GraphST wrapper and deliverables"
git push -u origin feat/algo-add-graphst

# ⑤ 到 GitHub 网页提 Pull Request（目标分支选 dev），勾选 PR 模板清单，@项目负责人 评审合并
```

### 3. 跨角色变更通知清单（改了什么必须通知谁？）

| 你改动了什么 | 必须同步通知的角色 | 原因 |
|---|---|---|
| `.h5ad` 字段名或 `uns["omni_s"]` 结构 | **全体成员** | 属于契约变更，上下游读写都会受影响 |
| 算法的 CLI 参数或 `output_spec.yaml` 输出文件名 | **工作流成员 + 异常捕获成员 + 科研成员** | 影响 Nextflow 传参、Wrapper 必选输出校验与下游读取 |
| 算法新增了新的异常报错类型 | **异常捕获成员** | 需要同步更新 `error_mapping.yaml` |
| 算法新增了 Python 依赖包 | **项目负责人** | 需要同步更新 `requirements.txt` 并重打 Docker 镜像 |
| 新增了需要大家统一的领域名词 | **项目负责人** | 同步录入 `GLOSSARY.md` |

### 4. 新手最容易踩的 6 个坑（宣讲时重点强调！）

1. **把真实大文件提交进 Git** → 每次 `git add` 前务必先看 `git status`，大文件一律放仓库外或服务器 `/Dataset/spatial-project/`。
2. **重复做归一化** → 数据层只做校验与基因对齐，归一化留给算法自己做（见 `ADR-0001`）。
3. **算法出错却返回退出码 0** → 严禁吃掉异常！必须抛错或返回非零退出码，否则工作流以为成功了。
4. **写死本地绝对路径（如 `C:\Users\张三\...`）** → 一律用命令行参数 `--input` / `--output` 和相对路径/`Path(__file__)`。
5. **概念混用** → 写报告和画图时严禁把 `Spot` 写成单细胞，严禁把多切片写成真 3D（见 `GLOSSARY.md`）。
6. **不测报错只测正常** → 自己的模块写完，至少测 1 个正常用例 + 1 个故意给错输入的异常用例。

---

## 四、给你的 45 分钟组会宣讲提纲（直接照着讲！）

你可以直接按下面这个节奏给成员开一次 45 分钟的启动/培训会：

1. **前 5 分钟（建立信心，展示成品）**
   - 直接投屏打开 [stinr_demo1_overview.png](assets/stinr_demo1_overview.png) 和 `runs/run_demo1/` 的输出目录，告诉大家：“这就是我们第一版跑出来的完整结果——从原始带噪数据到去噪、空间域识别（ARI=1.0）、反卷积（MAE=0.013）和自动质检报告，全链路已经打通。”
2. **第 5–15 分钟（讲顶层架构与“插座思维”）**
   - 画出上面的 5 层架构图，重点讲清 3 条铁律：**代码与大文件分离**、**预处理边界（ADR-0001）**、**双层包装（Runtime Wrapper）**。
3. **第 15–35 分钟（按角色逐一点名，带大家看 `demo1` 样板代码）**
   - 每位成员只需重点看自己那 1–2 个文件（不用看懂全仓库！）：
     - 数据层看：`validate_and_align.py` + `spatial_data_schema.md`
     - 算法层看：`components/algorithms/stinr/`（尤其是 `run.py` + 3 类交付物）
     - 异常层看：`components/runtime/wrapper/wrapper.py` + `error_schema.json`
     - 工作流层看：`workflows/nextflow/main.nf` + `modules/stinr.nf` + `docker/stinr/Dockerfile`
     - 科研可视化层看：`evaluate_stinr.py` + `plot_stinr_results.py`
4. **第 35–45 分钟（现场演示 Git 协作 + 布置第一周上手任务）**
   - 演示一遍 `git checkout -b feat/xxx` → 改一行代码 → 跑 `python -m unittest -v tests/test_e2e_stinr.py` → 提 PR 的完整流程。
   - 布置第一周破冰任务：**每人把 `demo1` 拉到本地，按 [demo1_step_by_step_guide.md](demo1_step_by_step_guide.md) 在自己电脑上跑通一遍，并在自己负责的模块里提一个最小的“热身 PR”（比如补一条测试用例或接入一个新参数）。**
