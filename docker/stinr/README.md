# STINR 容器镜像构建与运行说明（`omni-s/stinr:0.1.0`）

本目录维护 STINR 算法的 Docker 镜像定义。镜像遵循项目统一命名规范 `omni-s/<algo>:<version>`，供 Nextflow `server` profile 调度执行。

## 镜像元数据

- **镜像名称与标签**：`omni-s/stinr:0.1.0`
- **基础镜像**：`pytorch/pytorch:2.5.1-cuda12.4-cudnn9-runtime`
- **依赖来源**：`components/algorithms/stinr/requirements.txt`（另含下游绘图所需的 `matplotlib` 及基础系统库 `libgomp1`）
- **OCI Label**：
  - `org.opencontainers.image.title="omni-s/stinr"`
  - `org.opencontainers.image.version="0.1.0"`

---

## 1. 构建镜像

请在仓库根目录（`Omni-S/`）执行构建命令：

```bash
docker build -f docker/stinr/Dockerfile -t omni-s/stinr:0.1.0 .
```

验证镜像标签与关键依赖：

```bash
docker inspect --format '{{json .Config.Labels}}' omni-s/stinr:0.1.0
docker run --rm omni-s/stinr:0.1.0 python -c "import torch, anndata, sklearn, yaml, matplotlib; print('torch:', torch.__version__, 'cuda:', torch.cuda.is_available())"
```

---

## 2. 运行容器

### 2.1 通过通用 Runtime Wrapper（双层包装链）单步运行

> 遵循服务器目录权限边界：代码与输入目录以只读（`:ro`）挂载，仅输出目录可写。

GPU 模式：

```bash
docker run --rm --gpus all \
  -v /path/to/Omni-S:/repo:ro \
  -v /Dataset/spatial-project/runs/run_001:/run_out \
  omni-s/stinr:0.1.0 \
  python /repo/components/runtime/wrapper/wrapper.py \
    --run-id run_001 \
    --task-id stinr_sample_001 \
    --sample-id sample_001 \
    --algorithm-dir /repo/components/algorithms/stinr \
    --input /run_out/intermediate/dataprocess/aligned.h5ad \
    --output-dir /run_out/outputs/stinr \
    --report-path /run_out/reports/stinr_report.json \
    --log-dir /run_out/logs/stinr \
    --config /repo/components/algorithms/stinr/config.yaml \
    --attempt 1 \
    --extra-args "--sc-ref /run_out/intermediate/dataprocess/aligned_sc_reference.csv"
```

CPU 回退模式（去掉 `--gpus all` 即可）：

```bash
docker run --rm \
  -v /path/to/Omni-S:/repo:ro \
  -v /Dataset/spatial-project/runs/run_001:/run_out \
  omni-s/stinr:0.1.0 \
  python /repo/components/runtime/wrapper/wrapper.py ...
```

### 2.2 通过 Nextflow `server` profile 调度运行

```bash
nextflow run workflows/nextflow/main.nf \
  -profile server \
  --run_id run_001 \
  --outdir /Dataset/spatial-project/runs/run_001 \
  --input_h5ad tests/fixtures/synthetic_st/synthetic_st.h5ad \
  --sc_ref tests/fixtures/synthetic_st/sc_reference.csv
```

若宿主机无 GPU，可附加 `--use_gpu false` 关闭 `--gpus all` 参数。

---

## 3. 离线镜像归档与导入

> **安全与仓库规范**：离线导出的 `.tar` 归档文件统一存放于服务器 `/Dataset/spatial-project/shared/container-archives/`，**严禁提交进本 Git 仓库**。

导出离线归档（在构建机执行）：

```bash
docker save -o omni-s_stinr_0.1.0.tar omni-s/stinr:0.1.0
```

在离线服务器导入镜像：

```bash
docker load -i /Dataset/spatial-project/shared/container-archives/omni-s_stinr_0.1.0.tar
docker images omni-s/stinr
```
