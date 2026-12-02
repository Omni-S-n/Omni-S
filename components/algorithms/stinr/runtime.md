# 运行说明（Runtime）

## 调用方式

### 1. 仅空间域识别与表达重构（无单细胞参考，自动跳过反卷积）

```bash
python run.py --input <aligned.h5ad> --output <output_dir> --config config.yaml
```

### 2. 联合空间域识别、表达重构与细胞类型反卷积（提供单细胞参考）

```bash
python run.py --input <aligned.h5ad> --output <output_dir> --config config.yaml --sc-ref <aligned_ref.csv>
```

> 说明：`--config` 可选，省略时自动读取同目录下的 `config.yaml`；`device: "auto"` 优先使用可用 CUDA GPU，不可用时自动回退至 CPU。

## 推荐资源配置（小规模测试参考）

- CPU：4 核及以上
- 内存：>= 8 GB（视 spot 数与基因数线性增长）
- GPU / 显存：推荐 NVIDIA GPU >= 4 GB 显存（如 RTX 5060 / PyTorch 2.8+cu128）；无 GPU 时可自动回退至 CPU 运行
- 预计耗时：小规模数据集（约 500–4,000 spots，300 epochs）在 GPU 上约数秒至十余秒，CPU 上约数十秒
