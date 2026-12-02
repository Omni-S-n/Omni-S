# 系统依赖与环境清单（提交给项目负责人构建 Docker 镜像）

- **编程语言与版本**：Python >= 3.9（本地验证环境为 Python 3.9 / PyTorch 2.8.0+cu128）
- **CUDA / PyTorch 版本要求**：PyTorch >= 2.1（本地验证环境为 PyTorch 2.8.0+cu128，兼容 RTX 5060 Blackwell 架构；无 GPU 环境自动回退 CPU）
- **系统级依赖（apt 包等）**：无特殊系统级二进制依赖（标准 `libgomp1` 等基础科学计算运行库即可）
- **Python 依赖文件**：`requirements.txt`
- **预训练权重信息**：STINR 为面向当前输入样本从头优化的隐式神经表示（INR）算法，**无需外部预训练权重**；`weights/` 目录仅保留 `.gitkeep` 占位。
