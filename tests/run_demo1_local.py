"""Omni-S Demo1 本地一键试跑脚本（面向未安装 Nextflow/Docker 的 Windows/本地 Conda 环境）。

严格按照 Nextflow 工作流相同的 4 个阶段顺序执行：
1. 生成模拟数据（若输入未指定）
2. 数据校验与基因对齐（components/dataprocess/validate_and_align.py）
3. 双层包装运行 STINR（components/runtime/wrapper/wrapper.py -> components/algorithms/stinr/run.py）
4. 科研评估与 4 合 1 预期可视化出图（evaluate_stinr.py + plot_stinr_results.py）
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]


def run_cmd(step_name: str, cmd: list[str]) -> None:
    print(f"\n=== [{step_name}] ===")
    print("CMD:", " ".join(cmd))
    proc = subprocess.run(cmd, cwd=str(REPO_ROOT))
    if proc.returncode != 0:
        raise SystemExit(f"[FAILED] {step_name} exited with code {proc.returncode}")


def main() -> int:
    parser = argparse.ArgumentParser(description="Run Omni-S Demo1 (STINR) locally end-to-end.")
    parser.add_argument("--run-id", default="run_demo1", help="Run identifier (default: run_demo1)")
    parser.add_argument("--sample-id", default="demo1_synthetic", help="Sample identifier")
    parser.add_argument("--input", default=None, help="Input .h5ad path (defaults to synthetic fixture)")
    parser.add_argument("--sc-ref", default=None, help="Optional single-cell reference .csv path")
    parser.add_argument(
        "--config",
        default=str(REPO_ROOT / "components" / "algorithms" / "stinr" / "config.yaml"),
        help="STINR config.yaml path",
    )
    parser.add_argument("--outdir", default=None, help="Output directory (default: runs/<run_id>)")
    parser.add_argument("--slice-id", type=int, default=1, help="Slice ID to visualize (default: 1)")
    args = parser.parse_args()

    outdir = Path(args.outdir) if args.outdir else (REPO_ROOT / "runs" / args.run_id)
    outdir.mkdir(parents=True, exist_ok=True)

    # 1. 准备输入数据
    if args.input is None:
        fixture_dir = REPO_ROOT / "tests" / "fixtures" / "synthetic_st"
        input_h5ad = fixture_dir / "synthetic_st.h5ad"
        sc_ref = fixture_dir / "sc_reference.csv"
        if not input_h5ad.exists() or not sc_ref.exists():
            run_cmd(
                "Step 1/4: Generate Synthetic Fixture",
                [
                    sys.executable,
                    str(REPO_ROOT / "tests" / "fixtures" / "generate_synthetic_st.py"),
                    "--output-dir",
                    str(fixture_dir),
                ],
            )
    else:
        input_h5ad = Path(args.input)
        sc_ref = Path(args.sc_ref) if args.sc_ref else None

    # 2. 数据校验与基因对齐
    inter_dir = outdir / "intermediate" / "dataprocess"
    inter_dir.mkdir(parents=True, exist_ok=True)
    aligned_h5ad = inter_dir / "aligned.h5ad"
    aligned_ref = inter_dir / "aligned_sc_reference.csv"

    dp_cmd = [
        sys.executable,
        str(REPO_ROOT / "components" / "dataprocess" / "validate_and_align.py"),
        "--input",
        str(input_h5ad),
        "--output",
        str(aligned_h5ad),
    ]
    if sc_ref is not None and sc_ref.exists():
        dp_cmd.extend(["--sc-ref", str(sc_ref), "--sc-ref-out", str(aligned_ref)])
    run_cmd("Step 2/4: Data Validation & Alignment", dp_cmd)

    # 3. 通用 Runtime Wrapper -> STINR
    stinr_out = outdir / "outputs" / "stinr"
    report_path = outdir / "reports" / "stinr_report.json"
    log_dir = outdir / "logs" / "stinr"

    wrap_cmd = [
        sys.executable,
        str(REPO_ROOT / "components" / "runtime" / "wrapper" / "wrapper.py"),
        "--run-id",
        args.run_id,
        "--task-id",
        f"stinr_{args.sample_id}",
        "--sample-id",
        args.sample_id,
        "--algorithm-dir",
        str(REPO_ROOT / "components" / "algorithms" / "stinr"),
        "--input",
        str(aligned_h5ad),
        "--output-dir",
        str(stinr_out),
        "--report-path",
        str(report_path),
        "--log-dir",
        str(log_dir),
        "--config",
        str(args.config),
    ]
    if aligned_ref.exists():
        wrap_cmd.extend(["--extra-args", f'--sc-ref "{aligned_ref}"'])
    run_cmd("Step 3/4: Runtime Wrapper -> STINR", wrap_cmd)

    # 4. 科研评估与 4 合 1 预期可视化出图
    metrics_path = outdir / "outputs" / "analysis" / "metrics.json"
    fig_path = outdir / "outputs" / "figures" / "stinr_demo1_overview.png"
    prop_csv = stinr_out / "cell_proportions.csv"

    eval_cmd = [
        sys.executable,
        str(REPO_ROOT / "components" / "analysis" / "evaluate_stinr.py"),
        "--input",
        str(stinr_out / "reconstructed_expression.h5ad"),
        "--output",
        str(metrics_path),
    ]
    if prop_csv.exists():
        eval_cmd.extend(["--proportions", str(prop_csv)])
    run_cmd("Step 4a/4: Evaluate STINR Metrics", eval_cmd)

    plot_cmd = [
        sys.executable,
        str(REPO_ROOT / "components" / "visualizations" / "plot_stinr_results.py"),
        "--input",
        str(stinr_out / "reconstructed_expression.h5ad"),
        "--output",
        str(fig_path),
        "--metrics",
        str(metrics_path),
        "--slice-id",
        str(args.slice_id),
    ]
    if prop_csv.exists():
        plot_cmd.extend(["--proportions", str(prop_csv)])
    run_cmd("Step 4b/4: Plot 4-in-1 Expected Visualization", plot_cmd)

    print("\n================ DEMO1 COMPLETE ================")
    print(f"Runtime Report : {report_path}")
    print(f"Metrics JSON   : {metrics_path}")
    print(f"Overview Figure: {fig_path}")
    metrics = json.loads(metrics_path.read_text(encoding="utf-8"))
    print("Key Metrics    :", json.dumps(metrics, indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
