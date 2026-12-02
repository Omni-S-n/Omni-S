"""Omni-S Demo1 端到端与故障注入自动化验收测试。

覆盖 Q8 约定的全部验收项：
1. 正常全链路测试：模拟双切片数据 -> validate_and_align -> Runtime Wrapper -> STINR -> evaluate_stinr -> plot_stinr_results
2. 故障注入 1：缺失输入文件 -> INPUT_ERROR + 非零退出码 + 合规 JSON 报告
3. 故障注入 2：非法超参数 -> PARAMETER_ERROR + 非零退出码 + 合规 JSON 报告
4. 故障注入 3：子进程返回 0 但缺少必选输出 -> OUTPUT_ERROR + 非零退出码 + 合规 JSON 报告
5. Nextflow 与 Docker 静态一致性检查
"""

from __future__ import annotations

import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import yaml


REPO_ROOT = Path(__file__).resolve().parents[1]
VALID_ERROR_CODES = {
    "INPUT_ERROR",
    "DATA_ERROR",
    "PARAMETER_ERROR",
    "ENVIRONMENT_ERROR",
    "RESOURCE_ERROR",
    "ALGORITHM_ERROR",
    "OUTPUT_ERROR",
    "EXECUTION_ERROR",
    "UNKNOWN_ERROR",
}


def validate_error_report_schema(report: dict, expect_success: bool) -> None:
    """校验报告是否严格符合 contracts/error/error_schema.json (v1.0)。"""
    assert report.get("schema_version") == "1.0", f"schema_version mismatch: {report}"
    for key in ("run_id", "task_id", "sample_id", "algorithm", "execution", "diagnostics"):
        assert key in report, f"Missing required key: {key}"

    algo = report["algorithm"]
    for key in ("name", "version", "language"):
        assert isinstance(algo.get(key), str) and algo[key], f"Invalid algorithm.{key}"

    exe = report["execution"]
    assert isinstance(exe.get("exit_code"), int)
    assert isinstance(exe.get("attempt"), int) and exe["attempt"] >= 1

    diag = report["diagnostics"]
    for key in ("stdout_path", "stderr_path"):
        assert isinstance(diag.get(key), str) and diag[key], f"Invalid diagnostics.{key}"

    if expect_success:
        assert exe["status"] == "SUCCESS", f"Expected SUCCESS, got {exe}"
        assert exe["exit_code"] == 0
        assert report.get("error") is None
        assert report.get("outputs") is not None
    else:
        assert exe["status"] == "FAILED", f"Expected FAILED, got {exe}"
        assert exe["exit_code"] != 0
        err = report.get("error")
        assert isinstance(err, dict), f"Missing error object on failure: {report}"
        assert err.get("error_code") in VALID_ERROR_CODES, f"Invalid error_code: {err}"
        assert isinstance(err.get("message"), str) and err["message"]
        assert isinstance(err.get("retryable"), bool)


class TestDemo1EndToEnd(unittest.TestCase):
    def setUp(self) -> None:
        self.tmp_ctx = tempfile.TemporaryDirectory(prefix="omni_s_e2e_")
        self.tmp_dir = Path(self.tmp_ctx.name)
        self.wrapper_py = REPO_ROOT / "components" / "runtime" / "wrapper" / "wrapper.py"
        self.stinr_dir = REPO_ROOT / "components" / "algorithms" / "stinr"
        self.dataprocess_py = REPO_ROOT / "components" / "dataprocess" / "validate_and_align.py"
        self.evaluate_py = REPO_ROOT / "components" / "analysis" / "evaluate_stinr.py"
        self.plot_py = REPO_ROOT / "components" / "visualizations" / "plot_stinr_results.py"
        self.fixture_h5ad = REPO_ROOT / "tests" / "fixtures" / "synthetic_st" / "synthetic_st.h5ad"
        self.fixture_ref = REPO_ROOT / "tests" / "fixtures" / "synthetic_st" / "sc_reference.csv"

        if not self.fixture_h5ad.exists() or not self.fixture_ref.exists():
            gen = REPO_ROOT / "tests" / "fixtures" / "generate_synthetic_st.py"
            subprocess.run(
                [sys.executable, str(gen), "--output-dir", str(self.fixture_h5ad.parent)],
                check=True,
            )

    def tearDown(self) -> None:
        self.tmp_ctx.cleanup()

    def test_01_full_e2e_pipeline_success(self) -> None:
        """正常全链路：dataprocess -> wrapper -> STINR -> evaluate -> plot。"""
        aligned_h5ad = self.tmp_dir / "aligned.h5ad"
        aligned_ref = self.tmp_dir / "aligned_sc_reference.csv"
        dp_proc = subprocess.run(
            [
                sys.executable,
                str(self.dataprocess_py),
                "--input",
                str(self.fixture_h5ad),
                "--output",
                str(aligned_h5ad),
                "--sc-ref",
                str(self.fixture_ref),
                "--sc-ref-out",
                str(aligned_ref),
            ],
            capture_output=True,
            text=True,
        )
        self.assertEqual(dp_proc.returncode, 0, msg=dp_proc.stderr)
        self.assertTrue(aligned_h5ad.exists())
        self.assertTrue(aligned_ref.exists())

        # 快速 E2E 配置（100 epochs，保证测试快且收敛明显）
        cfg_path = self.tmp_dir / "fast_config.yaml"
        with open(self.stinr_dir / "config.yaml", "r", encoding="utf-8") as f:
            cfg = yaml.safe_load(f)
        cfg["params"]["epochs"] = 100
        with open(cfg_path, "w", encoding="utf-8") as f:
            yaml.safe_dump(cfg, f, allow_unicode=True)

        stinr_out = self.tmp_dir / "stinr_out"
        report_path = self.tmp_dir / "reports" / "stinr_report.json"
        log_dir = self.tmp_dir / "logs"

        wrap_proc = subprocess.run(
            [
                sys.executable,
                str(self.wrapper_py),
                "--run-id",
                "run_test_e2e",
                "--task-id",
                "stinr_demo1_synthetic",
                "--sample-id",
                "demo1_synthetic",
                "--algorithm-dir",
                str(self.stinr_dir),
                "--input",
                str(aligned_h5ad),
                "--output-dir",
                str(stinr_out),
                "--report-path",
                str(report_path),
                "--log-dir",
                str(log_dir),
                "--config",
                str(cfg_path),
                "--extra-args",
                f'--sc-ref "{aligned_ref}"',
            ],
            capture_output=True,
            text=True,
        )
        self.assertEqual(wrap_proc.returncode, 0, msg=f"STDOUT:\n{wrap_proc.stdout}\nSTDERR:\n{wrap_proc.stderr}")
        self.assertTrue(report_path.exists())

        report = json.loads(report_path.read_text(encoding="utf-8"))
        validate_error_report_schema(report, expect_success=True)

        for fname in (
            "reconstructed_expression.h5ad",
            "spatial_domains.csv",
            "latent_representation.npy",
            "cell_proportions.csv",
            "run_summary.json",
        ):
            self.assertTrue((stinr_out / fname).exists(), f"Missing output file: {fname}")

        # 科研评估
        metrics_path = self.tmp_dir / "metrics.json"
        eval_proc = subprocess.run(
            [
                sys.executable,
                str(self.evaluate_py),
                "--input",
                str(stinr_out / "reconstructed_expression.h5ad"),
                "--output",
                str(metrics_path),
                "--proportions",
                str(stinr_out / "cell_proportions.csv"),
            ],
            capture_output=True,
            text=True,
        )
        self.assertEqual(eval_proc.returncode, 0, msg=eval_proc.stderr)
        metrics = json.loads(metrics_path.read_text(encoding="utf-8"))
        self.assertIn("recon_mse", metrics)
        self.assertIn("spatial_domain_ari", metrics)
        self.assertIn("deconv_mae", metrics)

        # 4 合 1 预期可视化出图
        fig_path = self.tmp_dir / "stinr_demo1_overview.png"
        plot_proc = subprocess.run(
            [
                sys.executable,
                str(self.plot_py),
                "--input",
                str(stinr_out / "reconstructed_expression.h5ad"),
                "--output",
                str(fig_path),
                "--metrics",
                str(metrics_path),
                "--proportions",
                str(stinr_out / "cell_proportions.csv"),
                "--slice-id",
                "1",
            ],
            capture_output=True,
            text=True,
        )
        self.assertEqual(plot_proc.returncode, 0, msg=plot_proc.stderr)
        self.assertTrue(fig_path.exists() and fig_path.stat().st_size > 10_000)

    def test_02_fault_injection_missing_input(self) -> None:
        """故障注入 1：缺失输入文件 -> INPUT_ERROR。"""
        report_path = self.tmp_dir / "missing_input_report.json"
        proc = subprocess.run(
            [
                sys.executable,
                str(self.wrapper_py),
                "--run-id",
                "run_fi_1",
                "--task-id",
                "fi_missing_input",
                "--sample-id",
                "demo1_synthetic",
                "--algorithm-dir",
                str(self.stinr_dir),
                "--input",
                str(self.tmp_dir / "non_existent.h5ad"),
                "--output-dir",
                str(self.tmp_dir / "out_fi_1"),
                "--report-path",
                str(report_path),
                "--log-dir",
                str(self.tmp_dir / "logs_fi_1"),
            ],
            capture_output=True,
            text=True,
        )
        self.assertNotEqual(proc.returncode, 0)
        report = json.loads(report_path.read_text(encoding="utf-8"))
        validate_error_report_schema(report, expect_success=False)
        self.assertEqual(report["error"]["error_code"], "INPUT_ERROR")
        self.assertFalse(report["error"]["retryable"])

    def test_03_fault_injection_invalid_parameter(self) -> None:
        """故障注入 2：非法超参数（epochs=0）-> PARAMETER_ERROR。"""
        bad_cfg = self.tmp_dir / "bad_config.yaml"
        with open(self.stinr_dir / "config.yaml", "r", encoding="utf-8") as f:
            cfg = yaml.safe_load(f)
        cfg["params"]["epochs"] = 0
        with open(bad_cfg, "w", encoding="utf-8") as f:
            yaml.safe_dump(cfg, f, allow_unicode=True)

        report_path = self.tmp_dir / "bad_param_report.json"
        proc = subprocess.run(
            [
                sys.executable,
                str(self.wrapper_py),
                "--run-id",
                "run_fi_2",
                "--task-id",
                "fi_bad_param",
                "--sample-id",
                "demo1_synthetic",
                "--algorithm-dir",
                str(self.stinr_dir),
                "--input",
                str(self.fixture_h5ad),
                "--output-dir",
                str(self.tmp_dir / "out_fi_2"),
                "--report-path",
                str(report_path),
                "--log-dir",
                str(self.tmp_dir / "logs_fi_2"),
                "--config",
                str(bad_cfg),
            ],
            capture_output=True,
            text=True,
        )
        self.assertNotEqual(proc.returncode, 0)
        report = json.loads(report_path.read_text(encoding="utf-8"))
        validate_error_report_schema(report, expect_success=False)
        self.assertEqual(report["error"]["error_code"], "PARAMETER_ERROR")

    def test_04_fault_injection_missing_required_output(self) -> None:
        """故障注入 3：算法返回 0 但未生成必选输出 -> OUTPUT_ERROR 且返回非零退出码。"""
        fake_algo = self.tmp_dir / "fake_algo"
        fake_algo.mkdir()
        (fake_algo / "run.py").write_text(
            "import sys\nprint('pretending success without writing outputs')\nsys.exit(0)\n",
            encoding="utf-8",
        )
        (fake_algo / "config.yaml").write_text("algorithm: fake_stinr\nversion: '0.1.0'\n", encoding="utf-8")
        (fake_algo / "output_spec.yaml").write_text(
            "algorithm: fake_stinr\noutputs:\n  - name: recon\n    path: reconstructed_expression.h5ad\n    format: h5ad\n    required: true\n",
            encoding="utf-8",
        )
        (fake_algo / "error_mapping.yaml").write_text("algorithm: fake_stinr\nrules: []\n", encoding="utf-8")

        report_path = self.tmp_dir / "missing_out_report.json"
        proc = subprocess.run(
            [
                sys.executable,
                str(self.wrapper_py),
                "--run-id",
                "run_fi_3",
                "--task-id",
                "fi_missing_output",
                "--sample-id",
                "demo1_synthetic",
                "--algorithm-dir",
                str(fake_algo),
                "--input",
                str(self.fixture_h5ad),
                "--output-dir",
                str(self.tmp_dir / "out_fi_3"),
                "--report-path",
                str(report_path),
                "--log-dir",
                str(self.tmp_dir / "logs_fi_3"),
            ],
            capture_output=True,
            text=True,
        )
        self.assertNotEqual(proc.returncode, 0)
        report = json.loads(report_path.read_text(encoding="utf-8"))
        validate_error_report_schema(report, expect_success=False)
        self.assertEqual(report["error"]["error_code"], "OUTPUT_ERROR")

    def test_05_nextflow_and_docker_static_consistency(self) -> None:
        """Nextflow 与 Docker 静态一致性检查。"""
        nf_dir = REPO_ROOT / "workflows" / "nextflow"
        for rel in (
            "main.nf",
            "nextflow.config",
            "modules/dataprocess.nf",
            "modules/stinr.nf",
            "modules/visualize.nf",
            "conf/local.config",
            "conf/server.config",
        ):
            self.assertTrue((nf_dir / rel).exists(), f"Missing Nextflow file: {rel}")

        stinr_nf = (nf_dir / "modules" / "stinr.nf").read_text(encoding="utf-8")
        self.assertIn("components/runtime/wrapper/wrapper.py", stinr_nf)
        self.assertIn("components/algorithms/stinr", stinr_nf)

        dp_nf = (nf_dir / "modules" / "dataprocess.nf").read_text(encoding="utf-8")
        self.assertIn("components/dataprocess/validate_and_align.py", dp_nf)

        vis_nf = (nf_dir / "modules" / "visualize.nf").read_text(encoding="utf-8")
        self.assertIn("components/analysis/evaluate_stinr.py", vis_nf)
        self.assertIn("components/visualizations/plot_stinr_results.py", vis_nf)

        dockerfile = REPO_ROOT / "docker" / "stinr" / "Dockerfile"
        self.assertTrue(dockerfile.exists())
        df_text = dockerfile.read_text(encoding="utf-8")
        self.assertIn("omni-s/stinr", df_text)
        self.assertIn("components/algorithms/stinr/requirements.txt", df_text)


if __name__ == "__main__":
    unittest.main(verbosity=2)
