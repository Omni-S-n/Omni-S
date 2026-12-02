"""Omni-S 通用 Runtime Wrapper。

负责启动算法专用 Wrapper (`run.py`)，收集 stdout/stderr/traceback/exit_code，
校验 `output_spec.yaml` 中的必选输出完整性，依据 `error_mapping.yaml` 映射统一错误码，
输出符合 `contracts/error/error_schema.json` (v1.0) 的 JSON 报告，并原样转发非零退出码。
"""

from __future__ import annotations

import argparse
import json
import re
import shlex
import subprocess
import sys
from pathlib import Path
from typing import Any, Sequence

import yaml

# 确保直接以脚本方式执行 (`python components/runtime/wrapper/wrapper.py`) 时可导入仓库根目录模块
_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from components.runtime.common.error_codes import DEFAULT_RETRYABLE, ErrorCode

SCHEMA_VERSION = "1.0"
OUTPUT_ERROR_EXIT_CODE = 2
EXECUTION_ERROR_EXIT_CODE = 1

_TRACEBACK_START_RE = re.compile(r"^Traceback \(most recent call last\):\s*$")
_CHAIN_MARKER_PREFIXES = (
    "During handling of the above exception, another exception occurred:",
    "The above exception was the direct cause of the following exception:",
)
_EXCEPTION_LINE_RE = re.compile(r"^([A-Za-z_][\w.]*)(?::\s*(.*))?$")
_STDERR_EXCEPTION_RE = re.compile(
    r"^([A-Za-z_][\w.]*(?:Error|Exception|Exit|Interrupt))(?::\s*(.*))?$"
)


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    """解析 CLI 参数。"""
    parser = argparse.ArgumentParser(description="Omni-S Generic Runtime Wrapper")
    parser.add_argument("--run-id", required=True, help="运行批次唯一标识")
    parser.add_argument("--task-id", required=True, help="任务唯一标识")
    parser.add_argument("--sample-id", required=True, help="样本标识")
    parser.add_argument("--algorithm-dir", required=True, type=Path, help="算法目录路径")
    parser.add_argument("--input", required=True, type=Path, help="标准化输入路径")
    parser.add_argument("--output-dir", required=True, type=Path, help="算法输出目录")
    parser.add_argument("--report-path", required=True, type=Path, help="JSON 报告输出路径")
    parser.add_argument("--log-dir", required=True, type=Path, help="诊断日志输出目录")
    parser.add_argument("--config", required=False, type=Path, default=None, help="可选算法配置文件路径")
    parser.add_argument("--attempt", required=False, type=int, default=1, help="当前重试次数（>=1）")
    parser.add_argument("--extra-args", required=False, type=str, default=None, help="额外透传给 run.py 的 CLI 参数")

    args = parser.parse_args(argv)
    if args.attempt < 1:
        parser.error("--attempt must be >= 1")
    return args


def load_yaml_dict(path: Path) -> dict[str, Any]:
    """安全读取 YAML 文件为字典，缺失或非字典时返回空字典。"""
    if not path.is_file():
        return {}
    with path.open("r", encoding="utf-8") as f:
        data = yaml.safe_load(f)
    return data if isinstance(data, dict) else {}


def load_algorithm_metadata(
    algorithm_dir: Path,
    config_path: Path | None = None,
) -> dict[str, str]:
    """从 config.yaml 读取算法元数据，缺省时使用目录名、0.1.0 与 python。"""
    merged: dict[str, Any] = load_yaml_dict(algorithm_dir / "config.yaml")
    if config_path is not None:
        override = load_yaml_dict(config_path)
        merged.update(override)

    name = str(merged.get("algorithm") or algorithm_dir.name)
    version = str(merged.get("version") or "0.1.0")
    language = str(merged.get("language") or "python")
    return {
        "name": name,
        "version": version,
        "language": language,
    }


def split_extra_args(extra_args: str | None) -> list[str]:
    """使用 posix=False 拆解额外 CLI 参数（兼容 Windows 路径）并去除外层成对引号。"""
    if not extra_args or not extra_args.strip():
        return []
    tokens = shlex.split(extra_args, posix=False)
    cleaned: list[str] = []
    for token in tokens:
        if len(token) >= 2 and token[0] == token[-1] and token[0] in ('"', "'"):
            cleaned.append(token[1:-1])
        else:
            cleaned.append(token)
    return cleaned


def build_command(
    algorithm_dir: Path,
    input_path: Path,
    output_dir: Path,
    config_path: Path | None = None,
    extra_args: str | None = None,
) -> list[str]:
    """构造调用算法 run.py 的完整命令行列表。"""
    cmd = [
        sys.executable,
        str(algorithm_dir / "run.py"),
        "--input",
        str(input_path),
        "--output",
        str(output_dir),
    ]
    if config_path is not None:
        cmd.extend(["--config", str(config_path)])
    cmd.extend(split_extra_args(extra_args))
    return cmd


def extract_traceback(stderr_text: str) -> str | None:
    """从 stderr 中提取 Python Traceback 块；若不存在则返回 None。"""
    if not stderr_text:
        return None

    lines = stderr_text.splitlines()
    blocks: list[list[str]] = []
    current: list[str] = []
    in_traceback = False
    saw_frame = False

    for line in lines:
        stripped = line.strip()
        if _TRACEBACK_START_RE.match(line):
            if not in_traceback:
                current = [line]
                in_traceback = True
                saw_frame = False
            else:
                current.append(line)
                saw_frame = False
            continue

        if not in_traceback:
            continue

        if line.startswith((" ", "\t")):
            current.append(line)
            if line.lstrip().startswith("File "):
                saw_frame = True
            continue

        if stripped == "":
            current.append(line)
            continue

        if any(stripped.startswith(prefix) for prefix in _CHAIN_MARKER_PREFIXES):
            current.append(line)
            saw_frame = False
            continue

        # Traceback 结尾的异常行（例如 ValueError: xxx）
        current.append(line)
        if saw_frame or _EXCEPTION_LINE_RE.match(stripped):
            blocks.append(current)
            current = []
            in_traceback = False
            saw_frame = False

    if current:
        blocks.append(current)

    if not blocks:
        return None
    return "\n".join("\n".join(block).rstrip() for block in blocks).strip() + "\n"


def extract_exception_info(
    stderr_text: str,
    traceback_text: str | None,
    exit_code: int,
) -> tuple[str | None, str]:
    """从 traceback 或 stderr 提取原始异常类型与错误摘要消息。"""
    if traceback_text:
        tb_lines = [ln.strip() for ln in traceback_text.splitlines() if ln.strip()]
        if tb_lines:
            last_line = tb_lines[-1]
            match = _EXCEPTION_LINE_RE.match(last_line)
            if match:
                exc_type = match.group(1)
                msg = (match.group(2) or "").strip() or last_line
                return exc_type, msg
            return None, last_line

    stderr_lines = [ln.strip() for ln in stderr_text.splitlines() if ln.strip()]
    for line in reversed(stderr_lines):
        match = _STDERR_EXCEPTION_RE.match(line)
        if match:
            exc_type = match.group(1)
            msg = (match.group(2) or "").strip() or line
            return exc_type, msg

    if stderr_lines:
        return None, stderr_lines[-1]

    return None, f"Algorithm process exited with code {exit_code}"


def verify_outputs(
    algorithm_dir: Path,
    output_dir: Path,
) -> tuple[bool, dict[str, Any], list[str]]:
    """依据 algorithm_dir/output_spec.yaml 校验输出文件存在性与非空性。"""
    spec = load_yaml_dict(algorithm_dir / "output_spec.yaml")
    spec_outputs = spec.get("outputs")
    if not isinstance(spec_outputs, list):
        spec_outputs = []

    files_record: dict[str, dict[str, Any]] = {}
    missing_or_empty: list[str] = []

    for item in spec_outputs:
        if not isinstance(item, dict) or not item.get("path"):
            continue
        rel_path = str(item["path"])
        name = str(item.get("name") or rel_path)
        required = bool(item.get("required", False))
        target_path = output_dir / rel_path

        if target_path.is_file():
            exists = True
            size: int | None = target_path.stat().st_size
            non_empty = size > 0
        elif target_path.is_dir():
            exists = True
            non_empty = any(target_path.iterdir())
            size = None
        else:
            exists = False
            size = 0
            non_empty = False

        files_record[name] = {
            "path": str(target_path),
            "required": required,
            "exists": exists,
            "size": size,
        }

        if required:
            if not exists:
                missing_or_empty.append(f"{rel_path} (missing)")
            elif not non_empty:
                missing_or_empty.append(f"{rel_path} (empty)")

    outputs_summary: dict[str, Any] = {
        "output_dir": str(output_dir),
        "files": files_record,
    }
    return len(missing_or_empty) == 0, outputs_summary, missing_or_empty


def map_error(
    algorithm_dir: Path,
    stderr_text: str,
    original_error_type: str | None,
) -> tuple[str, bool]:
    """依据 algorithm_dir/error_mapping.yaml 依次匹配错误规则，未命中时兜底 UNKNOWN_ERROR。"""
    spec = load_yaml_dict(algorithm_dir / "error_mapping.yaml")
    rules = spec.get("rules")
    if not isinstance(rules, list):
        rules = []

    for rule in rules:
        if not isinstance(rule, dict):
            continue
        match_exc = rule.get("match_exception")
        match_regex = rule.get("match_stderr_regex")
        if not match_exc and not match_regex:
            continue

        exc_matched = True
        if match_exc:
            exc_name = str(match_exc)
            exc_pattern = rf"(?<![\w]){re.escape(exc_name)}(?![\w])"
            exc_matched = (
                original_error_type == exc_name
                or re.search(exc_pattern, stderr_text) is not None
            )

        regex_matched = True
        if match_regex:
            regex_matched = (
                re.search(str(match_regex), stderr_text, re.MULTILINE) is not None
            )

        if exc_matched and regex_matched:
            raw_code = str(rule.get("error_code") or ErrorCode.UNKNOWN_ERROR.value)
            try:
                error_code = ErrorCode(raw_code)
            except ValueError:
                error_code = ErrorCode.UNKNOWN_ERROR

            if "retryable" in rule:
                retryable = bool(rule["retryable"])
            else:
                retryable = DEFAULT_RETRYABLE[error_code]
            return error_code.value, retryable

    return ErrorCode.UNKNOWN_ERROR.value, DEFAULT_RETRYABLE[ErrorCode.UNKNOWN_ERROR]


def write_report(report_path: Path, report: dict[str, Any]) -> None:
    """将符合 error_schema.json v1.0 的任务报告写入指定 JSON 路径。"""
    with report_path.open("w", encoding="utf-8") as f:
        json.dump(report, f, indent=2, ensure_ascii=False)
        f.write("\n")


def run_task(args: argparse.Namespace) -> int:
    """执行算法任务、捕获诊断信息、校验输出并写出标准 JSON 报告。"""
    args.output_dir.mkdir(parents=True, exist_ok=True)
    args.log_dir.mkdir(parents=True, exist_ok=True)
    args.report_path.parent.mkdir(parents=True, exist_ok=True)

    stdout_path = args.log_dir / f"{args.task_id}.stdout.log"
    stderr_path = args.log_dir / f"{args.task_id}.stderr.log"
    traceback_file = args.log_dir / f"{args.task_id}.traceback.log"

    algorithm_meta = load_algorithm_metadata(args.algorithm_dir, args.config)
    run_script = args.algorithm_dir / "run.py"

    stdout_text = ""
    stderr_text = ""
    exit_code: int
    signal_val: int | None = None
    launch_error_type: str | None = None
    launch_error_msg: str | None = None

    if not run_script.is_file():
        exit_code = EXECUTION_ERROR_EXIT_CODE
        launch_error_type = "FileNotFoundError"
        launch_error_msg = f"Algorithm entrypoint not found: {run_script}"
        stderr_text = f"{launch_error_msg}\n"
    else:
        cmd = build_command(
            algorithm_dir=args.algorithm_dir,
            input_path=args.input,
            output_dir=args.output_dir,
            config_path=args.config,
            extra_args=args.extra_args,
        )
        try:
            proc = subprocess.run(
                cmd,
                capture_output=True,
                text=True,
                encoding="utf-8",
                errors="replace",
            )
            stdout_text = proc.stdout or ""
            stderr_text = proc.stderr or ""
            exit_code = proc.returncode
            if exit_code < 0:
                signal_val = -exit_code
        except (OSError, subprocess.SubprocessError) as exc:
            exit_code = EXECUTION_ERROR_EXIT_CODE
            launch_error_type = type(exc).__name__
            launch_error_msg = str(exc)
            stderr_text = f"{launch_error_type}: {launch_error_msg}\n"

    stdout_path.write_text(stdout_text, encoding="utf-8")
    stderr_path.write_text(stderr_text, encoding="utf-8")

    traceback_text = extract_traceback(stderr_text)
    if traceback_text is not None:
        traceback_file.write_text(traceback_text, encoding="utf-8")
        traceback_path_str: str | None = str(traceback_file)
    else:
        traceback_path_str = None

    outputs_payload: dict[str, Any] | None = None
    error_payload: dict[str, Any] | None = None

    if launch_error_msg is not None:
        status = "FAILED"
        error_payload = {
            "error_code": ErrorCode.EXECUTION_ERROR.value,
            "original_error_type": launch_error_type,
            "message": launch_error_msg,
            "retryable": DEFAULT_RETRYABLE[ErrorCode.EXECUTION_ERROR],
        }
    elif exit_code == 0:
        valid_outputs, outputs_summary, missing_or_empty = verify_outputs(
            algorithm_dir=args.algorithm_dir,
            output_dir=args.output_dir,
        )
        if valid_outputs:
            status = "SUCCESS"
            outputs_payload = outputs_summary
        else:
            status = "FAILED"
            exit_code = OUTPUT_ERROR_EXIT_CODE
            error_payload = {
                "error_code": ErrorCode.OUTPUT_ERROR.value,
                "original_error_type": None,
                "message": "Missing or empty required outputs: "
                + ", ".join(missing_or_empty),
                "retryable": DEFAULT_RETRYABLE[ErrorCode.OUTPUT_ERROR],
            }
    else:
        status = "FAILED"
        original_error_type, error_message = extract_exception_info(
            stderr_text=stderr_text,
            traceback_text=traceback_text,
            exit_code=exit_code,
        )
        mapped_code, retryable = map_error(
            algorithm_dir=args.algorithm_dir,
            stderr_text=stderr_text,
            original_error_type=original_error_type,
        )
        error_payload = {
            "error_code": mapped_code,
            "original_error_type": original_error_type,
            "message": error_message,
            "retryable": retryable,
        }

    report: dict[str, Any] = {
        "schema_version": SCHEMA_VERSION,
        "run_id": args.run_id,
        "task_id": args.task_id,
        "sample_id": args.sample_id,
        "algorithm": algorithm_meta,
        "execution": {
            "status": status,
            "exit_code": exit_code,
            "attempt": args.attempt,
            "signal": signal_val,
        },
        "diagnostics": {
            "stdout_path": str(stdout_path),
            "stderr_path": str(stderr_path),
            "traceback_path": traceback_path_str,
        },
        "outputs": outputs_payload,
        "error": error_payload,
    }

    write_report(args.report_path, report)
    return 0 if status == "SUCCESS" else exit_code


def main(argv: Sequence[str] | None = None) -> int:
    """CLI 入口。"""
    args = parse_args(argv)
    return run_task(args)


if __name__ == "__main__":
    sys.exit(main())
