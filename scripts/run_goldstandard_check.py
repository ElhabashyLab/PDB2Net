"""Run a small headless regression check against a CX2 goldstandard.

The script can either run the configured PDB2Net pipeline in a fresh directory
and compare its output, or compare an already existing output folder. It delegates the
semantic CX2 comparison to scripts/compare_cx2_outputs.py.
"""

from __future__ import annotations

import argparse
import json
import subprocess
import tempfile
import sys
from datetime import datetime
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]


def _load_output_root() -> Path:
    from pdb2net.config_loader import config

    return Path(str(config["output_path"])).expanduser()


def _run_pipeline(output_root: Path) -> Path:
    from pdb2net.config_loader import config

    inputs = Path(config["input_folder_path"]).expanduser()
    output_root.mkdir(parents=True, exist_ok=True)
    dedicated = Path(tempfile.mkdtemp(prefix="goldstandard-", dir=output_root))
    result = subprocess.run(
        [sys.executable, "-m", "pdb2net", "run", "--headless",
         "--input-dir", str(inputs), "--output-dir", str(dedicated)],
        check=False,
    )
    if result.returncode:
        raise SystemExit(result.returncode)
    summaries = list(dedicated.glob("*/run_summary.json"))
    if len(summaries) != 1:
        raise SystemExit("Expected one completed analysis in the new output folder.")
    return summaries[0].parent


def _compare(actual: Path, expected: Path, markdown_out: Path, json_out: Path, overlap_threshold: float) -> dict[str, Any]:
    markdown_out.parent.mkdir(parents=True, exist_ok=True)
    json_out.parent.mkdir(parents=True, exist_ok=True)
    result = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts" / "compare_cx2_outputs.py"),
            "--overlap-threshold",
            str(overlap_threshold),
            "compare",
            "--actual",
            str(actual),
            "--expected",
            str(expected),
            "--out",
            str(markdown_out),
            "--json-out",
            str(json_out),
        ],
        cwd=ROOT,
        check=False,
    )
    if result.returncode not in (0, 1) or not json_out.is_file():
        raise SystemExit(result.returncode or 2)
    with json_out.open("r", encoding="utf-8") as handle:
        return json.load(handle)


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--expected", required=True, type=Path, help="Goldstandard directory containing expected .cx2 files.")
    parser.add_argument("--actual", type=Path, help="Existing actual output directory. If omitted, run the pipeline first.")
    parser.add_argument("--output-root", type=Path, help="PDB2Net output root. Defaults to configured output_path.")
    parser.add_argument("--report-dir", type=Path, default=Path("/tmp/pdb2net-goldstandard"), help="Directory for reports.")
    parser.add_argument("--overlap-threshold", type=float, default=20.0)
    parser.add_argument("--fail-on-warn", action="store_true", help="Exit non-zero for WARN results as well as FAIL.")
    return parser


def main() -> int:
    args = _build_parser().parse_args()
    expected = args.expected.expanduser().resolve()
    if not expected.exists():
        raise SystemExit(f"Expected goldstandard directory does not exist: {expected}")

    if args.actual:
        actual = args.actual.expanduser().resolve()
    else:
        output_root = (args.output_root.expanduser() if args.output_root else _load_output_root()).resolve()
        if output_root.is_relative_to(expected):
            raise SystemExit("The output root must be outside the goldstandard directory.")
        actual = _run_pipeline(output_root)

    if not actual.exists():
        raise SystemExit(f"Actual output directory does not exist: {actual}")

    args.report_dir = args.report_dir.expanduser().resolve()
    stamp = datetime.now().strftime("%Y%m%d_%H%M%S_%f")
    markdown_out = args.report_dir / f"goldstandard_compare_{stamp}.md"
    json_out = args.report_dir / f"goldstandard_compare_{stamp}.json"
    report = _compare(actual, expected, markdown_out, json_out, args.overlap_threshold)

    status = str(report.get("status", "FAIL"))
    print(f"Goldstandard status: {status}")
    print(f"Actual: {actual}")
    print(f"Expected: {expected}")
    print(f"Markdown report: {markdown_out}")
    print(f"JSON report: {json_out}")

    if status == "FAIL" or (args.fail_on_warn and status == "WARN"):
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
