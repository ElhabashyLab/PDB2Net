"""Run the documented, self-checking examples in independent Python processes."""

import json
import os
from pathlib import Path
import subprocess
import sys

import pytest


@pytest.mark.parametrize(("script", "observations"), [
    ("q01_contact_examples.py", {"cases", "missing_occupancy"}),
    ("q02_network_examples.py", {"assembly_pdb", "assembly_cif", "self_loop_validation"}),
    ("reference_generation_probe.py", {"initial", "fresh_process_same_paths"}),
])
def test_documented_example(tmp_path, script, observations):
    env = {k: v for k, v in os.environ.items() if not k.startswith("PDB2NET_")}
    env.pop("PYTHONOPTIMIZE", None)  # The examples check their results with assertions.
    env["TMPDIR"] = str(tmp_path)
    result = subprocess.run(
        [sys.executable, f"docs/examples/{script}"],
        cwd=Path(__file__).resolve().parents[1],
        env=env, capture_output=True, text=True, timeout=30,
    )
    assert result.returncode == 0, result.stderr
    assert observations <= json.loads(result.stdout).keys()
