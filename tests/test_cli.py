import json
import os
from pathlib import Path
import subprocess
import sys

import pytest

from pdb2net import __version__
from pdb2net.__main__ import main
from pdb2net.input_contract import InputValidationError


def test_cli_help_includes_run_command(capsys) -> None:
    with pytest.raises(SystemExit) as exc_info:
        main(["--help"])

    assert exc_info.value.code == 0
    captured = capsys.readouterr()
    assert "run" in captured.out
    assert "capabilities" in captured.out


def test_cli_version_is_available_without_a_subcommand(capsys) -> None:
    with pytest.raises(SystemExit) as exc_info:
        main(["--version"])

    assert exc_info.value.code == 0
    assert capsys.readouterr().out.strip() == f"pdb2net {__version__}"


def test_capabilities_json_reports_stable_server_contracts(capsys) -> None:
    assert main(["capabilities", "--json"]) == 0

    document = json.loads(capsys.readouterr().out)
    assert document == {
        "capabilities_schema_version": "4",
        "pdb2net_version": __version__,
        "cli_contract_version": "3",
        "output_contract_version": "3.2",
        "structure_facts_schema_version": "2",
        "commands": ["run", "capabilities"],
        "input_formats": [
            ".pdb",
            ".cif",
            ".mmcif",
            ".pdb.gz",
            ".cif.gz",
            ".mmcif.gz",
        ],
        "network_outputs": [
            "chain_per_pdb",
            "protein_per_pdb",
            "combined_chain_network",
            "combined_protein_network",
        ],
        "structure_model_policies": ["auto", "first", "all"],
        "features": [
            "headless_cx2",
            "detailed_interactions",
            "embedded_sifts",
            "prepared_structure_analysis",
            "mixed_structure_analysis",
            "biological_assemblies",
            "model_position",
        ],
    }


def test_capabilities_are_configuration_free(tmp_path: Path) -> None:
    environment = dict(os.environ)
    environment["PDB2NET_CONFIG_FILE"] = str(tmp_path / "does-not-exist.json")
    result = subprocess.run(
        [sys.executable, "-m", "pdb2net", "capabilities", "--json"],
        cwd=Path(__file__).resolve().parents[1],
        env=environment,
        capture_output=True,
        text=True,
        check=False,
    )

    assert result.returncode == 0, result.stderr
    assert json.loads(result.stdout)["capabilities_schema_version"] == "4"


def test_run_help_includes_local_formats_and_backend_output_requirements(capsys, monkeypatch) -> None:
    monkeypatch.setenv("COLUMNS", "100")
    with pytest.raises(SystemExit) as exc_info:
        main(["run", "--help"])

    assert exc_info.value.code == 0
    captured = capsys.readouterr()
    words = captured.out.replace(",", " ").split()
    for extension in (".pdb", ".ent", ".cif", ".mmcif"):
        assert extension in words
        assert extension + ".gz" in words
    assert "--web-output-dir" in captured.out
    assert "PDB2NET_REFERENCE_MANIFEST_ID" in captured.out


def test_run_returns_nonzero_for_missing_input_dir(tmp_path, capsys) -> None:
    exit_code = main([
        "run",
        "--input-dir",
        str(tmp_path / "missing"),
        "--output-dir",
        str(tmp_path / "outputs"),
        "--headless",
    ])

    assert exit_code == 1
    captured = capsys.readouterr()
    assert "PDB2Net run failed" in captured.err


def test_run_reports_invalid_environment_config_without_traceback(tmp_path: Path) -> None:
    environment = dict(os.environ)
    environment["PDB2NET_WORKERS_BLAST"] = "not-an-integer"

    result = subprocess.run(
        [
            sys.executable,
            "-m",
            "pdb2net",
            "run",
            "--input-dir",
            str(tmp_path / "missing"),
            "--output-dir",
            str(tmp_path / "outputs"),
            "--headless",
        ],
        cwd=Path(__file__).resolve().parents[1],
        env=environment,
        capture_output=True,
        text=True,
        check=False,
    )

    assert result.returncode == 1
    assert "Invalid value for PDB2NET_WORKERS_BLAST" in result.stderr
    assert "Traceback" not in result.stderr


@pytest.mark.parametrize(
    ("section", "flag"),
    [
        ("distance_thresholds", ["--ca-radius", "8"]),
        ("networks", ["--chain-per-pdb"]),
    ],
)
def test_run_rejects_non_object_config_sections_without_traceback(
    section: str, flag: list[str], tmp_path: Path, capsys
) -> None:
    explicit = tmp_path / f"bad-{section}.json"
    explicit.write_text(json.dumps({section: []}), encoding="utf-8")

    exit_code = main(
        [
            "run",
            "--input-dir",
            str(tmp_path / "missing"),
            "--output-dir",
            str(tmp_path / "outputs"),
            "--config",
            str(explicit),
            "--headless",
            *flag,
        ]
    )

    assert exit_code == 1
    captured = capsys.readouterr()
    assert f"{section} must be a JSON object" in captured.err
    assert "Traceback" not in captured.err


def test_run_rejects_string_blast_boolean_before_creating_outputs(tmp_path, capsys):
    explicit = tmp_path / "bad-blast.json"
    explicit.write_text('{"blast":{"use_blastp_short":"false"}}')

    result = main([
        "run", "--input-dir", str(tmp_path / "missing"),
        "--output-dir", str(tmp_path / "outputs"),
        "--config", str(explicit), "--headless",
    ])

    assert result == 1
    error = capsys.readouterr().err
    assert "blast.use_blastp_short must be true or false" in error
    assert "Traceback" not in error
    assert not (tmp_path / "outputs").exists()


@pytest.fixture
def run_headless(tmp_path):
    from pdb2net import config_loader

    original = dict(config_loader.get_config())

    def run(*options):
        return main([
            "run", "--input-dir", str(tmp_path / "missing"), "--headless",
            "--output-dir", str(tmp_path / "runs"), *options,
        ])

    try:
        yield run
    finally:
        config_loader.activate_config(original)


def test_cli_validates_effective_values_after_overrides(tmp_path, monkeypatch, capsys, run_headless):
    from pdb2net import config_loader

    job = tmp_path / "job.json"
    job.write_text('{"distance_thresholds":{"ca_radius":-1}}')
    monkeypatch.setenv("PDB2NET_CA_RADIUS", "-2")
    assert run_headless("--config", str(job), "--ca-radius", "10") == 1
    assert "INPUT_PATH_NOT_FOUND" in capsys.readouterr().err
    assert config_loader.get_config()["distance_thresholds"]["ca_radius"] == 10


@pytest.mark.parametrize(("overrides", "arguments", "code"), [
    ({"network_annotations": {"tooltip_fields": ["other"]}}, [], "INVALID_NETWORK_ANNOTATIONS_CONFIG"),
    ({}, ["--ca-radius", "NaN"], "INVALID_DISTANCE_THRESHOLDS"),
    ({}, ["--all-atoms-radius", "inf"], "INVALID_DISTANCE_THRESHOLDS"),
])
def test_invalid_scientific_options_produce_readable_diagnostics(
    tmp_path, capsys, run_headless, overrides, arguments, code,
):
    job = tmp_path / "job.json"
    job.write_text(json.dumps(overrides))
    web = tmp_path / "web"

    assert run_headless("--config", str(job), "--web-output-dir", str(web), *arguments) == 1
    error = capsys.readouterr().err
    assert code in error and "Traceback" not in error
    assert str(web / "summary.json") in error
    internal, = (tmp_path / "runs").iterdir()
    for path in (internal / "manifest.json", internal / "run_summary.json", web / "summary.json"):
        report = json.loads(path.read_bytes(), parse_constant=pytest.fail)
        assert report["status"] == "failed"
        assert report["errors"][0]["code"] == code
        assert report["config"] == {}


@pytest.mark.parametrize("stale", [False, True])
def test_report_failure_preserves_cause_and_never_advertises_missing_or_old_summary(
    tmp_path, monkeypatch, capsys, run_headless, stale,
):
    from pdb2net import pipeline

    def fail_publication(*args, **kwargs):
        raise OSError("failed to publish diagnostics")

    monkeypatch.setattr(pipeline, "collect_web_outputs", fail_publication)
    web = tmp_path / "web"
    web.mkdir()
    if stale:
        (web / "summary.json").write_text("{}")
    assert run_headless("--web-output-dir", str(web), "--ca-radius", "NaN") == 1
    error = capsys.readouterr().err
    assert "INVALID_DISTANCE_THRESHOLDS" in error
    assert "Web output summary:" not in error


def test_legacy_module_reports_invalid_config_without_traceback(tmp_path: Path) -> None:
    environment = dict(os.environ)
    environment["PDB2NET_WORKERS_BLAST"] = "not-an-integer"

    result = subprocess.run(
        [sys.executable, "-m", "pdb2net.main"],
        cwd=Path(__file__).resolve().parents[1],
        env=environment,
        capture_output=True,
        text=True,
        check=False,
    )

    assert result.returncode == 1
    assert "Invalid value for PDB2NET_WORKERS_BLAST" in result.stderr
    assert "Traceback" not in result.stderr


@pytest.mark.parametrize(("complete", "exit_code"), [(True, 0), (False, 1)])
def test_legacy_command_maps_aggregate_batch_status_to_exit_code(
    monkeypatch, complete: bool, exit_code: int
) -> None:
    from pdb2net import config_loader
    from pdb2net import main as legacy_main

    monkeypatch.setattr(
        config_loader,
        "get_config",
        lambda: {"input_folder_path": "/inputs", "open_in_cytoscape": False},
    )
    monkeypatch.setattr(legacy_main, "batch_run", lambda _folder: complete)

    assert legacy_main.legacy_command() == exit_code


def test_legacy_command_reports_runtime_failure_without_traceback(
    monkeypatch, capsys
) -> None:
    from pdb2net import config_loader
    from pdb2net import main as legacy_main

    monkeypatch.setattr(
        config_loader,
        "get_config",
        lambda: {"input_folder_path": "/missing", "open_in_cytoscape": False},
    )
    monkeypatch.setattr(
        legacy_main,
        "batch_run",
        lambda _folder: (_ for _ in ()).throw(InputValidationError("INPUT_PATH_NOT_FOUND", "missing")),
    )

    assert legacy_main.legacy_command() == 1
    captured = capsys.readouterr()
    assert "INPUT_PATH_NOT_FOUND" in captured.err
    assert "Traceback" not in captured.err


def test_legacy_child_reports_failure_without_traceback(monkeypatch, capsys) -> None:
    from pdb2net import main as legacy_main

    monkeypatch.setattr(
        legacy_main,
        "main",
        lambda _files: (_ for _ in ()).throw(RuntimeError("child failed")),
    )

    with pytest.raises(SystemExit) as error:
        legacy_main.run_main(["input.cif"])

    assert error.value.code == 1
    captured = capsys.readouterr()
    assert "child failed" in captured.err
    assert "Traceback" not in captured.err


def test_legacy_batch_wrapper_uses_default_tree_managed_process_factory(
    monkeypatch,
) -> None:
    from pdb2net import batching
    from pdb2net import main as legacy_main

    observed = {}

    def fake_batch_run(input_folder, run_batch, **kwargs):
        observed.update(input_folder=input_folder, run_batch=run_batch, kwargs=kwargs)
        return True

    monkeypatch.setattr(batching, "batch_run", fake_batch_run)

    assert legacy_main.batch_run("/inputs", timeout_minutes=3, size_limit_kb=4) is True
    assert observed["kwargs"] == {"timeout_minutes": 3, "size_limit_kb": 4}


def test_repeated_cli_calls_activate_fresh_explicit_configs(
    tmp_path: Path, monkeypatch, capsys
) -> None:
    from pdb2net.config_loader import config

    first = tmp_path / "first.json"
    second = tmp_path / "second.json"
    first.write_text(
        json.dumps({"distance_thresholds": {"ca_radius": 8.0}}),
        encoding="utf-8",
    )
    second.write_text(
        json.dumps({"distance_thresholds": {"ca_radius": 9.0}}),
        encoding="utf-8",
    )
    monkeypatch.delenv("PDB2NET_CONFIG_FILE", raising=False)

    for index, explicit in enumerate((first, second), start=1):
        assert main(
            [
                "run",
                "--input-dir",
                str(tmp_path / f"missing-{index}"),
                "--output-dir",
                str(tmp_path / f"outputs-{index}"),
                "--config",
                str(explicit),
                "--headless",
            ]
        ) == 1
        capsys.readouterr()

    assert config["distance_thresholds"]["ca_radius"] == 9.0
    assert "PDB2NET_CONFIG_FILE" not in os.environ


def test_run_returns_nonzero_and_web_summary_for_empty_input_dir(tmp_path) -> None:
    input_dir = tmp_path / "inputs"
    input_dir.mkdir()
    web_root = tmp_path / "web"

    exit_code = main([
        "run",
        "--input-dir",
        str(input_dir),
        "--output-dir",
        str(tmp_path / "outputs"),
        "--web-output-dir",
        str(web_root),
        "--headless",
    ])

    assert exit_code == 1
    assert (web_root / "summary.json").exists()
