from concurrent.futures import ProcessPoolExecutor
import json
import multiprocessing
import os
from pathlib import Path

import pytest

from pdb2net import config_loader


@pytest.mark.parametrize("filename", ["config.base.json", "config.linux.json", "config.local.json"])
def test_malformed_layer_cannot_silently_change_settings(tmp_path, monkeypatch, filename):
    monkeypatch.setattr(config_loader.platform, "system", lambda: "Linux")
    monkeypatch.setenv("PDB2NET_CONFIG_DIR", str(tmp_path))
    (tmp_path / filename).write_text('{"distance_thresholds":{"ca_radius":8},}')
    explicit = tmp_path / "job.json"
    explicit.write_text('{"open_in_cytoscape":false}')

    with pytest.raises(config_loader.ConfigError, match=filename):
        config_loader.load_config(explicit_file=explicit)


def test_missing_local_file_is_optional_but_present_file_must_be_readable(tmp_path, monkeypatch):
    monkeypatch.setenv("PDB2NET_CONFIG_DIR", str(tmp_path))
    (tmp_path / "config.base.json").write_text('{"distance_thresholds":{"ca_radius":8}}')
    assert config_loader.load_config()["distance_thresholds"]["ca_radius"] == 8
    (tmp_path / "config.local.json").mkdir()
    with pytest.raises(config_loader.ConfigError, match="config.local.json"):
        config_loader.load_config()


def test_old_package_config_does_not_override_active_layers(tmp_path, monkeypatch):
    monkeypatch.setattr(config_loader, "__file__", str(tmp_path / "config_loader.py"))
    monkeypatch.setenv("PDB2NET_CONFIG_DIR", str(tmp_path / "configs"))
    (tmp_path / "configs").mkdir()
    (tmp_path / "configs/config.local.json").write_text('{"workers":{"parsing":1}}')
    (tmp_path / "config.json").write_text('{"workers":{"parsing":8}}')
    assert config_loader.load_config()["workers"]["parsing"] == 1


@pytest.mark.parametrize(("section", "key", "invalid"), [
    ("workers", "parsing", "1"),
    ("workers", "blast_threads", False),
    ("workers", "parsing", None),
    ("workers", "blast_threads", 0),
    ("resource_limits", "max_detailed_interaction_rows", 9999.75),
    ("resource_limits", "max_input_files", "2"),
    ("resource_limits", "min_output_free_bytes", ""),
    ("combined_graph_limits", "max_nodes", 1.5),
    ("combined_graph_limits", "max_edges", True),
    ("blast", "use_blastp_short", "false"),
    ("blast", "batch_max_fasta_bytes", 0),
    ("blast", "short_query_length", 2.5),
    ("blast", "max_x_fraction", float("nan")),
])
def test_loader_and_api_reject_the_same_runtime_options(tmp_path, section, key, invalid):
    from pdb2net import pipeline

    overrides = {section: {key: invalid}}
    explicit = tmp_path / "job.json"
    explicit.write_text(json.dumps(overrides))
    with pytest.raises(config_loader.ConfigError, match=f"{section}.{key}"):
        config_loader.load_config(explicit_file=explicit)
    with pytest.raises(ValueError, match=f"{section}.{key}"):
        pipeline._validate_analysis_config(config_loader.load_config() | overrides)


def test_worker_and_limit_validation_respects_later_overrides(tmp_path, monkeypatch):
    explicit = tmp_path / "job.json"
    explicit.write_text(json.dumps({
        "workers": {"parsing": "1", "blast_threads": 2},
        "resource_limits": {"max_input_files": 2.5},
        "combined_graph_limits": {"max_edges": False},
    }))
    monkeypatch.setenv("PDB2NET_WORKERS_PARSING", "1")
    monkeypatch.setenv("PDB2NET_WORKERS_BLAST", "auto")
    monkeypatch.setenv("PDB2NET_MAX_INPUT_FILES", "3")
    monkeypatch.setenv("PDB2NET_COMBINED_MAX_EDGES", "4")
    cfg = config_loader.load_config(explicit_file=explicit)
    assert cfg["workers"] == {"parsing": 1, "blast_threads": "auto"}
    assert cfg["resource_limits"]["max_input_files"] == 3
    assert cfg["combined_graph_limits"]["max_edges"] == 4


@pytest.mark.parametrize("prepared", [False, True])
@pytest.mark.parametrize(("section", "key"), [
    ("blast", "use_blastp_short"), ("blast", "max_target_seqs_default"),
])
def test_direct_analysis_rejects_invalid_blast_settings_before_processing(tmp_path, prepared, section, key):
    from pdb2net.structure_analysis import analyze_mixed, analyze_prepared

    original = dict(config_loader.get_config())
    cfg = config_loader.load_config()
    cfg.update(output_path=str(tmp_path / "runs"), open_in_cytoscape=False)
    cfg[section][key] = "false"
    web = tmp_path / "web"
    try:
        with pytest.raises(config_loader.ConfigError, match=f"{section}.{key}"):
            if prepared:
                analyze_prepared([], cfg, web_output_dir=str(web))
            else:
                analyze_mixed(tmp_path / "missing", [], cfg, web_output_dir=str(web))
    finally:
        config_loader.activate_config(original)

    report = json.loads((web / "summary.json").read_bytes())
    assert report["status"] == "failed"
    assert f"{section}.{key}" in report["errors"][0]["message"]


@pytest.mark.parametrize("value", [0, -1, True, False, 1.5, "30", float("inf"), [], {}])
def test_search_timeout_rejects_invalid_json_values(tmp_path, monkeypatch, value):
    monkeypatch.delenv("PDB2NET_SEQUENCE_SEARCH_TIMEOUT_SECONDS", raising=False)
    explicit = tmp_path / "timeout.json"
    explicit.write_text(json.dumps({"sequence_search_timeout_seconds": value}))
    with pytest.raises(config_loader.ConfigError, match="sequence_search_timeout_seconds"):
        config_loader.load_config(explicit_file=explicit)


@pytest.mark.parametrize(("value", "env", "expected"), [
    (None, None, None), (1, None, 1), (3600, "", 3600),
    ("invalid", "5", 5), (30, "null", None),
])
def test_search_timeout_layers_and_disabled_default(tmp_path, monkeypatch, value, env, expected):
    monkeypatch.delenv("PDB2NET_SEQUENCE_SEARCH_TIMEOUT_SECONDS", raising=False)
    if env is not None:
        monkeypatch.setenv("PDB2NET_SEQUENCE_SEARCH_TIMEOUT_SECONDS", env)
    explicit = tmp_path / "timeout.json"
    explicit.write_text(json.dumps({"sequence_search_timeout_seconds": value}))
    assert config_loader.load_config(explicit_file=explicit)["sequence_search_timeout_seconds"] == expected


def _spawned_config_values() -> tuple[str, bool]:
    from pdb2net.config_loader import config

    return (
        str(config["structure_model_policy"]),
        bool(config["network_annotations"]["use_embedded_sifts"]),
    )


def test_load_config_does_not_create_output_path(tmp_path: Path, monkeypatch) -> None:
    cfg_dir = tmp_path / "configs"
    cfg_dir.mkdir()
    output_path = tmp_path / "not_created_by_import"
    (cfg_dir / "config.base.json").write_text(
        json.dumps(
            {
                "output_path": str(output_path),
                "input_folder_path": str(tmp_path / "inputs"),
                "open_in_cytoscape": False,
            }
        ),
        encoding="utf-8",
    )

    monkeypatch.setenv("PDB2NET_CONFIG_DIR", str(cfg_dir))

    cfg = config_loader.load_config()

    assert cfg["output_path"] == str(output_path)
    assert not output_path.exists()


@pytest.mark.parametrize("value", ["false", "true", 0, 1, None, [], {}])
def test_blast_flag_rejects_non_boolean_json(tmp_path, value):
    explicit = tmp_path / "blast.json"
    explicit.write_text(json.dumps({"blast": {"use_blastp_short": value}}))

    with pytest.raises(config_loader.ConfigError, match=r"blast\.use_blastp_short must be true or false"):
        config_loader.load_config(explicit_file=explicit)


@pytest.mark.parametrize("enabled", [False, True])
def test_boolean_validation_preserves_config_precedence(tmp_path, monkeypatch, enabled):
    lower = tmp_path / "configs"
    lower.mkdir()
    (lower / "config.base.json").write_text('{"open_in_cytoscape":"invalid"}')
    explicit = tmp_path / "blast.json"
    explicit.write_text(json.dumps({"open_in_cytoscape": enabled}))
    monkeypatch.setenv("PDB2NET_CONFIG_DIR", str(lower))

    monkeypatch.delenv("PDB2NET_OPEN_IN_CYTOSCAPE", raising=False)
    assert config_loader.load_config(explicit_file=explicit)["open_in_cytoscape"] is enabled
    explicit.write_text('{"open_in_cytoscape":"invalid"}')
    monkeypatch.setenv("PDB2NET_OPEN_IN_CYTOSCAPE", str(enabled).lower())
    assert config_loader.load_config(explicit_file=explicit)["open_in_cytoscape"] is enabled


def test_detailed_interaction_limits_default_to_unbounded_for_standalone_use(
    tmp_path: Path, monkeypatch
) -> None:
    cfg_dir = tmp_path / "configs"
    cfg_dir.mkdir()
    (cfg_dir / "config.base.json").write_text("{}", encoding="utf-8")
    monkeypatch.setenv("PDB2NET_CONFIG_DIR", str(cfg_dir))

    limits = config_loader.load_config()["resource_limits"]

    assert limits["max_detailed_interaction_rows"] is None
    assert limits["max_detailed_interaction_bytes"] is None
    assert limits["min_output_free_bytes"] is None


def test_detailed_interaction_limit_environment_overrides_are_numeric(
    monkeypatch,
) -> None:
    monkeypatch.setenv("PDB2NET_MAX_DETAILED_INTERACTION_ROWS", "123")
    monkeypatch.setenv("PDB2NET_MAX_DETAILED_INTERACTION_BYTES", "456")
    monkeypatch.setenv("PDB2NET_MIN_OUTPUT_FREE_BYTES", "789")
    loaded: dict[str, object] = {}

    config_loader._apply_env_overrides(loaded)

    assert loaded["resource_limits"] == {
        "max_detailed_interaction_rows": 123,
        "max_detailed_interaction_bytes": 456,
        "min_output_free_bytes": 789,
    }


def test_load_config_returns_a_fresh_snapshot(monkeypatch) -> None:
    first = config_loader.load_config()
    first["distance_thresholds"]["ca_radius"] = 7.5

    second = config_loader.load_config()

    assert second is not first
    assert second["distance_thresholds"]["ca_radius"] == 12.0


def test_environment_paths_are_normalized_after_overrides(
    tmp_path: Path, monkeypatch
) -> None:
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setenv("USERPROFILE", str(tmp_path))
    monkeypatch.setenv("PDB2NET_PDB_FASTA", "~/references/pdb_seqres.txt")

    loaded = config_loader.load_config()

    assert Path(loaded["pdb_fasta_path"]) == tmp_path / "references" / "pdb_seqres.txt"


@pytest.mark.parametrize(
    ("name", "value"),
    [
        ("PDB2NET_WORKERS_BLAST", "not-an-integer"),
        ("PDB2NET_OPEN_IN_CYTOSCAPE", "maybe"),
        ("PDB2NET_CA_RADIUS", "not-a-number"),
    ],
)
def test_invalid_environment_values_fail_as_configuration_errors(
    name: str, value: str, monkeypatch
) -> None:
    monkeypatch.setenv(name, value)

    with pytest.raises(config_loader.ConfigError, match=name):
        config_loader.load_config()


def test_explicit_config_is_direct_and_does_not_mutate_environment(
    tmp_path: Path, monkeypatch
) -> None:
    explicit = tmp_path / "job.json"
    explicit.write_text(
        json.dumps({"distance_thresholds": {"ca_radius": 8.0}}),
        encoding="utf-8",
    )
    monkeypatch.delenv("PDB2NET_CONFIG_FILE", raising=False)

    loaded = config_loader.load_config(explicit_file=explicit)

    assert loaded["distance_thresholds"]["ca_radius"] == 8.0
    assert "PDB2NET_CONFIG_FILE" not in os.environ


def test_explicit_config_must_exist(tmp_path: Path) -> None:
    with pytest.raises(config_loader.ConfigError, match="does not exist"):
        config_loader.load_config(explicit_file=tmp_path / "missing.json")


@pytest.mark.parametrize("layout_mode", ["prefuse_headless", "cytoscape_live"])
def test_removed_layout_backend_fails_instead_of_silent_fallback(
    tmp_path: Path, layout_mode: str
) -> None:
    explicit = tmp_path / "old-layout.json"
    explicit.write_text(json.dumps({"layout_mode": layout_mode}), encoding="utf-8")

    with pytest.raises(config_loader.ConfigError, match="layout_mode"):
        config_loader.load_config(explicit_file=explicit)


def test_higher_priority_explicit_config_can_replace_an_old_layout_value(
    tmp_path: Path, monkeypatch
) -> None:
    cfg_dir = tmp_path / "configs"
    cfg_dir.mkdir()
    (cfg_dir / "config.base.json").write_text(
        json.dumps({"layout_mode": "prefuse_headless"}),
        encoding="utf-8",
    )
    explicit = tmp_path / "current.json"
    explicit.write_text(json.dumps({"layout_mode": "python_fast"}), encoding="utf-8")
    monkeypatch.setenv("PDB2NET_CONFIG_DIR", str(cfg_dir))

    loaded = config_loader.load_config(explicit_file=explicit)

    assert loaded["layout_mode"] == "python_fast"


@pytest.mark.parametrize("layout_mode", [None, "prefuse_headless", "cytoscape_live"])
def test_pipeline_preflight_rejects_noncanonical_layout_mode(
    monkeypatch: pytest.MonkeyPatch, layout_mode: object
) -> None:
    from pdb2net import pipeline

    monkeypatch.setitem(pipeline.config, "layout_mode", layout_mode)

    with pytest.raises(pipeline.InputValidationError) as error:
        pipeline._validate_analysis_config()
    assert error.value.code == "INVALID_LAYOUT_MODE"


def test_config_snapshot_records_effective_layout_default(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    from pdb2net import pipeline

    monkeypatch.delitem(pipeline.config, "layout_mode", raising=False)

    assert pipeline._config_snapshot(pipeline.config["networks"])["layout_mode"] == "python_fast"


def test_spawned_worker_activates_the_parent_config_snapshot() -> None:
    from pdb2net import pipeline

    snapshot = config_loader.load_config()
    snapshot["structure_model_policy"] = "all"
    snapshot["network_annotations"]["use_embedded_sifts"] = False
    context = multiprocessing.get_context("spawn")

    with ProcessPoolExecutor(
        max_workers=1,
        mp_context=context,
        initializer=pipeline._activate_parsing_worker,
        initargs=(snapshot,),
    ) as executor:
        observed = executor.submit(_spawned_config_values).result(timeout=30)

    assert observed == ("all", False)
