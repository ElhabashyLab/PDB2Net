"""Runs share neither diagnostic files nor artifacts with previous runs."""

import copy
from dataclasses import replace
import json
import os
from pathlib import Path
import shutil
from types import SimpleNamespace

import pytest

from pdb2net import config_loader, outputs, pipeline
from pdb2net.__main__ import main
from pdb2net.input_contract import InputValidationError
from pdb2net.structure_analysis import analyze_prepared, prepare_structure


@pytest.mark.parametrize("local,public", [
    ("out", "out"), ("out", "out/web"), ("out/work", "out"), ("out", "other/../out"),
])
def test_pipeline_rejects_overlapping_roots_before_any_writes(tmp_path, monkeypatch, local, public):
    monkeypatch.setitem(pipeline.config, "output_path", str(tmp_path / local))
    with pytest.raises(InputValidationError, match="OVERLAPPING_OUTPUT_PATHS"):
        pipeline.run_pipeline(str(tmp_path / "inputs"), web_output_dir=str(tmp_path / public))
    assert not list(tmp_path.iterdir())


def test_pipeline_checks_resolved_parents(tmp_path, monkeypatch, make_symlink):
    root = tmp_path / "out"
    root.mkdir()
    alias = tmp_path / "alias"
    make_symlink(alias, root, target_is_directory=True)
    monkeypatch.setitem(pipeline.config, "output_path", str(alias / "work"))
    with pytest.raises(InputValidationError, match="OVERLAPPING_OUTPUT_PATHS"):
        pipeline.run_pipeline(str(tmp_path / "inputs"), web_output_dir=str(root))
    assert not list(root.iterdir())


@pytest.fixture
def settings(tmp_path, monkeypatch):
    previous = copy.deepcopy(config_loader.get_config())
    base = json.loads((Path(config_loader.__file__).parent / "configs/config.base.json").read_bytes())
    for key in list(os.environ):
        if key.startswith("PDB2NET_"):
            monkeypatch.delenv(key)
    monkeypatch.setenv("PDB2NET_CONFIG_DIR", str(tmp_path))
    try:
        yield dict(base, output_path=str(tmp_path / "work"), open_in_cytoscape=False)
    finally:
        config_loader.activate_config(previous)


def test_cli_rejects_overlapping_paths_without_touching_existing_files(tmp_path, settings, capsys):
    (tmp_path / "config.base.json").write_text(json.dumps(settings))
    root = tmp_path / "out"
    root.mkdir()
    sentinel = root / "summary.json"
    sentinel.write_bytes(b"keep")
    assert main(["run", "--headless", "--input-dir", str(tmp_path / "inputs"),
                 "--output-dir", str(root), "--web-output-dir", str(root)]) == 1
    assert "OVERLAPPING_OUTPUT_PATHS" in capsys.readouterr().err
    assert list(root.iterdir()) == [sentinel] and sentinel.read_bytes() == b"keep"


@pytest.mark.parametrize("where", ["chain_dir", "distances_dir", "run_output_path"])
def test_prepared_rejects_even_unlisted_files_in_explicit_run(tmp_path, settings, where):
    paths = outputs.create_run_output_paths(str(tmp_path / "private"))
    sentinel = Path(getattr(paths, where), ".keep")
    sentinel.write_bytes(b"keep")
    with pytest.raises(InputValidationError, match="RUN_OUTPUT_DIR_NOT_EMPTY"):
        analyze_prepared([], settings, output_paths=paths, web_output_dir=str(tmp_path / "web"))
    assert not (tmp_path / "web").exists() and not Path(paths.manifest_file).exists()
    assert sentinel.read_bytes() == b"keep"


def test_prepared_checks_explicit_run_even_outside_configured_root(tmp_path, settings):
    paths = outputs.create_run_output_paths(str(tmp_path / "private"))
    with pytest.raises(InputValidationError, match="OVERLAPPING_OUTPUT_PATHS"):
        analyze_prepared([], settings, output_paths=paths, web_output_dir=paths.chain_dir)
    foreign = tmp_path / "foreign.json"
    foreign.write_bytes(b"keep")
    with pytest.raises(InputValidationError, match="INVALID_RUN_OUTPUT_PATHS"):
        analyze_prepared([], settings, output_paths=replace(paths, manifest_file=str(foreign)))
    assert not any(path.is_file() for path in Path(paths.run_output_path).rglob("*"))
    assert foreign.read_bytes() == b"keep"


@pytest.fixture
def analysis_settings(settings, integration_config):
    cfg = dict(integration_config, output_path=settings["output_path"], export_detailed_interactions=True)
    cfg["networks"] = {field: field == "chain_per_pdb" for field in cfg["networks"]}
    config_loader.activate_config(cfg)
    return cfg


@pytest.mark.integration
def test_two_prepared_inputs_cannot_reuse_run_or_overwrite_reports(tmp_path, data_files, analysis_settings):
    facts, streams = [], {}
    for name in ("1bna.cif", "4hhb.pdb"):
        rows = []
        payload = prepare_structure(data_files[name], contact_sink=rows.append)
        facts.append(payload)
        streams[payload["structure_identity"]["canonical_id"]] = lambda rows=rows: iter(rows)
    paths = outputs.create_run_output_paths(analysis_settings["output_path"])
    analyze_prepared(facts[:1], analysis_settings, paths, streams, web_output_dir=str(tmp_path / "web-a"))
    first = Path(paths.run_output_path)
    original = {p: p.read_bytes() for p in first.rglob("*") if p.is_file()}
    with pytest.raises(InputValidationError, match="RUN_OUTPUT_DIR_NOT_EMPTY"):
        analyze_prepared(facts[1:], analysis_settings, paths, streams, web_output_dir=str(tmp_path / "web-b"))
    assert not (tmp_path / "web-b").exists()
    assert {p: p.read_bytes() for p in first.rglob("*") if p.is_file()} == original
    analyze_prepared(facts[1:], analysis_settings, contact_sources=streams, web_output_dir=str(tmp_path / "web-b"))
    for web, name in (("web-a", "1BNA"), ("web-b", "4HHB")):
        report = json.loads((tmp_path / web / "summary.json").read_bytes())
        assert len(report["networks"]) == len(report["interactions"]) == 1
        assert all(name in filename for filename in report["networks"] + report["interactions"])


@pytest.mark.integration
def test_prepared_reserves_explicit_run_before_reading_input(tmp_path, data_files, analysis_settings):
    cfg = dict(analysis_settings, export_detailed_interactions=False)
    paths = outputs.create_run_output_paths(cfg["output_path"])
    nested = prepare_structure(data_files["1bna.cif"])
    outer = prepare_structure(data_files["4hhb.pdb"])

    def structures():
        with pytest.raises(InputValidationError, match="RUN_OUTPUT_DIR_NOT_EMPTY"):
            analyze_prepared([nested], cfg, paths, web_output_dir=str(tmp_path / "nested"))
        yield outer

    analyze_prepared(structures(), cfg, paths, web_output_dir=str(tmp_path / "outer"))
    assert not (tmp_path / "nested").exists()
    report = json.loads((tmp_path / "outer/summary.json").read_bytes())
    assert report["status"] == "success"
    assert len(report["networks"]) == 1 and "4HHB" in report["networks"][0]


@pytest.mark.integration
@pytest.mark.parametrize("prepared,stage", [
    (False, "open_network"), (False, "copy_csv"), (False, "open_summary"), (False, "final_log"),
    (True, "copy_csv"), (True, "open_summary"),
])
def test_interrupt_rolls_back_only_public_files(
    tmp_path, data_files, analysis_settings, monkeypatch, prepared, stage,
):
    web = tmp_path / "web"
    original_copy = shutil.copy2
    interrupted = False

    def interrupt(source, target, **kwargs):
        if stage == "copy_csv" and Path(target).parent == web / "interactions":
            assert list((web / "networks").glob("*.cx2"))
            Path(target).write_bytes(b"partial")
            raise KeyboardInterrupt
        return original_copy(source, target, **kwargs)

    def interrupt_stat(fd):
        nonlocal interrupted
        if not interrupted and (stage == "open_network" or
                                stage == "open_summary" and list(web.glob(".summary.json.*.tmp"))):
            interrupted = True
            raise KeyboardInterrupt
        return os.fstat(fd)

    def interrupt_log(*args, **kwargs):
        if list(Path(analysis_settings["output_path"]).glob("*/run_summary.json")):
            raise KeyboardInterrupt

    monkeypatch.setattr(outputs.shutil, "copy2", interrupt)
    monkeypatch.setattr(outputs, "os", SimpleNamespace(**{**vars(os), "fstat": interrupt_stat}))
    if stage == "final_log":
        monkeypatch.setattr(pipeline.logger, "info", interrupt_log)
    source = data_files["1bna.cif"]
    if prepared:
        rows = []
        facts = prepare_structure(source, contact_sink=rows.append)
        with pytest.raises(KeyboardInterrupt):
            analyze_prepared([facts], analysis_settings, contact_sources={"pdb_00001bna": lambda: iter(rows)},
                             web_output_dir=str(web))
    else:
        inputs = tmp_path / "inputs"
        inputs.mkdir()
        shutil.copyfile(source, inputs / source.name)
        (tmp_path / "config.base.json").write_text(json.dumps(analysis_settings))
        assert main(["run", "--headless", "--input-dir", str(inputs), "--output-dir", analysis_settings["output_path"],
                     "--web-output-dir", str(web)]) == 130
    assert [p for p in web.rglob("*") if p.is_file()] == [web / "summary.json"]
    report = json.loads((web / "summary.json").read_bytes())
    assert report["status"] == "failed" and report["errors"][0]["code"] == "RUN_INTERRUPTED"
    assert report["networks"] == report["interactions"] == []
    internal = Path(analysis_settings["output_path"])
    assert list(internal.glob("*/chain/*.cx2")) and list(internal.glob("*/distances/*.csv"))
