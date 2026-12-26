import json
import hashlib
import os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from types import SimpleNamespace

import pytest

from pdb2net import __version__
from pdb2net import outputs
from pdb2net.input_contract import InputValidationError
from pdb2net.outputs import (
    OUTPUT_CONTRACT_VERSION,
    collect_web_outputs,
    create_run_output_paths,
    reserve_web_output_directory,
    write_failed_run_manifest,
    write_run_manifest,
    write_run_summary,
)
from pdb2net.structure_identity import identity_from_official_id


@pytest.mark.parametrize(("platform", "failure"), [
    ("nt", None), ("posix", None),
    ("nt", "file"), ("posix", "file"),
    ("nt", "replace"), ("posix", "replace"), ("posix", "directory"),
])
def test_summary_sync_order_and_failures(tmp_path, monkeypatch, platform, failure):
    path = tmp_path / "summary.json"
    calls = []
    directory_fd = -123

    def sync(fd):
        kind = "directory" if fd == directory_fd else "file"
        calls.append(kind)
        if failure == kind:
            raise OSError("injected sync failure")
        if kind == "file":
            os.fsync(fd)

    def replace(source, target):
        assert calls == ["file"]
        calls.append("replace")
        if failure == "replace":
            raise OSError("injected replace failure")
        os.replace(source, target)

    def open_directory(directory, flags):
        assert platform == "posix" and directory == tmp_path and flags == os.O_RDONLY
        assert calls == ["file", "replace"]
        return directory_fd

    def close_directory(fd):
        assert fd == directory_fd
        calls.append("close")

    monkeypatch.setattr(outputs, "os", SimpleNamespace(**{
        **vars(os), "name": platform, "fsync": sync, "replace": replace,
        "open": open_directory, "close": close_directory,
    }))
    if failure:
        with pytest.raises(OSError, match="injected"):
            outputs._write_public_summary(path, {"status": "success"})
    else:
        outputs._write_public_summary(path, {"status": "success"})
        assert json.loads(path.read_text()) == {"status": "success"}
        assert calls == (["file", "replace", "directory", "close"] if platform == "posix" else ["file", "replace"])
    if failure == "directory":
        assert calls[-1] == "close"
    if failure in {"file", "replace"}:
        assert not path.exists()
    assert not list(tmp_path.glob(".*.tmp"))


def _literal_cx2() -> str:
    return json.dumps(
        [
            {"CXVersion": "2.0", "hasFragments": False},
            {
                "metaData": [
                    {"name": "attributeDeclarations", "elementCount": 1},
                    {"name": "networkAttributes", "elementCount": 1},
                    {"name": "nodes", "elementCount": 2},
                    {"name": "edges", "elementCount": 1},
                    {"name": "visualProperties", "elementCount": 1},
                ]
            },
            {
                "attributeDeclarations": [
                    {
                        "networkAttributes": {"name": {"d": "string"}},
                        "nodes": {"name": {"d": "string"}},
                        "edges": {"interaction": {"d": "string"}},
                    }
                ]
            },
            {"networkAttributes": [{"name": "fixture"}]},
            {
                "nodes": [
                    {"id": 0, "x": 0.0, "y": 0.0, "v": {"name": "A"}},
                    {"id": 1, "x": 1.0, "y": 1.0, "v": {"name": "B"}},
                ]
            },
            {"edges": [{"id": 0, "s": 0, "t": 1, "v": {"interaction": "x"}}]},
            {"visualProperties": [{}]},
            {"status": [{"error": "", "success": True}]},
        ]
    )


def test_annotation_summary_omits_local_search_paths(monkeypatch):
    from pdb2net import pipeline
    monkeypatch.setitem(pipeline.config, "blastp_executable", "/private/blastp")
    monkeypatch.setitem(pipeline.config, "blast_db_path", "/private/database")
    summary = pipeline._annotation_summary([])
    assert "/private" not in json.dumps(summary)
    assert summary["swissprot"]["coverage_relaxation"]["subtract_coverage_fraction"] == 0.05


def test_only_public_release_numbers_are_exposed_from_sifts(tmp_path, monkeypatch):
    from pdb2net import pipeline
    from pdb2net.outputs import _public_references

    source = tmp_path / "sifts.tsv"
    monkeypatch.setitem(pipeline.config, "sifts_tsv_path", str(source))
    source.write_text("# 2026/12/13 - 17:01 | PDB: 50.26 | UniProt: 2026.04\n")
    refs = _public_references(pipeline._reference_summary())
    assert refs["sifts_release"] == {"date": "2026/12/13", "pdb": "50.26", "uniprot": "2026.04"}
    assert str(tmp_path) not in str(refs)
    source.write_text("# arbitrary private header\n")
    assert "sifts_release" not in _public_references(pipeline._reference_summary())


def test_write_run_manifest_is_additive_and_machine_readable(tmp_path: Path) -> None:
    paths = create_run_output_paths(str(tmp_path), timestamp="2026-01-02_03-04-05")

    write_run_manifest(
        paths.manifest_file,
        input_files=["/inputs/a.pdb"],
        output_paths=paths,
        config_snapshot={"open_in_cytoscape": False},
        status="success",
        started_at="2026-01-02T03:04:05",
        finished_at="2026-01-02T03:04:06",
        total_time=1.25,
        annotations={"chains_total": 1, "by_source": {"sifts": 1}},
        references={"manifest_id": "mini-ref-v1"},
        resources={"input": {"total_bytes": 123}},
        skipped_outputs=[{"name": "Combined_Network_X", "reason": "combined_graph_limit_exceeded"}],
    )

    manifest = json.loads(Path(paths.manifest_file).read_text(encoding="utf-8"))
    assert manifest["output_contract_version"] == OUTPUT_CONTRACT_VERSION
    assert manifest["pdb2net_version"] == __version__
    assert manifest["status"] == "success"
    assert manifest["started_at"] == "2026-01-02T03:04:05"
    assert manifest["finished_at"] == "2026-01-02T03:04:06"
    assert manifest["input_files"] == ["/inputs/a.pdb"]
    assert manifest["input_path"] is None
    assert manifest["outputs"]["runtime_analysis"] == paths.log_file
    assert manifest["config"]["open_in_cytoscape"] is False
    assert manifest["counts"]["input_files"] == 1
    assert manifest["annotations"]["by_source"] == {"sifts": 1}
    assert manifest["references"]["manifest_id"] == "mini-ref-v1"
    assert manifest["resources"]["input"]["total_bytes"] == 123
    assert manifest["skipped_outputs"][0]["name"] == "Combined_Network_X"


def test_create_run_output_paths_reserves_a_unique_directory(tmp_path: Path) -> None:
    first = create_run_output_paths(str(tmp_path), timestamp="2026-01-02_03-04-05")
    Path(first.chain_dir, "first.cx2").write_text("first", encoding="utf-8")

    second = create_run_output_paths(str(tmp_path), timestamp="2026-01-02_03-04-05")

    assert Path(first.run_output_path).name == "2026-01-02_03-04-05"
    assert Path(second.run_output_path).name == "2026-01-02_03-04-05_2"
    assert first.run_output_path != second.run_output_path
    assert not Path(second.chain_dir, "first.cx2").exists()


def test_create_run_output_paths_is_safe_under_concurrency(tmp_path: Path) -> None:
    def create_path(_index: int) -> str:
        return create_run_output_paths(
            str(tmp_path), timestamp="2026-01-02_03-04-05"
        ).run_output_path

    with ThreadPoolExecutor(max_workers=8) as executor:
        paths = list(executor.map(create_path, range(8)))

    assert len(set(paths)) == 8


def test_only_one_caller_can_claim_the_same_explicit_run(tmp_path):
    paths = create_run_output_paths(str(tmp_path))

    def claim(_):
        try:
            outputs.reserve_run_output_paths(paths)
        except InputValidationError as error:
            return error.code
        return "reserved"

    with ThreadPoolExecutor(max_workers=8) as executor:
        results = list(executor.map(claim, range(8)))

    assert results.count("reserved") == 1
    assert results.count("RUN_OUTPUT_DIR_NOT_EMPTY") == 7


def test_write_failed_run_manifest_records_error_code(tmp_path: Path) -> None:
    error = InputValidationError("NO_VALID_INPUT_FILES", "no valid files")

    paths = write_failed_run_manifest(
        str(tmp_path),
        input_path="/inputs",
        config_snapshot={"open_in_cytoscape": False},
        error=error,
        started_at="2026-01-02T03:04:05",
    )

    manifest = json.loads(Path(paths.manifest_file).read_text(encoding="utf-8"))
    summary = json.loads(Path(paths.summary_file).read_text(encoding="utf-8"))
    assert manifest["status"] == "failed"
    assert summary["status"] == "failed"
    assert summary["output_contract_version"] == OUTPUT_CONTRACT_VERSION
    assert summary["pdb2net_version"] == __version__
    assert manifest["input_path"] == "/inputs"
    assert manifest["errors"][0]["code"] == "NO_VALID_INPUT_FILES"
    assert manifest["errors"][0]["message"].startswith("NO_VALID_INPUT_FILES")
    assert Path(paths.summary_file).exists()


def test_collect_web_outputs_creates_stable_summary_networks_and_interactions(tmp_path: Path) -> None:
    paths = create_run_output_paths(str(tmp_path / "internal"), timestamp="2026-01-02_03-04-05")
    Path(paths.combined_dir, "A.cx2").write_text(_literal_cx2(), encoding="utf-8")
    Path(paths.protein_dir, "B.cx2").write_text(_literal_cx2(), encoding="utf-8")
    Path(paths.chain_dir, "C.cx2").write_text(_literal_cx2(), encoding="utf-8")
    Path(paths.distances_dir, "D.csv").write_text("source,target\nA,B\n", encoding="utf-8")
    Path(paths.log_file).write_text("runtime", encoding="utf-8")
    identity = identity_from_official_id("1abc").as_dict()

    write_run_manifest(
        paths.manifest_file,
        input_files=["/inputs/a.pdb"],
        output_paths=paths,
        config_snapshot={
            "networks": {"chain_per_pdb": True},
            "structure_model_policy": "first",
            "export_detailed_interactions": True,
        },
        status="success",
        started_at="2026-01-02T03:04:05",
        finished_at="2026-01-02T03:04:06",
        total_time=1.25,
        annotations={"chains_total": 1},
        references={"manifest_id": "mini-ref-v1"},
        resources={"input": {"total_bytes": 123}},
        skipped_outputs=[{"name": "Combined_Network_X", "reason": "combined_graph_limit_exceeded"}],
        extra_counts={"structures": 1, "chains": 2},
        identities=[identity],
        structure_inputs=[
            {
                "file": "/inputs/a.pdb",
                    "identity": identity,
                    "format": "pdb",
                    "kind": "pdb",
                    "embedded_annotation_counts": {
                        "uniprot": 0,
                        "pfam": 0,
                        "cath": 0,
                        "scop2": 0,
                    },
            }
        ],
    )
    write_run_summary(paths)

    (tmp_path / "outputs").mkdir()
    collect_web_outputs(paths, str(tmp_path / "outputs"))

    web_root = tmp_path / "outputs"
    assert (web_root / "summary.json").exists()
    assert (web_root / "networks" / "A.cx2").read_text(encoding="utf-8") == _literal_cx2()
    assert (web_root / "networks" / "B.cx2").read_text(encoding="utf-8") == _literal_cx2()
    assert (web_root / "networks" / "C.cx2").read_text(encoding="utf-8") == _literal_cx2()
    assert (web_root / "interactions" / "D.csv").read_text(encoding="utf-8") == "source,target\nA,B\n"

    summary = json.loads((web_root / "summary.json").read_text(encoding="utf-8"))
    assert summary["output_contract_version"] == OUTPUT_CONTRACT_VERSION
    assert summary["pdb2net_version"] == __version__
    assert summary["status"] == "success"
    assert summary["started_at"] == "2026-01-02T03:04:05"
    assert summary["finished_at"] == "2026-01-02T03:04:06"
    assert summary["input_files"] == ["a.pdb"]
    assert summary["identities"] == [identity]
    assert summary["structure_inputs"][0]["file"] == "a.pdb"
    assert summary["networks"] == ["networks/A.cx2", "networks/B.cx2", "networks/C.cx2"]
    assert summary["interactions"] == ["interactions/D.csv"]
    assert summary["counts"] == {
        "networks": 3,
        "interactions": 1,
        "structures": 1,
        "chains": 2,
        "skipped_outputs": 1,
    }
    assert summary["config"]["structure_model_policy"] == "first"
    assert "open_in_cytoscape" not in summary["config"]
    assert summary["annotations"] == {"chains_total": 1}
    assert summary["references"]["manifest_id"] == "mini-ref-v1"
    assert summary["resources"]["input"]["total_bytes"] == 123
    assert summary["skipped_outputs"][0]["name"] == "Combined_Network_X"
    assert "run_summary" not in summary
    assert "internal_run_output_path" not in summary
    network_record = summary["artifacts"]["networks"][0]
    assert network_record["nodes"] == 2
    assert network_record["edges"] == 1
    assert network_record["sha256"] == hashlib.sha256(_literal_cx2().encode()).hexdigest()
    csv_record = summary["artifacts"]["interactions"][0]
    assert csv_record["rows"] == 1
    assert csv_record["columns"] == ["source", "target"]


def test_collect_web_outputs_rejects_a_nonempty_target(tmp_path: Path) -> None:
    paths = create_run_output_paths(str(tmp_path / "internal"), timestamp="2026-01-02_03-04-05")
    write_run_manifest(
        paths.manifest_file,
        input_files=[],
        output_paths=paths,
        config_snapshot={},
        status="failed",
        started_at="2026-01-02T03:04:05",
        finished_at="2026-01-02T03:04:06",
        total_time=1.0,
        errors=[{"code": "CORE_FAILED", "message": "failed"}],
    )
    write_run_summary(paths)
    web_root = tmp_path / "outputs"
    web_root.mkdir()
    sentinel = web_root / "existing.txt"
    sentinel.write_text("keep", encoding="utf-8")

    with pytest.raises(InputValidationError) as error:
        collect_web_outputs(paths, str(web_root))

    assert error.value.code == "WEB_OUTPUT_DIR_NOT_EMPTY"
    assert sentinel.read_text(encoding="utf-8") == "keep"
    assert set(web_root.iterdir()) == {sentinel}


def test_web_output_reservation_is_exclusive(tmp_path: Path) -> None:
    web_root = tmp_path / "outputs"
    web_root.mkdir()

    reserve_web_output_directory(str(web_root))

    with pytest.raises(InputValidationError) as error:
        reserve_web_output_directory(str(web_root))
    assert error.value.code == "WEB_OUTPUT_DIR_NOT_EMPTY"


@pytest.mark.parametrize("code,message", [
    ("REFERENCE_FILE_MISSING", "Missing: SIFTS (sifts_tsv_path): private file.tsv"),
    ("REFERENCE_FILE_MISSING", "Missing: SIFTS (sifts_tsv_path): private data/reference file.tsv"),
    ("INPUT_PATH_NOT_FOUND", "Missing input folder: /work/private data/model folder"),
    ("INPUT_PATH_NOT_FOUND", "Missing input folder: private data"),
    ("NO_VALID_INPUT_FILES", "No files in private data"),
    ("BLASTP_NOT_FOUND", "Missing command: private_tool"),
    ("BLAST_DATABASE_MISSING", "Missing database: /private/database"),
    ("INPUT_PATH_NOT_FOUND", r"Missing input: ..\private data\source\x.cif"),
    ("PermissionError", "private details of a system error"),
])
def test_public_report_keeps_internal_paths_and_exception_text_private(tmp_path, code, message):
    paths = create_run_output_paths(str(tmp_path / "internal"))
    write_run_manifest(
        paths.manifest_file, input_files=[], output_paths=paths, config_snapshot={},
        status="failed", started_at="2026-01-02T03:04:05", finished_at="2026-01-02T03:04:06",
        total_time=1.0, errors=[{"code": code, "message": message}],
    )
    write_run_summary(paths)
    summary = collect_web_outputs(paths, str(tmp_path / "outputs"))
    assert summary["errors"][0]["code"] == code
    assert "private" not in json.dumps(summary)
    assert json.loads(Path(paths.manifest_file).read_bytes())["errors"][0]["message"] == message


def test_failed_web_summary_is_diagnostic_only_and_never_copies_partial_artifacts(
    tmp_path: Path,
) -> None:
    paths = create_run_output_paths(str(tmp_path / "internal"), timestamp="2026-01-02_03-04-05")
    Path(paths.chain_dir, "partial.cx2").write_text(_literal_cx2(), encoding="utf-8")
    write_run_manifest(
        paths.manifest_file,
        input_files=["/private/input.cif"],
        output_paths=paths,
        config_snapshot={},
        status="failed",
        started_at="2026-01-02T03:04:05",
        finished_at="2026-01-02T03:04:06",
        total_time=1.0,
        errors=[{"code": "CORE_FAILED", "message": "failed at /private/reference/db"}],
    )
    write_run_summary(paths)

    summary = collect_web_outputs(paths, str(tmp_path / "outputs"))

    assert summary["status"] == "failed"
    assert summary["networks"] == []
    assert summary["interactions"] == []
    assert summary["artifacts"] == {"networks": [], "interactions": []}
    assert list((tmp_path / "outputs" / "networks").iterdir()) == []
    assert "/private" not in json.dumps(summary)


@pytest.mark.parametrize("failure", ["second_copy", "partial_copy", "summary"])
@pytest.mark.parametrize("error", [OSError, KeyboardInterrupt])
def test_publication_failure_removes_only_its_own_artifacts(tmp_path, monkeypatch, failure, error) -> None:
    paths = create_run_output_paths(str(tmp_path / "internal"))
    for name in ("A.cx2", "B.cx2"):
        Path(paths.chain_dir, name).write_text(_literal_cx2(), encoding="utf-8")
    Path(paths.distances_dir, "contacts.csv").write_text("a,b\n1,2\n", encoding="utf-8")
    Path(paths.log_file).write_text("runtime", encoding="utf-8")
    identity = identity_from_official_id("1abc").as_dict()
    write_run_manifest(
        paths.manifest_file, input_files=["1abc.pdb"], output_paths=paths,
        config_snapshot={}, status="success", started_at="2026-01-01T00:00:00",
        finished_at="2026-01-01T00:00:01", total_time=1,
        references={"manifest_id": "review-fixture"}, identities=[identity],
        structure_inputs=[{"file": "1abc.pdb", "identity": identity, "format": "pdb", "kind": "pdb",
                           "embedded_annotation_counts": {key: 0 for key in ("uniprot", "pfam", "cath", "scop2")}}],
    )
    write_run_summary(paths)
    web = tmp_path / "web"
    reserve_web_output_directory(str(web))
    sentinel = web / "networks" / "A.cx2"
    sentinel.write_text("unrelated", encoding="utf-8")
    original_copy = outputs.shutil.copy2
    original_summary = outputs._write_public_summary
    calls = 0

    def copy(source, destination, **kwargs):
        nonlocal calls
        calls += 1
        if calls == 2 and failure != "summary":
            if failure == "partial_copy":
                Path(destination).write_bytes(b"incomplete")
            raise error("injected publication failure")
        return original_copy(source, destination, **kwargs)

    def summary(path, value, **kwargs):
        original_summary(path, value, **kwargs)
        if value["status"] == "success":
            raise error("injected publication failure")

    with monkeypatch.context() as patch:
        patch.setattr(outputs.shutil, "copy2", copy)
        if failure == "summary":
            patch.setattr(outputs, "_write_public_summary", summary)
        with pytest.raises(error, match="injected publication failure"):
            collect_web_outputs(paths, str(web), web_output_prepared=True)

    assert list((web / "networks").iterdir()) == [sentinel]
    assert list((web / "interactions").iterdir()) == []
    assert not (web / "runtime_analysis.txt").exists()
    assert not (web / "summary.json").exists()
    assert sentinel.read_text(encoding="utf-8") == "unrelated"
    assert Path(paths.chain_dir, "A.cx2").read_text(encoding="utf-8") == _literal_cx2()


@pytest.mark.parametrize("name", ["summary.json", f".summary.json.{os.getpid()}.tmp"])
def test_reserved_web_output_preserves_existing_summary_files(tmp_path, name):
    paths = write_failed_run_manifest(
        str(tmp_path / "internal"), input_path="inputs", config_snapshot={}, error=OSError("test")
    )
    web = tmp_path / "web"
    reserve_web_output_directory(str(web))
    sentinel = web / name
    sentinel.write_bytes(b"keep")
    with pytest.raises((InputValidationError, FileExistsError)):
        collect_web_outputs(paths, str(web), web_output_prepared=True)
    assert sentinel.read_bytes() == b"keep"
    assert [p for p in web.rglob("*") if p.is_file()] == [sentinel]


def test_rollback_skips_replacements_and_continues_after_unlink_failure(tmp_path, monkeypatch):
    own, replaced, locked = (tmp_path / name for name in ("own", "replaced", "locked"))
    for path in (own, replaced, locked):
        path.write_bytes(b"partial")
    created = {p: p.stat() for p in (own, replaced, locked)}
    foreign = tmp_path / "foreign"
    foreign.write_bytes(b"keep")
    foreign.replace(replaced)
    unlink = Path.unlink

    def remove(path):
        if path == locked:
            raise PermissionError("locked")
        unlink(path)

    monkeypatch.setattr(Path, "unlink", remove)
    error = KeyboardInterrupt()
    outputs._rollback_publication(created, error)
    assert not own.exists() and replaced.read_bytes() == b"keep"
    assert "locked" in error.__notes__[0]
