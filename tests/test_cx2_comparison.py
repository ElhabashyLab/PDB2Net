"""Check the independent comparison tool using explicitly specified graphs."""

import copy
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys

import pytest


SCRIPT = Path(__file__).resolve().parents[1] / "scripts/compare_cx2_outputs.py"
SPEC = importlib.util.spec_from_file_location("cx2_comparison", SCRIPT)
comparison = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(comparison)


@pytest.fixture
def network():
    # The expected graph is written independently of the production exporter.
    return [
        {"CXVersion": "2.0", "hasFragments": False},
        {"nodes": [
            {"id": 0, "x": 0.0, "y": 0.0, "v": {
                "name": "1ABC:A", "molecule_type": "Protein",
                "molecule_name": "Protein A", "uniprot_id": "P12345",
                "tooltip": "Type: Protein\nUniProt: P12345",
                "aa_len": 10, "nt_len": 0, "node_kind": "chain",
                "source_chains": "1ABC:A", "source_file": "1abc.pdb",
                "annotation_source": "embedded_sifts",
                "annotation_confidence": "high", "matched_id": "P12345",
                "representative_accession": "P12345",
                "embedded_uniprot_status": "unique_best_mapping",
                "annotation_pfam": '[{"accession":"PF00001","pdb_start":1,"pdb_end":10}]',
            }},
            {"id": 1, "x": 10.0, "y": 0.0, "v": {
                "name": "1ABC:B", "molecule_type": "Protein", "uniprot_id": "Q99999",
            }},
        ]},
        {"edges": [
            {"id": 0, "s": 0, "t": 1, "v": {
                "interaction": "Protein-Protein", "all_atoms_count": 4,
            }},
        ]},
    ]


def _aspects(document):
    return {key: value for block in document for key, value in block.items()}


def _compare(actual, expected):
    return comparison.compare_networks(
        comparison.extract_canonical_network(actual),
        comparison.extract_canonical_network(expected),
    )


@pytest.mark.parametrize(("field", "value"), [
    ("aa_len", 100000), ("nt_len", 7), ("node_kind", "protein"),
    ("uniprot_id", "Q99999"), ("molecule_name", "Wrong protein"),
    ("source_chains", "2XYZ:A"), ("annotation_source", "blastp_swissprot"),
    ("annotation_confidence", "low"), ("matched_id", "Q99999"),
    ("representative_accession", "Q99999"),
    ("embedded_uniprot_status", "ambiguous_multi_mapping"),
    ("annotation_pfam", "WRONG"), ("annotation_pfam_total", 17),
])
def test_changed_scientific_node_attribute_fails(network, field, value):
    actual = copy.deepcopy(network)
    _aspects(actual)["nodes"][0]["v"][field] = value
    result = _compare(actual, network)
    assert result["status"] == "FAIL"
    assert any(item["field"] == field for item in result["node_differences"])


@pytest.mark.parametrize("field", ["aa_len", "uniprot_id", "molecule_type", "annotation_pfam"])
def test_missing_scientific_attribute_fails_even_with_matching_tooltip(network, field):
    actual = copy.deepcopy(network)
    del _aspects(actual)["nodes"][0]["v"][field]
    assert _compare(actual, network)["status"] == "FAIL"


@pytest.mark.parametrize(("field", "original", "changed"), [
    ("swissprot_decision", "observed_identity95", "unique_full_observed_match"),
    ("lineage_check", "unknown", "compatible"),
    ("alignment_identity_percent", 98.2, 98.3),
    ("query_coverage_percent", 100.0, 95.0),
    ("search_evalue", 1e-80, 2e-80),
    ("unassigned_reason", "no_hit", "ambiguous_external_mapping"),
    ("assembly_id", "A", "a"),
    ("source_chain_id", "A", "B"),
    ("assembly_operator", "1", "1*2"),
])
def test_missing_or_changed_provenance_fails(network, field, original, changed):
    baseline = copy.deepcopy(network)
    _aspects(baseline)["nodes"][0]["v"][field] = original
    for candidate in (network, copy.deepcopy(baseline)):
        if candidate is not network:
            _aspects(candidate)["nodes"][0]["v"][field] = changed
        comparison_result = _compare(candidate, baseline)
        assert comparison_result["status"] == "FAIL"
        assert [d["field"] for d in comparison_result["node_differences"]] == [field]


@pytest.mark.parametrize("kind", [
    "node_id", "node_name", "edge_id", "edge_pair", "dangling_endpoint",
    "missing_endpoint", "missing_node_id",
])
def test_invalid_graph_cannot_be_hidden_by_normalization(network, kind):
    actual = copy.deepcopy(network)
    aspects = _aspects(actual)
    if kind.startswith("node_"):
        node = copy.deepcopy(aspects["nodes"][0])
        if kind == "node_name":
            node["id"] = 2
        aspects["nodes"].append(node)
    elif kind.startswith("edge_"):
        edge = copy.deepcopy(aspects["edges"][0])
        if kind == "edge_pair":
            edge["id"] = 2
            edge["s"], edge["t"] = edge["t"], edge["s"]
        else:
            edge["v"]["interaction"] = "identity"
        aspects["edges"].append(edge)
    elif kind == "dangling_endpoint":
        aspects["edges"][0]["t"] = 99
    elif kind == "missing_endpoint":
        del aspects["edges"][0]["t"]
    else:
        del aspects["nodes"][0]["id"]
    # Check both sides: an invalid reference is not a valid goldstandard.
    assert _compare(actual, network)["status"] == "FAIL"
    assert _compare(network, actual)["status"] == "FAIL"


@pytest.mark.parametrize("change", ["count", "missing_count", "missing_edge"])
def test_changed_or_missing_contact_data_fails(network, change):
    actual = copy.deepcopy(network)
    edges = _aspects(actual)["edges"]
    if change == "count":
        edges[0]["v"]["all_atoms_count"] += 1
    elif change == "missing_count":
        del edges[0]["v"]["all_atoms_count"]
    else:
        edges.clear()
    assert _compare(actual, network)["status"] == "FAIL"


def test_export_ids_order_and_source_file_provenance_do_not_change_science(network):
    actual = copy.deepcopy(network)
    aspects = _aspects(actual)
    for node in aspects["nodes"]:
        node["id"] += 20
        node["v"]["source_file"] = "pdb:pdb_00001abc"
        node["v"]["source_files"] = "store-generation"
    aspects["nodes"].reverse()
    edge = aspects["edges"][0]
    edge.update(id=37, s=21, t=20)
    assert _compare(actual[::-1], network)["status"] == "PASS"


def test_layout_only_change_remains_a_warning(network):
    actual = copy.deepcopy(network)
    _aspects(actual)["nodes"][0]["x"] += 1.0
    result = _compare(actual, network)
    assert result["status"] == "WARN"
    assert result["failures"] == []


def test_changed_node_border_opacity_mapping_fails(network):
    mapping = {
        "type": "DISCRETE",
        "definition": {
            "attribute": "linked_identity_border_transparency",
            "type": "integer",
            "map": [{"v": 245, "vp": 245 / 255}],
        },
    }
    network.append({"visualProperties": [{"nodeMapping": {"NODE_BORDER_OPACITY": mapping}}]})
    actual = copy.deepcopy(network)
    # Mutate only the expected mapping, leaving the copied graph unchanged.
    mapping["definition"]["map"][0]["vp"] = 0.5
    result = _compare(actual, network)
    assert result["status"] == "FAIL"
    assert result["style_differences"][0]["path"].endswith("NODE_BORDER_OPACITY.values.245")


def test_comparison_cli_writes_failure_report_for_invalid_graph(network, tmp_path):
    expected = tmp_path / "expected"
    actual = tmp_path / "actual"
    expected.mkdir()
    actual.mkdir()
    (expected / "network.cx2").write_text(json.dumps(network))
    invalid = copy.deepcopy(network)
    _aspects(invalid)["nodes"].append(copy.deepcopy(_aspects(invalid)["nodes"][0]))
    (actual / "network.cx2").write_text(json.dumps(invalid))
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "compare", "--actual", str(actual),
         "--expected", str(expected), "--out", str(tmp_path / "report.md"),
         "--json-out", str(tmp_path / "report.json")],
        capture_output=True, text=True, timeout=10,
    )
    assert result.returncode == 1, result.stderr
    assert "Traceback" not in result.stderr
    report = json.loads((tmp_path / "report.json").read_text())
    assert report["status"] == "FAIL"
    assert report["files"][0]["comparison"]["failures"]


@pytest.mark.parametrize(("left", "right"), [
    ("file", "file"), ("missing", "missing"), ("empty", "empty"),
    ("file", "valid"), ("valid", "file"),
    ("missing", "valid"), ("valid", "missing"),
    ("empty", "valid"), ("valid", "empty"),
    ("non_cx2", "non_cx2"), ("cx2_directory", "cx2_directory"),
])
def test_comparison_rejects_invalid_roots_in_api_and_cli(network, tmp_path, left, right):
    paths = []
    for side, kind in [("actual", left), ("expected", right)]:
        path = tmp_path / side
        if kind == "file":
            path.write_text(json.dumps(network))
        elif kind != "missing":
            path.mkdir()
            if kind == "valid":
                (path / "network.cx2").write_text(json.dumps(network))
            elif kind == "non_cx2":
                (path / "notes.txt").write_text("not a network")
            elif kind == "cx2_directory":
                (path / "not-a-file.cx2").mkdir()
        paths.append(path)
    with pytest.raises(ValueError, match="directory|CX2 files"):
        comparison.compare_directories(*paths, overlap_threshold=20.)
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "compare", "--actual", str(paths[0]),
         "--expected", str(paths[1]), "--out", str(tmp_path / "report.md"),
         "--json-out", str(tmp_path / "report.json")],
        capture_output=True, text=True, timeout=10,
    )
    assert result.returncode == 2
    assert "error:" in result.stderr and "Traceback" not in result.stderr
    assert not (tmp_path / "report.md").exists()
    assert not (tmp_path / "report.json").exists()


def test_comparison_recurses_and_compares_real_empty_graph_files(network, tmp_path):
    actual, expected = tmp_path / "actual", tmp_path / "expected"
    for root in [actual, expected]:
        (root / "nested").mkdir(parents=True)
        (root / "nested/network.cx2").write_text(json.dumps(network))
        (root / "empty.cx2").write_text(json.dumps([{"nodes": []}, {"edges": []}]))
    report = comparison.compare_directories(actual, expected, 20.)
    assert report["status"] == "PASS"
    assert len(report["files"]) == 2
    (actual / "nested/network.cx2").rename(actual / "different.cx2")
    report = comparison.compare_directories(actual, expected, 20.)
    assert report["status"] == "FAIL"
    assert len(report["files"]) == 1
    assert report["missing_expected_files"] == [str(Path("nested") / "network.cx2")]


def test_goldstandard_wrapper_cannot_report_success_for_empty_comparison(tmp_path):
    actual, expected = tmp_path / "actual", tmp_path / "expected"
    actual.mkdir()
    expected.mkdir()
    result = subprocess.run(
        [sys.executable, str(SCRIPT.with_name("run_goldstandard_check.py")),
         "--actual", str(actual), "--expected", str(expected), "--report-dir", str(tmp_path / "reports")],
        capture_output=True, text=True, timeout=10,
    )
    assert result.returncode != 0
    assert "Goldstandard status: PASS" not in result.stdout


@pytest.mark.parametrize("invalid", [{}, None, [{"nodes": []}], [{"nodes": {}}, {"edges": []}]])
def test_missing_aspects_are_not_valid_empty_graphs(invalid):
    empty = [{"nodes": []}, {"edges": []}]
    assert _compare(invalid, empty)["status"] == "FAIL"
    assert _compare(empty, invalid)["status"] == "FAIL"


@pytest.mark.parametrize("invalid", [True, 1.0, "1", -1])
@pytest.mark.parametrize("field", ["all_atoms_count", "ca_count", "ca_neighbors", "nn_count", "count"])
def test_contact_count_type_must_be_a_nonnegative_integer(network, invalid, field):
    _aspects(network)["edges"][0]["v"][field] = 1
    other = copy.deepcopy(network)
    _aspects(other)["edges"][0]["v"][field] = invalid
    assert _compare(other, network)["status"] == "FAIL"


def test_overlaps_keep_only_25_examples_and_total():
    graph = [{"nodes": [{"id": n, "v": {"name": str(n)}, "x": 1.0, "y": 2.0} for n in range(20)]}, {"edges": []}]
    result = comparison.compute_layout_metrics(comparison.extract_canonical_network(graph))
    assert result["possible_node_overlap_count"] == 190
    assert len(result["possible_node_overlaps"]) == 25


def test_wrapper_reports_scientific_failure_with_relative_report_dir(network, tmp_path):
    actual, expected = tmp_path / "actual", tmp_path / "expected"
    for folder in (actual, expected):
        folder.mkdir()
        (folder / "test.cx2").write_text(json.dumps(network))
    _aspects(network)["edges"][0]["v"]["all_atoms_count"] += 1
    (actual / "test.cx2").write_text(json.dumps(network))
    result = subprocess.run(
        [sys.executable, str(SCRIPT.with_name("run_goldstandard_check.py")),
         "--actual", str(actual), "--expected", str(expected), "--report-dir", "reports"],
        cwd=tmp_path, capture_output=True, text=True, timeout=10,
    )
    assert result.returncode == 1 and "Goldstandard status: FAIL" in result.stdout
    assert "Traceback" not in result.stderr and list((tmp_path / "reports").glob("*.json"))


def test_separate_attributes_for_zero_ids_are_compared(network):
    other = copy.deepcopy(network)
    other.append({"edgeAttributes": [{"po": 0, "n": "all_atoms_count", "v": 5}]})
    assert _compare(other, network)["status"] == "FAIL"
    other[-1] = {"nodeAttributes": [{"po": 0, "n": "uniprot_id", "v": "Q99999"}]}
    assert _compare(other, network)["status"] == "FAIL"


@pytest.mark.integration
@pytest.mark.parametrize("linked", [False, True])
def test_wrapper_uses_its_own_headless_run(tmp_path, integration_config, data_files, make_symlink, linked):
    inputs = tmp_path / "inputs"
    inputs.mkdir()
    (inputs / "1bna.cif").write_bytes(data_files["1bna.cif"].read_bytes())
    if linked:
        link = tmp_path / "link"
        make_symlink(link, inputs, target_is_directory=True)
        inputs = link
    env = {k: v for k, v in os.environ.items() if not k.startswith("PDB2NET_")}
    env["PDB2NET_CONFIG_DIR"] = str(tmp_path)
    config = tmp_path / "config.base.json"
    config.write_text(json.dumps(dict(integration_config, input_folder_path=str(inputs),
                                      blast_cache_path=str(tmp_path / "cache.sqlite3"))))
    outputs = tmp_path / "outputs"
    other = outputs / "unrelated"
    other.mkdir(parents=True)
    (other / "other.cx2").write_text(json.dumps([{"nodes": []}, {"edges": []}]))
    result = subprocess.run(
        [sys.executable, str(SCRIPT.with_name("run_goldstandard_check.py")),
         "--expected", str(other), "--output-root", str(outputs), "--report-dir", str(tmp_path / "reports")],
        env=env, capture_output=True, text=True, timeout=60,
    )
    if linked:
        assert result.returncode and "SYMLINK_INPUT_NOT_ALLOWED" in result.stderr + result.stdout
        assert "Traceback" not in result.stderr
        assert list(outputs.rglob("*.cx2")) == [other / "other.cx2"]
        return
    assert result.returncode == 1 and "Goldstandard status: FAIL" in result.stdout, result.stderr
    summary, = outputs.glob("goldstandard-*/*/run_summary.json")
    assert f"Actual: {summary.parent}" in result.stdout
    assert list(summary.parent.rglob("*.cx2"))


@pytest.mark.parametrize("name", ["", "child"])
def test_wrapper_does_not_create_outputs_inside_expected(tmp_path, name):
    result = subprocess.run(
        [sys.executable, str(SCRIPT.with_name("run_goldstandard_check.py")),
         "--expected", str(tmp_path), "--output-root", str(tmp_path / name)],
        capture_output=True, text=True, timeout=10,
    )
    assert result.returncode != 0 and "outside the goldstandard" in result.stderr
    assert not list(tmp_path.iterdir())
