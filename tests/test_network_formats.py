import csv
import json

import networkx as nx
import pytest

from pdb2net import cytoscape, pipeline
from pdb2net.config_loader import config, load_config
from pdb2net.input_contract import InputValidationError


@pytest.mark.parametrize("value", [[], "csv", None, ["CSV"], ["cx2", "cx2"], ["graphml", {}]])
def test_invalid_network_formats_rejected_early(monkeypatch, value):
    monkeypatch.setitem(config, "network_formats", value)
    with pytest.raises(InputValidationError, match="network_formats"):
        pipeline._validate_analysis_config()


def test_web_networks_require_cx2(monkeypatch):
    monkeypatch.setitem(config, "network_formats", ["csv"])
    monkeypatch.setitem(config, "reference_manifest_id", "test")
    monkeypatch.setitem(config, "networks", dict.fromkeys(pipeline.NETWORK_OUTPUT_FIELDS, True))
    with pytest.raises(InputValidationError, match="cx2"):
        pipeline._validate_web_reference_manifest("web")
    monkeypatch.setitem(config, "networks", dict.fromkeys(pipeline.NETWORK_OUTPUT_FIELDS, False))
    pipeline._validate_web_reference_manifest("web")


def table(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


@pytest.mark.parametrize("formats", [["cx2"], ["csv"], ["graphml"], ["csv", "graphml"]])
def test_format_selection_from_file(monkeypatch, tmp_path, formats):
    cfg = tmp_path / "settings.json"
    cfg.write_text(json.dumps({"network_formats": formats}))
    monkeypatch.setitem(config, "network_formats", load_config(explicit_file=cfg)["network_formats"])
    monkeypatch.setitem(config, "open_in_cytoscape", False)
    cytoscape.create_cytoscape_network([], "Example", str(tmp_path), nodes_data=[
        {"id": "B", "name": 'β&<"\r\n', "flag": True},
        {"id": "A", "name": " =1+1", "flag": False},
    ])
    assert (tmp_path / "Example.cx2").exists() == ("cx2" in formats)
    assert (tmp_path / "Example.graphml").exists() == ("graphml" in formats)
    assert (tmp_path / "Example_nodes.csv").exists() == ("csv" in formats)
    assert (tmp_path / "Example_edges.csv").exists() == ("csv" in formats)
    if "csv" in formats:
        rows = table(tmp_path / "Example_nodes.csv")
        assert [(r["id"], r["name"]) for r in rows] == [("0", "' =1+1"), ("1", 'β&<"\r\n')]
        assert (tmp_path / "Example_edges.csv").read_text().splitlines() == [
            "id,source,target,interaction,all_atoms_count"
        ]
    if "graphml" in formats:
        graph = nx.read_graphml(tmp_path / "Example.graphml")
        assert not graph.is_directed() and len(graph.edges) == 0
        assert graph.nodes["n0"]["name"] == " =1+1"
        assert graph.nodes["n1"]["name"] == 'β&<"\r\n'
        assert graph.nodes["n0"]["flag"] is False
        assert isinstance(graph.nodes["n1"]["x"], float)


@pytest.mark.parametrize("axis", ["x", "y"])
def test_custom_attributes_cannot_replace_layout(monkeypatch, tmp_path, axis):
    monkeypatch.setitem(config, "open_in_cytoscape", False)
    monkeypatch.setitem(config, "network_formats", ["csv", "graphml"])
    with pytest.raises(ValueError, match="layout coordinates"):
        cytoscape.create_cytoscape_network([], "Test", str(tmp_path), nodes_data=[{"id": "A", axis: "custom"}])
    assert not list(tmp_path.iterdir())


def test_live_fallback_exports_zero_weight_identity(monkeypatch, tmp_path):
    class Live:
        def get_network_list(self):
            return []

        def create_network_from_data_frames(self, **kwargs):
            raise RuntimeError("unavailable")

    monkeypatch.setattr(cytoscape, "_get_py4cytoscape", Live)
    monkeypatch.setitem(config, "network_formats", ["csv", "graphml"])
    monkeypatch.setitem(config, "open_in_cytoscape", True)
    cytoscape.create_cytoscape_network(
        [{"chain_a": "B", "chain_b": "A", "interaction_type": "identity", "all_atoms_count": 0}],
        "Combined_Network_test", str(tmp_path),
        nodes_data=[{"id": "B", "name": "same"}, {"id": "A", "name": "same"}],
    )
    assert not list(tmp_path.glob("*.cx2"))
    assert table(next(tmp_path.glob("*_edges.csv"))) == [
        {"id": "0", "source": "1", "target": "0", "interaction": "identity", "all_atoms_count": "0"}
    ]
    edge = nx.read_graphml(next(tmp_path.glob("*.graphml"))).edges["n0", "n1"]
    assert edge["all_atoms_count"] == 0 and edge["interaction"] == "identity"
