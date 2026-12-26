from pathlib import Path
import json
import os
import subprocess
import sys

import pandas as pd
import pytest

from pdb2net import cytoscape, layout_engine
from pdb2net.outputs import _cx2_counts


@pytest.mark.parametrize("keep,closed", [(None, []), (2, [100, 101])])
def test_live_limit_is_per_run_and_single_network_transfers_weights(monkeypatch, tmp_path, keep, closed):
    from unittest.mock import Mock, call

    live = Mock()
    live.get_network_list.return_value = [f"foreign {n}" for n in range(60)]
    live.get_visual_style_names.return_value = []
    live.create_network_from_data_frames.side_effect = [100, 101, 102, 103, 104]
    monkeypatch.setattr(cytoscape, "_get_py4cytoscape", lambda: live)
    monkeypatch.setitem(cytoscape.config, "open_in_cytoscape", True)
    monkeypatch.setitem(cytoscape.config, "keep_last_n_networks", keep)
    for batch in (range(4), [4]):
        with cytoscape.live_network_run():
            for i in batch:
                cytoscape.create_cytoscape_network(
                    [{"chain_a": "A", "chain_b": "B", "all_atoms_count": 17}],
                    f"Protein_Network_{i}", str(tmp_path),
                )
    live.get_network_list.assert_not_called()
    assert live.delete_network.call_args_list == [call(suid) for suid in closed]
    assert live.load_table_data.call_count == 5
    for i, transfer in enumerate(live.load_table_data.call_args_list):
        assert transfer.kwargs["network"] == 100 + i
        data = json.loads((tmp_path / f"Protein_Network_{i}.cx2").read_text())
        edges = next(block["edges"] for block in data if "edges" in block)
        assert transfer.args[0]["all_atoms_count"].tolist() == [edges[0]["v"]["all_atoms_count"]] == [17]


@pytest.mark.parametrize("value", [-1, 0, True, "2", 1.5])
def test_invalid_live_limit_is_rejected(tmp_path, value):
    from pdb2net.config_loader import ConfigError, load_config

    path = tmp_path / "settings.json"
    path.write_text(json.dumps({"keep_last_n_networks": value}))
    with pytest.raises(ConfigError, match="keep_last_n_networks"):
        load_config(explicit_file=path)


@pytest.mark.parametrize("live_fallback", [False, True])
def test_identity_zero_is_exported_but_zero_contact_is_not(monkeypatch, tmp_path, live_fallback):
    monkeypatch.setitem(cytoscape.config, "open_in_cytoscape", live_fallback)
    monkeypatch.setitem(cytoscape.config, "layout_mode", "python_fast")
    live_edges = []
    if live_fallback:
        class UnavailableLive:
            @staticmethod
            def get_network_list():
                return []

            @staticmethod
            def create_network_from_data_frames(**kwargs):
                # Identity survives the common preparation for live export too.
                live_edges.append(kwargs["edges"].copy())
                raise RuntimeError("unavailable live instance")
        monkeypatch.setattr(cytoscape, "_get_py4cytoscape", lambda: UnavailableLive)
    cytoscape.create_cytoscape_network(
        [{"chain_a": "A", "chain_b": "B", "all_atoms_count": 12, "interaction_type": "Protein-Protein"},
         {"chain_a": "A", "chain_b": "C", "all_atoms_count": 0, "interaction_type": "identity"},
         {"chain_a": "B", "chain_b": "C", "all_atoms_count": 0, "interaction_type": "Protein-Protein"}],
        "Combined_Network_identity", str(tmp_path),
        nodes_data=[{"id": n, "name": n, "uniprot_id": up, "color_group": "Protein"}
                    for n, up in [("A", "P12345"), ("B", "Q99999"), ("C", "P12345")]],
    )
    path = tmp_path / "Combined_Network_identity.cx2"
    assert _cx2_counts(path) == (3, 2)
    aspects = {key: value for block in json.loads(path.read_text()) for key, value in block.items()}
    labels = {n["id"]: n["v"]["name"] for n in aspects["nodes"]}
    assert {(labels[e["s"]], labels[e["t"]], e["v"]["interaction"], e["v"]["all_atoms_count"])
            for e in aspects["edges"]} == {("A", "B", "Protein-Protein", 12), ("A", "C", "identity", 0)}
    style = aspects["visualProperties"][0]
    assert style["default"]["node"]["NODE_BORDER_OPACITY"] == 110 / 255
    assert "NODE_BORDER_TRANSPARENCY" not in style["default"]["node"]
    assert "NODE_BORDER_TRANSPARENCY" not in style["nodeMapping"]
    assert style["nodeMapping"]["NODE_BORDER_OPACITY"] == {
        "type": "DISCRETE",
        "definition": {
            "attribute": "linked_identity_border_transparency",
            "type": "integer",
            "map": [{"v": 110, "vp": 110 / 255}, {"v": 245, "vp": 245 / 255}],
        },
    }
    assert [n["v"]["linked_identity_border_transparency"] for n in aspects["nodes"]] == [245, 110, 245]
    if live_fallback:
        assert len(live_edges) == 1 and len(live_edges[0]) == 2


def test_identity_zero_preserves_original_python_fast_layout():
    nodes = pd.DataFrame([{"id": n} for n in "ABCD"])
    old = pd.DataFrame([
        {"source": "A", "target": "B", "interaction": "Protein-Protein", "all_atoms_count": 12},
        {"source": "A", "target": "C", "interaction": "reference_weight", "all_atoms_count": 1000},
        {"source": "C", "target": "D", "interaction": "Protein-Protein", "all_atoms_count": 4},
    ])
    new = old.copy()
    new.loc[1, ["interaction", "all_atoms_count"]] = ["identity", 0]
    # The ordinary weighted path is an independent reference for the old 1000
    # input; the former algorithm did not distinguish identity by edge type.
    expected = layout_engine.calculate_python_fast_layout(nodes, old, "Combined_Network_layout")
    assert layout_engine.calculate_python_fast_layout(nodes, new, "Combined_Network_layout") == expected


def test_combined_layout_is_stable_across_hash_seeds():
    # A small component can be iterated in set order by a NetworkX subgraph view.
    script = """
import json
import pandas as pd
from pdb2net.layout_engine import calculate_python_fast_layout
nodes = pd.DataFrame({"id": ["P12340", "P12341", "P12342", "P12343", "P12344"]})
edges = pd.DataFrame({"source": ["P12340", "P12341", "P12343"],
                      "target": ["P12341", "P12342", "P12344"]})
print(json.dumps(calculate_python_fast_layout(nodes, edges, "Combined_Protein_Network_test")))
"""
    layouts = [
        json.loads(subprocess.check_output(
            [sys.executable, "-c", script], env={**os.environ, "PYTHONHASHSEED": seed},
            text=True, timeout=30,
        ))
        for seed in ("1", "2")
    ]
    assert layouts[0] == layouts[1]


def test_headless_export_does_not_import_or_require_live_cytoscape(monkeypatch, tmp_path: Path) -> None:
    def fail_if_called():
        raise AssertionError("py4cytoscape should not be requested in headless mode")

    monkeypatch.setattr(cytoscape, "_get_py4cytoscape", fail_if_called)
    monkeypatch.setitem(cytoscape.config, "open_in_cytoscape", False)
    monkeypatch.setitem(cytoscape.config, "layout_mode", "python_fast")

    cytoscape.create_cytoscape_network(
        [
            {
                "chain_a": "TST1:A",
                "chain_b": "TST1:B",
                "all_atoms_count": 2,
                "interaction_type": "Protein-Protein",
            }
        ],
        "Headless_Test_Network",
        str(tmp_path),
        nodes_data=[
            {"id": "TST1:A", "name": "TST1:A", "tooltip": "A", "color_group": "Protein"},
            {"id": "TST1:B", "name": "TST1:B", "tooltip": "B", "color_group": "Protein"},
        ],
    )

    assert (tmp_path / "Headless_Test_Network.cx2").exists()


def test_live_cytoscape_is_only_requested_when_enabled(monkeypatch, tmp_path: Path) -> None:
    calls = {"requested": False}

    class FakeP4C:
        @staticmethod
        def get_network_list():
            return []

        @staticmethod
        def create_network_from_data_frames(nodes, edges, title, collection):
            return 1

        @staticmethod
        def get_visual_style_names():
            return []

        @staticmethod
        def create_visual_style(style_name, mappings, defaults):
            return None

        @staticmethod
        def set_visual_style(style_name):
            return None

    def fake_get_py4cytoscape():
        calls["requested"] = True
        return FakeP4C

    monkeypatch.setattr(cytoscape, "_get_py4cytoscape", fake_get_py4cytoscape)
    monkeypatch.setitem(cytoscape.config, "open_in_cytoscape", True)
    monkeypatch.setitem(cytoscape.config, "keep_last_n_networks", 46)
    monkeypatch.setitem(cytoscape.config, "layout_mode", "python_fast")

    nodes_df = pd.DataFrame([{"id": "A", "name": "A", "tooltip": "A", "color_group": "Protein"}])
    assert not nodes_df.empty

    cytoscape.create_cytoscape_network([], "Live_Test_Network", str(tmp_path), nodes_data=nodes_df.to_dict("records"))

    assert calls["requested"]
    assert (tmp_path / "Live_Test_Network.cx2").exists()


def test_headless_export_failure_propagates(monkeypatch, tmp_path: Path) -> None:
    monkeypatch.setitem(cytoscape.config, "open_in_cytoscape", False)
    monkeypatch.setattr(
        cytoscape,
        "export_cx2_headless",
        lambda *_args, **_kwargs: (_ for _ in ()).throw(OSError("disk full")),
    )

    with pytest.raises(OSError, match="disk full"):
        cytoscape.create_cytoscape_network(
            [],
            "Broken_Export",
            str(tmp_path),
            nodes_data=[{"id": "A", "name": "A", "color_group": "Protein"}],
        )


@pytest.mark.parametrize(
    "layout_mode", [None, "prefuse_headless", "cytoscape_live", "", "unknown"]
)
def test_removed_or_unknown_layout_mode_does_not_silently_fallback(
    layout_mode: str | None,
) -> None:
    nodes = pd.DataFrame([{"id": "A"}])

    with pytest.raises(ValueError, match="Unsupported layout_mode"):
        layout_engine.calculate_positions(
            nodes,
            pd.DataFrame(),
            "Invalid_Layout",
            layout_mode,
        )


def test_live_creation_failure_still_writes_portable_cx2(monkeypatch, tmp_path: Path) -> None:
    class BrokenLiveCytoscape:
        @staticmethod
        def get_network_list():
            return []

        @staticmethod
        def create_network_from_data_frames(**_kwargs):
            raise RuntimeError("live Cytoscape unavailable")

    monkeypatch.setitem(cytoscape.config, "open_in_cytoscape", True)
    monkeypatch.setitem(cytoscape.config, "keep_last_n_networks", 46)
    monkeypatch.setattr(cytoscape, "_get_py4cytoscape", lambda: BrokenLiveCytoscape)

    cytoscape.create_cytoscape_network(
        [],
        "Live_Fallback",
        str(tmp_path),
        nodes_data=[{"id": "A", "name": "A", "color_group": "Protein"}],
    )

    assert (tmp_path / "Live_Fallback.cx2").is_file()
