import csv
import json
import math
from pathlib import Path, PureWindowsPath

import networkx as nx
import pandas as pd
import pytest

from pdb2net.cytoscape import generate_nodes_from_atom_data
from pdb2net.cx2_export import export_cx2_headless
from pdb2net.detailed_results_exporter import export_detailed_interactions
from pdb2net.artifact_names import (
    MAX_ARTIFACT_STEM_BYTES,
    PORTABLE_ARTIFACT_STEM_SEMANTICS_ID,
    portable_artifact_stem,
)
from pdb2net.input_contract import InputValidationError
from pdb2net.outputs import _cx2_counts
from pdb2net.visual_style import get_network_visual_profile
from reference_oracle import CONTACT_CSV_COLUMNS


def _aspect_map(cx: list[dict]) -> dict[str, list]:
    aspects: dict[str, list] = {}
    for block in cx:
        if not isinstance(block, dict):
            continue
        for key, value in block.items():
            if key in {"CXVersion", "hasFragments"}:
                continue
            aspects[key] = value if isinstance(value, list) else [value]
    return aspects


def test_detailed_interactions_csv_columns_are_stable(tmp_path: Path) -> None:
    structure_data = {
        "pdb_id": "TST1",
        "atom_data": [
            {
                "chain_id": "A",
                "unique_chain_id": "TST1:A",
                "uniprot_id": "PAAAAA",
                "residues": [
                    {
                        "residue_name": "ALA",
                        "residue_number": 1,
                        "atoms": [{"atom_name": "CA", "coordinates": [0.0, 0.0, 0.0]}],
                    }
                ],
            },
            {
                "chain_id": "B",
                "unique_chain_id": "TST1:B",
                "uniprot_id": "PBBBBB",
                "residues": [
                    {
                        "residue_name": "GLY",
                        "residue_number": 2,
                        "atoms": [{"atom_name": "CA", "coordinates": [1.0, 0.0, 0.0]}],
                    }
                ],
            },
        ],
    }
    interactions = [
        {
            "chain_a": "TST1:A",
            "chain_b": "TST1:B",
            "all_atoms_count": 1,
            "interaction_type": "Protein-Protein",
        }
    ]

    export_detailed_interactions(structure_data, interactions, str(tmp_path))

    out_file = tmp_path / "TST1_detailed_interactions.csv"
    with out_file.open(encoding="utf-8", newline="") as stream:
        assert list(csv.reader(stream)) == [
            list(CONTACT_CSV_COLUMNS),
            ["TST1", "A", "1:ALA", "CA", "B", "2:GLY", "CA", "1.0", "PAAAAA", "PBBBBB", "Protein-Protein"],
        ]


def test_network_csv_text_escapes_are_reversible_and_specific_to_csv(tmp_path):
    protected = [
        "+A", "'+A", "''", "\tA", "\rA", "\nA", " =1", "-2", "@A", "＝A", "　＋A", "\u0085－A",
        "\ufeff\u00a0\u2007\u2028\u2029\u202f\u205f\u1680＠A",
    ]
    plain = ["", "A", " A", " 'A", 'A,"B"', "B\r\nC", "A+B"]
    names = protected + plain
    nodes = pd.DataFrame([{"id": f"{i:02d}", "name": name, "score": -2} for i, name in enumerate(names)])
    edges = pd.DataFrame([{"source": "00", "target": "01", "+A": "'+A", "'+A": "+A"}])
    export_cx2_headless("Text", str(tmp_path), nodes, edges, {}, {"00": {"x": -2.5}},
                        formats=["csv", "cx2", "graphml"])
    with (tmp_path / "Text_nodes.csv").open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    encoded = [row["name"] for row in rows]
    assert encoded == ["'" + name for name in protected] + plain
    assert [value.removeprefix("'") for value in encoded] == names
    assert (rows[0]["x"], rows[0]["score"]) == ("-2.5", "-2")
    with (tmp_path / "Text_edges.csv").open(encoding="utf-8", newline="") as stream:
        edge, = csv.DictReader(stream)
    assert (edge["'+A"], edge["''+A"]) == ("''+A", "'+A")
    aspects = _aspect_map(json.loads((tmp_path / "Text.cx2").read_text(encoding="utf-8")))
    assert [n["v"]["name"] for n in aspects["nodes"]] == names
    graph = nx.read_graphml(tmp_path / "Text.graphml")
    assert [graph.nodes[f"n{i}"].get("name", "") for i in range(len(names))] == names


def test_headless_cx2_uses_only_native_inline_attributes_and_layout(tmp_path: Path) -> None:
    nodes_df = pd.DataFrame(
        [
            {
                "id": "A",
                "name": "A",
                "tooltip": "node A",
                "color_group": "Protein",
                "pdb_count": "",
                "source_chains": "",
                "node_kind": "",
            },
            {
                "id": "B",
                "name": "B",
                "tooltip": "node B",
                "color_group": "Protein",
                "pdb_count": 2,
                "source_chains": "PDB1:B, PDB2:B",
                "node_kind": "protein",
            },
        ]
    )
    edges_df = pd.DataFrame(
        [
            {
                "source": "A",
                "target": "B",
                "interaction": "Protein-Protein",
                "all_atoms_count": 3,
            }
        ]
    )
    positions = {"A": {"x": 1.0, "y": 2.0}, "B": {"x": 3.0, "y": 4.0}}

    export_cx2_headless(
        "Mini_Network",
        str(tmp_path),
        nodes_df,
        edges_df,
        {"Protein": "#1f77b4"},
        positions,
    )

    cx = json.loads((tmp_path / "Mini_Network.cx2").read_text(encoding="utf-8"))
    aspects = _aspect_map(cx)
    assert cx[0] == {"CXVersion": "2.0", "hasFragments": False}
    assert [list(block) for block in cx[1:]] == [
        ["metaData"], ["attributeDeclarations"], ["networkAttributes"], ["nodes"],
        ["edges"], ["visualProperties"], ["status"],
    ]
    assert {"cartesianLayout", "edgeAttributes", "nodeAttributes"}.isdisjoint(aspects)
    assert list(aspects["attributeDeclarations"][0]) == ["networkAttributes", "nodes", "edges"]
    style = aspects["visualProperties"][0]
    assert style["default"]["node"]["NODE_BORDER_OPACITY"] == 1.0
    assert "NODE_BORDER_TRANSPARENCY" not in style["default"]["node"]

    assert len(aspects["nodes"]) == 2
    assert len(aspects["edges"]) == 1
    assert [node["id"] for node in aspects["nodes"]] == [0, 1]
    assert aspects["nodes"][0]["v"]["name"] == "A"
    assert aspects["nodes"][0]["x"] == 1.0
    assert aspects["nodes"][0]["y"] == 2.0
    assert aspects["nodes"][1]["v"]["pdb_count"] == 2
    assert aspects["nodes"][1]["v"]["source_chains"] == "PDB1:B, PDB2:B"
    assert aspects["nodes"][1]["v"]["node_kind"] == "protein"
    assert aspects["edges"] == [
        {
            "id": 0,
            "s": 0,
            "t": 1,
            "v": {"interaction": "Protein-Protein", "all_atoms_count": 3},
        }
    ]
    metadata = {entry["name"]: entry["elementCount"] for entry in aspects["metaData"]}
    assert metadata["nodes"] == 2
    assert metadata["edges"] == 1
    assert cx[-1] == {"status": [{"error": "", "success": True}]}
    assert (tmp_path / "Mini_Network.cx2").name == portable_artifact_stem("Mini_Network") + ".cx2"
    assert {
        "semantics_id": PORTABLE_ARTIFACT_STEM_SEMANTICS_ID,
        "maximum_utf8_bytes": MAX_ARTIFACT_STEM_BYTES,
    } == {
        "semantics_id": "pdb2net-portable-artifact-stem-v1",
        "maximum_utf8_bytes": 180,
    }


@pytest.mark.parametrize(
    "title",
    [
        "Chain_Interaction_Network_TST1",
        "Chain_Interaction_Network_TST1_model2",
        "Protein_Network_TST1",
        "Combined_Network_U1_U2",
        "Combined_Protein_Network_U1_U2",
    ],
)
def test_real_cx2_titles_and_filenames_follow_declared_network_grammar(
    tmp_path: Path, title: str
) -> None:
    nodes = pd.DataFrame(
        [{"id": "A", "name": "A", "tooltip": "", "color_group": "Protein"}]
    )
    export_cx2_headless(
        title,
        str(tmp_path),
        nodes,
        pd.DataFrame(columns=["source", "target", "interaction", "all_atoms_count"]),
        {},
        {"A": {"x": 0.0, "y": 0.0}},
    )

    output = tmp_path / f"{portable_artifact_stem(title)}.cx2"
    aspects = _aspect_map(json.loads(output.read_text(encoding="utf-8")))
    assert aspects["networkAttributes"] == [{"name": title}]


def test_headless_cx2_is_deterministic_and_sorts_nodes_and_edges(tmp_path: Path) -> None:
    nodes = pd.DataFrame(
        [
            {"id": "B", "name": "B", "tooltip": "β", "color_group": "Protein"},
            {"id": "A", "name": "A", "tooltip": "α", "color_group": "Protein"},
        ]
    )
    edges = pd.DataFrame(
        [{"source": "B", "target": "A", "interaction": "interacts_with", "all_atoms_count": 1},
         {"source": "A", "target": "B", "interaction": "identity", "all_atoms_count": 0}]
    )
    positions = {"A": {"x": 0, "y": 1}, "B": {"x": 2, "y": 3}}
    first_dir = tmp_path / "first"
    second_dir = tmp_path / "second"
    export_cx2_headless("stable", str(first_dir), nodes, edges, {}, positions)
    first = (first_dir / "stable.cx2").read_bytes()

    export_cx2_headless(
        "stable",
        str(second_dir),
        nodes.iloc[::-1],
        edges.iloc[::-1],
        {},
        positions,
    )

    assert (second_dir / "stable.cx2").read_bytes() == first


def test_artifact_stems_are_portable_bounded_and_collision_resistant() -> None:
    assert portable_artifact_stem("Chain_Interaction_Network_1ABC") == "Chain_Interaction_Network_1ABC"
    first = portable_artifact_stem("local:name?" + "x" * 300)
    second = portable_artifact_stem("local|name?" + "x" * 300)

    assert len(first.encode("utf-8")) <= MAX_ARTIFACT_STEM_BYTES
    assert len(second.encode("utf-8")) <= MAX_ARTIFACT_STEM_BYTES
    assert first != second
    assert ":" not in first and "?" not in first


@pytest.mark.parametrize("name", [
    "CON.demo_detailed_interactions", "Aux.foo", "prn.bar", "LPT1.example",
    "com9.more.dots", "+NUL.demo", pytest.param("CON." + "x" * 300, id="truncated"),
])
def test_artifact_stems_avoid_windows_device_names_even_before_a_dot(tmp_path, name):
    stem = portable_artifact_stem(name)
    assert not PureWindowsPath(f"{stem}.csv").is_reserved()
    assert len(stem.encode("utf-8")) <= MAX_ARTIFACT_STEM_BYTES
    assert portable_artifact_stem(stem) == stem
    (tmp_path / f"{stem}.csv").touch()


@pytest.mark.parametrize("value", [-1, 256, 1.5, False])
def test_linked_border_opacity_requires_a_valid_byte(tmp_path, value):
    nodes = pd.DataFrame({"id": ["A"], "linked_identity_border_transparency": [value]})
    with pytest.raises(ValueError, match="border transparency"):
        export_cx2_headless("Combined_Network_test", str(tmp_path), nodes, pd.DataFrame(), {}, {})


@pytest.mark.parametrize("count,expected_type", [
    (2**31 - 1, "integer"), (2**31, "long"), (2**63 - 1, "long"),
])
def test_cx2_integer_declarations_cover_the_whole_column(tmp_path, count, expected_type):
    nodes = pd.DataFrame({"id": ["A", "B", "C"], "offset": [-2**63, -2**31, 1]})
    edges = pd.DataFrame({"source": ["A", "A"], "target": ["B", "C"], "all_atoms_count": [1, count]})
    export_cx2_headless("counts", str(tmp_path), nodes, edges, {}, {})
    path = tmp_path / "counts.cx2"
    aspects = _aspect_map(json.loads(path.read_text(encoding="utf-8")))
    declarations = aspects["attributeDeclarations"][0]
    assert declarations["nodes"]["offset"]["d"] == "long"
    assert declarations["edges"]["all_atoms_count"]["d"] == expected_type
    assert [edge["v"]["all_atoms_count"] for edge in aspects["edges"]] == [1, count]
    assert _cx2_counts(path) == (3, 2)


@pytest.mark.parametrize("value", [-2**63 - 1, 2**63])
def test_cx2_rejects_integers_outside_signed_long(tmp_path, value):
    nodes = pd.DataFrame({"id": ["A"], "offset": [value]})
    with pytest.raises(ValueError, match="64-bit"):
        export_cx2_headless("oversized", str(tmp_path), nodes, pd.DataFrame(), {}, {})
    assert not (tmp_path / "oversized.cx2").exists()


@pytest.mark.parametrize("field,value", [
    ("s", False), ("t", True), ("s", 0.0), ("t", 1.0), ("s", {}), ("t", []),
    ("integer", 2**31), ("integer", -2**31 - 1), ("long", 2**63), ("long", -2**63 - 1),
])
def test_cx2_validation_rejects_invalid_endpoints_and_integer_ranges(tmp_path, field, value):
    nodes = pd.DataFrame({"id": ["A", "B"]})
    edges = pd.DataFrame([{"source": "A", "target": "B", "all_atoms_count": 1}])
    export_cx2_headless("mutated", str(tmp_path), nodes, edges, {}, {})
    path = tmp_path / "mutated.cx2"
    document = json.loads(path.read_text(encoding="utf-8"))
    aspects = _aspect_map(document)
    edge = aspects["edges"][0]
    if field in {"s", "t"}:
        edge[field] = value
    else:
        aspects["attributeDeclarations"][0]["edges"]["all_atoms_count"]["d"] = field
        edge["v"]["all_atoms_count"] = value
    path.write_text(json.dumps(document), encoding="utf-8")
    with pytest.raises(InputValidationError) as exc:
        _cx2_counts(path)
    assert exc.value.code == "INVALID_CX2_ARTIFACT"


def test_headless_export_does_not_overwrite_an_existing_artifact(tmp_path: Path) -> None:
    nodes = pd.DataFrame([{"id": "A", "name": "A", "tooltip": "", "color_group": "Protein"}])
    edges = pd.DataFrame(columns=["source", "target", "interaction", "all_atoms_count"])
    positions = {"A": {"x": 0.0, "y": 0.0}}
    export_cx2_headless("stable", str(tmp_path), nodes, edges, {}, positions)

    with pytest.raises(FileExistsError):
        export_cx2_headless("stable", str(tmp_path), nodes, edges, {}, positions)


@pytest.mark.parametrize("bad_value", [math.nan, math.inf, -math.inf])
def test_headless_cx2_rejects_nonfinite_coordinates_and_attributes(
    tmp_path: Path, bad_value: float
) -> None:
    nodes = pd.DataFrame(
        [{"id": "A", "name": "A", "tooltip": "", "color_group": "Protein"}]
    )
    with pytest.raises(ValueError, match="finite"):
        export_cx2_headless(
            "bad-coordinate",
            str(tmp_path),
            nodes,
            pd.DataFrame(columns=["source", "target", "interaction", "all_atoms_count"]),
            {},
            {"A": {"x": bad_value, "y": 0.0}},
        )

    nodes["score"] = [bad_value]
    with pytest.raises(ValueError, match="finite"):
        export_cx2_headless(
            "bad-attribute",
            str(tmp_path),
            nodes,
            pd.DataFrame(columns=["source", "target", "interaction", "all_atoms_count"]),
            {},
            {"A": {"x": 0.0, "y": 0.0}},
        )


def test_headless_cx2_rejects_duplicate_nodes_and_edges(tmp_path: Path) -> None:
    duplicate_nodes = pd.DataFrame(
        [
            {"id": "A", "name": "A", "tooltip": "", "color_group": "Protein"},
            {"id": "A", "name": "A2", "tooltip": "", "color_group": "Protein"},
        ]
    )
    with pytest.raises(ValueError, match="node IDs"):
        export_cx2_headless("duplicate-nodes", str(tmp_path), duplicate_nodes, pd.DataFrame(), {}, {})

    nodes = pd.DataFrame(
        [
            {"id": "A", "name": "A", "tooltip": "", "color_group": "Protein"},
            {"id": "B", "name": "B", "tooltip": "", "color_group": "Protein"},
        ]
    )
    duplicate_edges = pd.DataFrame(
        [
            {"source": "A", "target": "B", "interaction": "x", "all_atoms_count": 1},
            {"source": "B", "target": "A", "interaction": "x", "all_atoms_count": 2},
        ]
    )
    with pytest.raises(ValueError, match="duplicate"):
        export_cx2_headless("duplicate-edges", str(tmp_path), nodes, duplicate_edges, {}, {})


def test_headless_cx2_omits_missing_optional_attributes_and_rejects_mixed_types(
    tmp_path: Path,
) -> None:
    nodes = pd.DataFrame(
        [
            {"id": "A", "name": "A", "tooltip": "", "color_group": "Protein", "score": 1},
            {"id": "B", "name": "B", "tooltip": "", "color_group": "Protein", "score": ""},
        ]
    )
    export_cx2_headless(
        "optional",
        str(tmp_path),
        nodes,
        pd.DataFrame(columns=["source", "target", "interaction", "all_atoms_count"]),
        {},
        {"A": {"x": 0.0, "y": 0.0}, "B": {"x": 1.0, "y": 1.0}},
    )
    aspects = _aspect_map(json.loads((tmp_path / "optional.cx2").read_text(encoding="utf-8")))
    assert aspects["nodes"][0]["v"]["score"] == 1
    assert "score" not in aspects["nodes"][1]["v"]

    nodes.loc[1, "score"] = "high"
    with pytest.raises(ValueError, match="incompatible scalar types"):
        export_cx2_headless(
            "mixed",
            str(tmp_path),
            nodes,
            pd.DataFrame(columns=["source", "target", "interaction", "all_atoms_count"]),
            {},
            {"A": {"x": 0.0, "y": 0.0}, "B": {"x": 1.0, "y": 1.0}},
        )


def test_component_combined_protein_titles_use_combined_protein_profile() -> None:
    profile = get_network_visual_profile("Combined_Protein_Network_P0DTC2_Q9BYF1")

    assert profile["is_combined_protein_network"] is True
    assert profile["is_combined_network"] is True


def test_chain_nodes_include_filterable_source_metadata() -> None:
    nodes = generate_nodes_from_atom_data(
        [
            {
                "unique_chain_id": "6M17:A",
                "chain_id": "A",
                "_parent_pdb_id": "6M17",
                "_parent_file_label": "6m17.cif",
                "molecule_type": "Protein",
                "molecule_name": "Spike protein",
                "uniprot_id": "P0DTC2",
                "residues": [{"residue_name": "ALA"}, {"residue_name": "DA"}],
            }
        ],
        pdb_id="6M17",
    )

    node = nodes[0]
    assert node["node_kind"] == "chain"
    assert node["pdb_id"] == "6M17"
    assert node["chain_id"] == "A"
    assert node["source_file"] == "6m17.cif"
    assert node["molecule_type"] == "Protein"
    assert node["uniprot_id"] == "P0DTC2"
    assert node["aa_len"] == 1
    assert node["nt_len"] == 1


def test_chain_nodes_include_blast_evidence_for_noncanonical_subjects() -> None:
    nodes = generate_nodes_from_atom_data(
        [
            {
                "unique_chain_id": "TST1:A",
                "chain_id": "A",
                "_parent_pdb_id": "TST1",
                "_parent_file_label": "model.cif",
                "molecule_type": "Protein",
                "molecule_name": "Example oxidase",
                "uniprot_id": None,
                "annotation_source": "blastp_swissprot",
                "matched_database": "Swiss-Prot",
                "matched_id": "UPI000012345678",
                "representative_accession": "UPI000012345678",
                "annotation_confidence": "high",
                "residues": [{"residue_name": "ALA"}],
            }
        ],
        pdb_id="TST1",
    )

    node = nodes[0]
    assert node["annotation_source"] == "blastp_swissprot"
    assert node["matched_database"] == "Swiss-Prot"
    assert node["matched_id"] == "UPI000012345678"
    assert node["representative_accession"] == "UPI000012345678"
    assert node["annotation_confidence"] == "high"
    assert "Annotation: blastp_swissprot / Swiss-Prot (high)" in node["tooltip"]
    assert "Matched ID: UPI000012345678" in node["tooltip"]
    assert "Representative accession: UPI000012345678" in node["tooltip"]
