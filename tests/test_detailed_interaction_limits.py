import csv
from pathlib import Path
from types import SimpleNamespace

import pandas as pd
import pytest

from pdb2net import detailed_results_exporter
from pdb2net.detailed_results_exporter import (
    DetailedInteractionBudget,
    export_detailed_interactions,
)
from pdb2net.input_contract import InputValidationError
from reference_oracle import CONTACT_CSV_COLUMNS


def _structure(pdb_id: str, *, atoms_a: int = 1) -> dict:
    return {
        "pdb_id": pdb_id,
        "atom_data": [
            {
                "chain_id": "A",
                "unique_chain_id": f"{pdb_id}:A",
                "uniprot_id": "PAAAAA",
                "residues": [
                    {
                        "residue_name": "ALA",
                        "residue_number": 1,
                        "atoms": [
                            {
                                "atom_name": f"C{index}",
                                "coordinates": [float(index), 0.0, 0.0],
                            }
                            for index in range(atoms_a)
                        ],
                    }
                ],
            },
            {
                "chain_id": "B",
                "unique_chain_id": f"{pdb_id}:B",
                "uniprot_id": "PBBBBB",
                "residues": [
                    {
                        "residue_name": "GLY",
                        "residue_number": 2,
                        "atoms": [
                            {"atom_name": "CA", "coordinates": [0.5, 0.0, 0.0]}
                        ],
                    }
                ],
            },
        ],
    }


def _interactions(pdb_id: str) -> list[dict]:
    return [
        {
            "chain_a": f"{pdb_id}:A",
            "chain_b": f"{pdb_id}:B",
            "interaction_type": "Protein-Protein",
        }
    ]


@pytest.mark.parametrize("limit", [1, 2])
def test_shared_pair_counts_once_per_assembly_before_writing(tmp_path, limit, monkeypatch):
    structure = _structure("PAIR")
    structure["variants"] = [{"id": key, "label": "PAIR_" + key} for key in ("1", "2")]
    for chain in structure["atom_data"]:
        chain["_memberships"] = {"1", "2"}
    edges = [dict(_interactions("PAIR")[0], all_atoms_count=1)]
    budget = DetailedInteractionBudget(max_rows=limit, skipped=[])
    if limit == 1:
        monkeypatch.setattr(detailed_results_exporter, "iter_contact_rows",
                            lambda *a, **k: pytest.fail("contact enumeration started before preflight"))
    export_detailed_interactions(structure, edges, str(tmp_path), budget=budget)
    assert len(list(tmp_path.glob("*.csv"))) == budget.rows == (0 if limit == 1 else 2)
    assert bool(budget.skipped) == (limit == 1)


@pytest.mark.parametrize("policy", ["first", "all", "ALL", " all "])
def test_csv_chain_labels_preserve_model_identity(tmp_path, monkeypatch, policy) -> None:
    from pdb2net.config_loader import config

    monkeypatch.setitem(config, "structure_model_policy", policy)
    include_models = policy.strip().lower() == "all"
    model_indices = (1, 2) if include_models else (1,)
    chains, interactions = [], []
    for model in model_indices:
        structure = _structure("TST1")
        ids = []
        for chain in structure["atom_data"]:
            chain["model_index"] = model
            if include_models:
                chain["unique_chain_id"] = f"TST1:model{model}:{chain['chain_id']}"
            ids.append(chain["unique_chain_id"])
            chains.append(chain)
        interactions.append({"chain_a": ids[0], "chain_b": ids[1],
                             "model_index": model, "interaction_type": "Protein-Protein"})
    export_detailed_interactions({"pdb_id": "TST1", "atom_data": chains}, interactions, str(tmp_path))
    frame = pd.read_csv(tmp_path / "TST1_detailed_interactions.csv")
    assert tuple(frame.columns) == CONTACT_CSV_COLUMNS
    assert len(frame) == len(model_indices)
    expected = [(f"TST1:model{i}:A", f"TST1:model{i}:B") for i in model_indices] if include_models else [("A", "B")]
    assert list(zip(frame["Chain_A"], frame["Chain_B"])) == expected


def test_detailed_export_streams_stable_csv_and_records_exact_budget(tmp_path: Path) -> None:
    budget = DetailedInteractionBudget(max_rows=2, max_bytes=10_000)

    returned = export_detailed_interactions(
        _structure("TST1"), _interactions("TST1"), str(tmp_path), budget=budget
    )

    output = tmp_path / "TST1_detailed_interactions.csv"
    frame = pd.read_csv(output)
    assert returned is budget
    assert tuple(frame.columns) == CONTACT_CSV_COLUMNS
    assert len(frame) == budget.rows == 1
    assert budget.bytes == output.stat().st_size
    assert not list(tmp_path.glob(".*.tmp"))


def test_contact_csv_escapes_each_text_cell_and_counts_exact_utf8_bytes(tmp_path, monkeypatch):
    from pdb2net.config_loader import config

    monkeypatch.setitem(config, "structure_model_policy", "first")
    structure = _structure("-TST")
    left, right = structure["atom_data"]
    left.update(chain_id="\tA", uniprot_id="\ufeff　＝A")
    right.update(chain_id=" B", uniprot_id="'B")
    edges = _interactions("-TST")
    edges[0]["interaction_type"] = "@test"
    contact = ["-TST:A", "-TST:B", "-1", r"[\]:", r"-1[\]::U[Z]\X", "\rA",
               "12", "é", "12é:GLY", '\nB,"C"\r\nD', 1.25]
    expected = (
        ",".join(CONTACT_CSV_COLUMNS) + "\n"
        + "'-TST,'\tA," + r"'-1[\[\\\]:]:U[Z]\X" + ",\"'\rA\", B,12[é]:GLY,"
        "\"'\nB,\"\"C\"\"\r\nD\",1.25,'\ufeff　＝A,''B,'@test\n"
    ).encode("utf-8")
    budget = DetailedInteractionBudget(max_bytes=len(expected))
    export_detailed_interactions(structure, edges, str(tmp_path), budget=budget, contact_rows=[contact])
    path, = tmp_path.glob("*.csv")
    assert path.read_bytes() == expected
    assert (budget.rows, budget.bytes) == (1, len(expected))
    with path.open(encoding="utf-8", newline="") as stream:
        row, = csv.DictReader(stream)
    assert (row["Atom_A"].removeprefix("'"), row["Atom_B"].removeprefix("'")) == (contact[5], contact[9])

    too_small = DetailedInteractionBudget(max_bytes=len(expected) - 1)
    with pytest.raises(InputValidationError, match="DETAILED_INTERACTION_BYTE_LIMIT_EXCEEDED"):
        export_detailed_interactions(structure, edges, str(tmp_path / "short"),
                                     budget=too_small, contact_rows=[contact])
    assert not any((tmp_path / "short").iterdir())


def test_row_limit_fails_before_publication_and_is_cumulative(tmp_path: Path) -> None:
    budget = DetailedInteractionBudget(max_rows=1, max_bytes=10_000)
    export_detailed_interactions(
        _structure("ONE1"), _interactions("ONE1"), str(tmp_path), budget=budget
    )

    with pytest.raises(InputValidationError) as error:
        export_detailed_interactions(
            _structure("TWO2"), _interactions("TWO2"), str(tmp_path), budget=budget
        )

    assert error.value.code == "DETAILED_INTERACTION_ROW_LIMIT_EXCEEDED"
    assert (tmp_path / "ONE1_detailed_interactions.csv").is_file()
    assert not (tmp_path / "TWO2_detailed_interactions.csv").exists()
    assert not list(tmp_path.glob(".*.tmp"))


def test_row_limit_is_checked_before_large_neighbour_list_is_exported(tmp_path: Path) -> None:
    budget = DetailedInteractionBudget(max_rows=1, max_bytes=10_000)

    with pytest.raises(InputValidationError) as error:
        export_detailed_interactions(
            _structure("MANY", atoms_a=2),
            _interactions("MANY"),
            str(tmp_path),
            budget=budget,
        )

    assert error.value.code == "DETAILED_INTERACTION_ROW_LIMIT_EXCEEDED"
    assert budget.rows == 0
    assert not (tmp_path / "MANY_detailed_interactions.csv").exists()


def test_byte_limit_includes_header_and_removes_temporary_file(tmp_path: Path) -> None:
    budget = DetailedInteractionBudget(max_rows=10, max_bytes=1)

    with pytest.raises(InputValidationError) as error:
        export_detailed_interactions(
            _structure("BYTE"), _interactions("BYTE"), str(tmp_path), budget=budget
        )

    assert error.value.code == "DETAILED_INTERACTION_BYTE_LIMIT_EXCEEDED"
    assert not any(tmp_path.iterdir())


def test_free_space_reserve_is_checked_before_buffer_flush(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(
        detailed_results_exporter.shutil,
        "disk_usage",
        lambda _path: SimpleNamespace(free=100),
    )
    budget = DetailedInteractionBudget(
        max_rows=10,
        max_bytes=10_000,
        min_free_bytes=100,
    )

    with pytest.raises(InputValidationError) as error:
        export_detailed_interactions(
            _structure("DISK"), _interactions("DISK"), str(tmp_path), budget=budget
        )

    assert error.value.code == "DETAILED_INTERACTION_STORAGE_RESERVE_LOW"
    assert not (tmp_path / "DISK_detailed_interactions.csv").exists()
    assert not list(tmp_path.glob(".*.tmp"))
