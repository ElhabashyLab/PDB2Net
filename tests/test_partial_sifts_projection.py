"""A SIFTS segment can cover only part of a chain in the protein projection."""

import copy
import csv
import json

import gemmi
import pytest

from pdb2net import pipeline
from pdb2net.config_loader import activate_config, config
from pdb2net.network_annotations import apply_embedded_annotations
from pdb2net.structure_analysis import analyze_prepared, prepare_structure
from pdb2net.unknown_molecule_uniprot import process_molecule_info


@pytest.mark.integration
def test_1ao7_partial_mapping_preserves_whole_chain_contacts(tmp_path, data_files, integration_config):
    source = tmp_path / "inputs" / "1ao7.cif"
    source.parent.mkdir()
    source.write_bytes(data_files[source.name].read_bytes())
    cfg = dict(integration_config, output_path=str(tmp_path / "results"),
               structure_assembly_policy="1", export_detailed_interactions=True)
    previous = copy.deepcopy(config)
    try:
        activate_config(cfg)
        pipeline.run_pipeline(str(source.parent), web_output_dir=str(tmp_path / "raw"))
        rows = []
        facts = prepare_structure(source, contact_sink=rows.append)
        source.unlink()
        analyze_prepared([facts], cfg, contact_sources={"pdb_00001ao7": lambda: iter(rows)},
                         web_output_dir=str(tmp_path / "prepared"))
    finally:
        activate_config(previous)

    # In this fixture each author residue label uniquely identifies one polymer position.
    chain_e = gemmi.read_structure(str(data_files[source.name]))[0]["E"]
    positions = {f"{r.seqid.num}{r.seqid.icode.strip()}:{r.name}": r.label_seq for r in chain_e}
    for root in (tmp_path / "raw", tmp_path / "prepared"):
        summary = json.loads((root / "summary.json").read_text())
        messages = [w["message"] for w in summary["warnings"] if w["code"] == "PARTIAL_SIFTS_MAPPING"]
        assert len(messages) == 2  # B starts at position 2. D has two accessions and remains unassigned.
        assert any("1AO7:B" in m and "P61769" in m for m in messages)
        message, = [m for m in messages if "1AO7:E" in m]
        assert all(text in message for text in ("P01850", "117–245", "1–116", "whole-chain", "contact CSV"))
        assert len(summary["networks"]) == 2
        for path in summary["networks"]:
            graph = {k: v for block in json.loads((root / path).read_text()) for k, v in block.items()}
            nodes = {n["id"]: n["v"] for n in graph["nodes"]}
            target, = [n for n in nodes.values() if n.get("uniprot_id") == "P01850"]
            assert "Partial SIFTS mapping" in target["tooltip"] and "whole-chain" in target["tooltip"]
            weights = {tuple(sorted((nodes[e["s"]]["name"], nodes[e["t"]]["name"]))): e["v"]["all_atoms_count"]
                       for e in graph["edges"]}
            if target["node_kind"] == "chain":
                assert target["name"] == "1AO7:E" and target["annotation_confidence"] == "high"
                assert weights["1AO7:A", "1AO7:E"] == 105 and weights["1AO7:C", "1AO7:E"] == 119
                assert weights["1AO7:D", "1AO7:E"] == 404
                assert not next(n for n in nodes.values() if n["name"] == "1AO7:D").get("uniprot_id")
            else:
                assert weights["P01850", "P04439"] == 105 and weights["P01850", "P14079"] == 119
        with (root / summary["interactions"][0]).open(newline="") as stream:
            contacts = [r for r in csv.DictReader(stream) if r["Chain_A"] in {"A", "C"} and r["Chain_B"] == "E"]
        assert len(contacts) == 224
        assert {r["UniProt_B"] for r in contacts} == {"P01850"}
        assert {positions[r["Residue_B"]] for r in contacts} == {30, 94, 96, 97, 98, 99, 100, 101, 102}


@pytest.mark.parametrize("use_embedded", [True, False])
def test_only_selected_sequence_ranges_can_establish_a_gap(tmp_path, monkeypatch, use_embedded):
    sifts = tmp_path / "sifts.tsv"
    sifts.write_text(
        "PDB\tCHAIN\tSP_PRIMARY\tRES_BEG\tRES_END\tPDB_BEG\tPDB_END\n"
        "1abc\tA\tP12345\t1\t10\t90\t99\n"
        "1abc\tB\tP12345\t1\t8\n"
        "1abc\tC\tP12345\t1\t8\n"
        "1abc\tD\tP12345\t8\t10\n1abc\tD\tP12345\t1\t5\n"
        "1abc\tE\tP12345\t5\t10\n1abc\tE\tP12345\t1\t5\n"
        "1abc\tF\tP12345\t4\t?\n"
        "1abc\tG\tP12345\t1\t5\n1abc\tG\tQ99999\t6\t10\n"
    )
    names = tmp_path / "proteins.fasta"
    names.write_text(">sp|P12345|EXAMPLE Example\nAA\n")
    monkeypatch.setitem(config, "sifts_tsv_path", str(sifts))
    monkeypatch.setitem(config, "uniprot_fasta_path", str(names))
    monkeypatch.setitem(config, "network_annotations", {"use_embedded_sifts": use_embedded})
    headers = {f"1abc_{c}": {"info": "mol:protein length:10 Example"} for c in "ABDEFG"}
    chains = {c: {"chain_id": c, "aa_len": 10} for c in "ABCDEFG"}
    segments = [{"accession": "P12345", "best_mapping": best, "pdb_start": start,
                 "pdb_end": 10, "label_asym_id": "A"} for best, start in [(True, 4), (False, 1)]]
    apply_embedded_annotations([chains["A"]], {"by_chain": {"A": {"uniprot": segments}}},
                               use_embedded_sifts=use_embedded)
    process_molecule_info([{"pdb_id": "1ABC", "atom_data": list(chains.values())}], pdb_fasta_headers=headers)

    messages = {c: w["message"] for c, chain in chains.items() for w in chain.get("annotation_warnings", [])}
    assert set(messages) == ({"A", "B", "D"} if use_embedded else {"B", "D"})
    if use_embedded:
        assert "1–3" in messages["A"]
    assert "9–10" in messages["B"] and "6–7" in messages["D"]
    assert chains["G"]["uniprot_id"] is None
