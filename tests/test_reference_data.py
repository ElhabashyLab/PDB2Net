from pathlib import Path
import json
import os
import subprocess
import sys

from pdb2net.reference_data import (
    load_pdb_fasta_headers,
    load_sifts_mapping,
    load_sifts_segments,
)


def test_pdb_header_lookup_does_not_retain_reference_sequences(tmp_path: Path) -> None:
    fasta = tmp_path / "pdb_seqres.txt"
    fasta.write_text(
        ">1abc_A mol:protein length:6 Example protein\n"
        "AAAAAA\n"
        ">2xyz_B mol:na length:4 Example DNA\n"
        "ATGC\n"
        ">3def_C mol:protein length:3 Unrequested protein\n"
        "GGG\n",
        encoding="utf-8",
    )
    load_pdb_fasta_headers.cache_clear()

    headers = load_pdb_fasta_headers(str(fasta), ("1ABC", "2xyz"))

    assert headers == {
        "1abc_A": {
            "info": "mol:protein length:6 Example protein",
        },
        "2xyz_B": {
            "info": "mol:na length:4 Example DNA",
        },
    }


def test_real_1ao7_chimera_segments_are_retained_and_compatibility_mapping_is_ambiguous(
    tmp_path: Path,
) -> None:
    """Chain D reflects the two accessions in the official PDBe-SIFTS record."""
    mapping = tmp_path / "uniprot_segments_observed.tsv"
    mapping.write_text(
        "# PDB\tCHAIN\tSP_PRIMARY\tRES_BEG\tRES_END\tPDB_BEG\tPDB_END\tSP_BEG\tSP_END\n"
        "1ao7\tD\tA0A075B6T6\t1\t92\t1\t92\t23\t112\n"
        "1ao7\tD\tP01848\t118\t210\t118\t210\t1\t93\n",
        encoding="utf-8",
    )
    load_sifts_segments.cache_clear()
    load_sifts_mapping.cache_clear()

    segments = load_sifts_segments(str(mapping))
    compatibility = load_sifts_mapping(str(mapping))

    assert [segment["accession"] for segment in segments["1ao7_D"]] == [
        "A0A075B6T6",
        "P01848",
    ]
    assert "1ao7_D" not in compatibility


def test_repeated_external_sifts_segments_for_one_accession_remain_unique(
    tmp_path: Path,
) -> None:
    mapping = tmp_path / "uniprot_segments_observed.tsv"
    mapping.write_text(
        "# PDB\tCHAIN\tSP_PRIMARY\tRES_BEG\tRES_END\tPDB_BEG\tPDB_END\tSP_BEG\tSP_END\n"
        "8aly\tE\tQ9H2K2\t4\t71\t4\t71\t867\t934\n"
        "8aly\tE\tq9h2k2\t99\t270\t99\t270\t962\t1133\n",
        encoding="utf-8",
    )
    load_sifts_segments.cache_clear()
    load_sifts_mapping.cache_clear()

    assert len(load_sifts_segments(str(mapping))["8aly_E"]) == 2
    assert load_sifts_mapping(str(mapping))["8aly_E"] == "Q9H2K2"


def test_new_process_uses_its_reference_generation_and_search_cache_namespace(tmp_path):
    """The supported lifecycle, with real annotation and no sequence searches."""
    repo = Path(__file__).resolve().parents[1]
    configs = []
    for number, accession, name in [(1, "P12345", "First name"), (2, "Q99999", "Second name")]:
        generation = tmp_path / f"generation-{number}"
        generation.mkdir()
        (generation / "sifts.tsv").write_text(f"1abc\tA\t{accession}\n")
        (generation / "uniprot.fasta").write_text(f">sp|{accession}|EXAMPLE {name}\nAAA\n")
        (generation / "seqres.fasta").write_text(">1abc_A mol:protein length:3 Example\nAAA\n")
        cfg = json.loads((repo / "pdb2net/configs/config.base.json").read_text())
        cfg.update(sifts_tsv_path=str(generation / "sifts.tsv"),
                   pdb_fasta_path=str(generation / "seqres.fasta"),
                   uniprot_fasta_path=str(generation / "uniprot.fasta"),
                   blast_db_path=str(generation), blast_cache_path=str(tmp_path / "search.sqlite3"),
                   reference_manifest_id=f"generation-{number}")
        config_file = generation / "config.json"
        config_file.write_text(json.dumps(cfg))
        configs.append(config_file)
    code = '''
import json, sys
from pathlib import Path
from pdb2net import config_loader, uniprot_matcher as search
from pdb2net.unknown_molecule_uniprot import process_molecule_info
from pdb2net.structure_facts import profile_id
config_loader.activate_config(json.loads(Path(sys.argv[1]).read_text()))
search._CACHE_ENABLED = True
annotations = []
for _ in range(2):
    data = [{"pdb_id":"1ABC", "file_path":"1abc.pdb", "atom_data":[
        {"chain_id":"A", "unique_chain_id":"1ABC:A", "uniprot_id":None,
         "residues":[{"residue_name":"ALA", "is_polymer":True}]}]}]
    process_molecule_info(data)
    chain = data[0]["atom_data"][0]
    annotations.append([chain["uniprot_id"], chain["molecule_name"]])
cached = search._cache_get("generation-probe") is not None
search._cache_put("generation-probe", search._no_hit_outcome())
print(json.dumps({"annotations":annotations, "cached":cached, "profile":profile_id()}))
'''
    env = {k: v for k, v in os.environ.items() if not k.startswith("PDB2NET_")}
    observed = []
    for config_file in [configs[0], configs[0], configs[1]]:
        result = subprocess.run([sys.executable, "-c", code, str(config_file)], cwd=repo,
                                env=env, capture_output=True, text=True, check=True, timeout=15)
        observed.append(json.loads(result.stdout))
    assert observed[0]["annotations"] == observed[1]["annotations"] == [["P12345", "First name"]] * 2
    assert observed[2]["annotations"] == [["Q99999", "Second name"]] * 2
    assert [result["cached"] for result in observed] == [False, True, False]
    assert observed[0]["profile"] == observed[1]["profile"] == observed[2]["profile"]


def test_sifts_subset_matches_all_segments_with_aliases_and_overlaps(tmp_path):
    source = tmp_path / "sifts.tsv"
    source.write_text(
        "# PDB\tCHAIN\tSP_PRIMARY\tcustom\n"
        " 1aBc \tAb\tP12345\t\"first\nsecond\"\n"
        "1ABC\tAb\tP12345\tthird\n"
        "pdb_00001ABC\tAb\tQ99999\tother alias\n"
        "2xyz\tb\tP12345-2\tone\n"
        "2xyz\tb\tQ99999\ttwo\n"
        "2xyz\tB\tQ99999\tcase sensitive\n",
        encoding="utf-8",
    )
    path = str(source)
    full = load_sifts_segments(path)
    for ids in (("2XYZ",), ("1abc", "PDB_00001abc"), (), ("missing",)):
        expected = {k: v for k, v in full.items() if k.rsplit("_", 1)[0] in {i.lower() for i in ids}}
        assert load_sifts_segments(path, ids) == expected
        assert load_sifts_mapping(path, ids) == {k: v for k, v in load_sifts_mapping(path).items() if k in expected}
    assert full["1abc_Ab"][0]["custom"] == "first\nsecond"


def test_repeated_annotation_changes_id_selection_without_stale_chains(tmp_path, monkeypatch):
    from pdb2net import unknown_molecule_uniprot as annotation

    source = tmp_path / "sifts.tsv"
    source.write_text("1abc\tA\tP12345\npdb_00001abc\tA\tQ99999\n2xyz\tA\tQ99999\n")
    names = tmp_path / "names.fa"
    names.write_text(">sp|Q99999|TEST Other name\nAAAA\n")
    monkeypatch.setitem(annotation.config, "sifts_tsv_path", str(source))
    monkeypatch.setitem(annotation.config, "uniprot_fasta_path", str(names))
    for key in ("_sifts_loaded_path", "_uniprot_loaded_path", "uniprot_dict",
                "pdb_to_sifts_segments", "pdb_to_uniprot"):
        monkeypatch.setattr(annotation, key, getattr(annotation, key))
    for pdb_id, expected in [("1ABC", None), ("2XYZ", "Q99999"), ("1ABC", None)]:
        chain = {"chain_id": "A", "uniprot_id": None}
        data = {"pdb_id": pdb_id, "structure_identity": {"canonical_id": "pdb_0000" + pdb_id},
                "atom_data": [chain]}
        annotation.process_molecule_info([data], pdb_fasta_headers={})
        assert chain["uniprot_id"] == expected
        if expected is None:
            assert chain["external_sifts_status"] == "ambiguous_external_mapping"
        else:
            assert chain["molecule_name"] == "Other name"
    annotation.load_sifts_mapping(str(source))
    assert len(annotation.pdb_to_sifts_segments) == 3


def test_name_reader_preserves_fasta_title_conventions(tmp_path):
    import pytest
    from Bio import SeqIO
    from pdb2net.reference_data import load_uniprot_names

    source = tmp_path / "uniprot.fasta"
    source.write_text(">sp|P12345|ONE First protein\nAA\nAA\n>Q99999 isoform α\nGG\n"
                      ">sp|P12345|TWO Second  name   \nG\n>id_only\nT\n>tr|Q99999-1|X\tNote Name\nT\n")
    expected = {}
    for record in SeqIO.parse(source, "fasta"):
        parts = record.id.split("|")
        expected[parts[1] if len(parts) > 1 else record.id] = record.description.split(" ", 1)[-1]
    assert load_uniprot_names(str(source)) == expected
    invalid = tmp_path / "invalid.fasta"
    invalid.write_text("comment before first record\n>test\nA\n")
    with pytest.raises(ValueError):
        load_uniprot_names(str(invalid))


def test_repeated_batches_preserve_headers_and_out_of_order_records(tmp_path):
    fasta = tmp_path / "pdb.fa"
    fasta.write_bytes(b">1ABC_A first\r\nAAAA\r\n>2xyz_B other\r\n"
                      b"G\r\n>1abc_A replacement\r\nACGT\r\n>pdb_00001ABC_a alias\r\nQ")
    sifts = tmp_path / "sifts.tsv"
    sifts.write_bytes(b"# PDB\tCHAIN\tSP_PRIMARY\tfirst\r\n1ABC\tA\tP12345\t1\r\n"
                      b"2xyz\tB\tQ99999\t2\r\nPDB\tCHAIN\tSP_PRIMARY\tsecond\r\n"
                      b"1abc\tA\tQ99999\t3\r\npdb_00001ABC\ta\tP12345-2\t4")
    for lookup, path in [(load_pdb_fasta_headers, str(fasta)), (load_sifts_segments, str(sifts))]:
        assert lookup(path, ("2xyz",))
        result = lookup(path, ("1ABC", "pdb_00001ABC"))
        assert set(result) == {"1abc_A", "pdb_00001abc_a"}
        assert result == {k: v for k, v in lookup(path).items() if k != "2xyz_B"}
        assert not lookup(path, ("absent",))
    assert result["1abc_A"][0]["first"] == "1"
    assert result["1abc_A"][1]["second"] == "3"


def test_repeated_lookup_preserves_universal_newlines_and_quoted_tsv(tmp_path):
    fasta = tmp_path / "pdb.fa"
    fasta.write_bytes(b">1abc_A first\rA\r>2xyz_B second\rG\r")
    mapping = tmp_path / "mapping.tsv"
    mapping.write_text('1abc\tA\tP12345\t1\n"2xyz"\t"B"\tQ99999\t"first\nsecond"\n')
    assert load_pdb_fasta_headers(str(fasta), ("1abc",))
    assert load_sifts_segments(str(mapping), ("1abc",))
    assert load_pdb_fasta_headers(str(fasta), ("2xyz",)) == {"2xyz_B": {"info": "second"}}
    assert load_sifts_segments(str(mapping), ("2xyz",))["2xyz_B"][0]["res_beg"] == "first\nsecond"


def test_invalid_utf8_cannot_turn_into_a_chain_or_accession(tmp_path):
    import pytest
    from pdb2net.reference_data import load_pdb_fasta

    fasta = tmp_path / "input.fa"
    fasta.write_bytes(b">1abc_A first\nACD\n\xff>2xyz_B second\nGG\n")
    sifts = tmp_path / "mapping.tsv"
    sifts.write_bytes(b"1abc\tA\tP12345\n2xyz\tB\tQ99\xff999\n")
    with pytest.raises(UnicodeDecodeError):
        load_pdb_fasta(str(fasta))
    for reader, source in ((load_pdb_fasta_headers, fasta), (load_sifts_segments, sifts)):
        for selection in (("1abc",), ("2xyz",), None):
            with pytest.raises(UnicodeDecodeError):
                reader(str(source), selection)


def test_uniprot_name_keys_only_fold_complete_accessions(tmp_path):
    from pdb2net.reference_data import load_uniprot_names

    source = tmp_path / "names.fasta"
    source.write_text(">sp|p12345-2|ONE Alpha\nAA\n>a0a1b2c3d4 Beta\nGA\n>other_p12345 Other\nCA\n")
    assert load_uniprot_names(str(source)) == {
        "P12345-2": "Alpha", "A0A1B2C3D4": "Beta", "other_p12345": "Other",
    }


def test_name_selection_matches_full_lookup_across_batches(tmp_path):
    from pdb2net.reference_data import load_uniprot_names

    source = tmp_path / "names.fa"
    source.write_bytes(b">sp|Q99999|X Other\r\nAA\r\n>p12345 First\r\nG\r\n"
                       b">P12345-2 Isoform\r\nA\r\n>sp|P12345|LAST Last name\r\nG")
    path = str(source)
    assert load_uniprot_names(path, ("q99999",)) == {"Q99999": "Other"}
    assert load_uniprot_names(path, ("p12345", "P12345-2")) == {
        "P12345": "Last name", "P12345-2": "Isoform",
    }
    assert load_uniprot_names(path, ("not-present",)) == {}
    assert load_uniprot_names(path) == {
        "P12345": "Last name", "P12345-2": "Isoform", "Q99999": "Other",
    }


def test_index_candidates_are_checked_against_exact_keys(tmp_path, monkeypatch):
    from pdb2net import reference_data

    # Even if the lookup buckets coincide, preserve exact IDs and file order.
    monkeypatch.setattr(reference_data, "hash", lambda key: 13, raising=False)
    for reader, contents, first, second, expected in [
        (load_sifts_segments, "1abc\tA\tP12345\n2abc\ta\tQ99999\n", "1abc", "2abc", "2abc_a"),
        (load_pdb_fasta_headers, ">1abc_A First\nA\n>2abc_a Second\nT\n", "1abc", "2abc", "2abc_a"),
        (reference_data.load_uniprot_names, ">P12345 First\nA\n>Q99999 Second\nG\n", "P12345", "Q99999", "Q99999"),
    ]:
        path = tmp_path / reader.__name__
        path.write_text(contents)
        assert reader(str(path), (first,))
        assert set(reader(str(path), (second,))) == {expected}
        assert not reader(str(path), ("no_match",))


def test_accession_hints_and_embedded_isoforms_include_parent_name(tmp_path, monkeypatch):
    from pdb2net import unknown_molecule_uniprot as annotation
    from pdb2net.uniprot_matcher import _lookup_direct_uniprot_name

    source = tmp_path / "sifts"
    source.write_text("2abc\tA\tQ99999\n")
    names = tmp_path / "names"
    names.write_text(">P12345 Parent name\nAA\n>Q99999 Unrelated\nTT\n")
    monkeypatch.setitem(annotation.config, "sifts_tsv_path", str(source))
    monkeypatch.setitem(annotation.config, "uniprot_fasta_path", str(names))
    monkeypatch.setitem(annotation.config["network_annotations"], "use_embedded_sifts", True)
    for key in ("_sifts_loaded_path", "_uniprot_loaded_path", "uniprot_dict",
                "pdb_to_sifts_segments", "pdb_to_uniprot"):
        monkeypatch.setattr(annotation, key, getattr(annotation, key))
    predicted = {"pdb_id": "AF-P12345-F1-model_v4", "atom_data": [{"chain_id": "A"}]}
    annotation.process_molecule_info([predicted], pdb_fasta_headers={})
    assert annotation.uniprot_dict == {"P12345": "Parent name"}
    assert _lookup_direct_uniprot_name("P12345") == "Parent name"
    chain = {"chain_id": "A", "uniprot_id": "P12345-2", "embedded_uniprot_status": "unique_best_mapping"}
    annotation.process_molecule_info([{"pdb_id": "1abc", "atom_data": [chain]}], pdb_fasta_headers={})
    assert chain["molecule_name"] == "Parent name"
    from pdb2net.reference_data import load_uniprot_names

    full = load_uniprot_names(str(names))
    annotation.load_uniprot_fasta(str(names))
    assert annotation.uniprot_dict is full
    assert annotation.uniprot_dict["Q99999"] == "Unrelated"


def test_invalid_uniprot_sequence_fails_on_every_attempt(tmp_path):
    import pytest
    from pdb2net.reference_data import load_uniprot_names

    source = tmp_path / "invalid.fa"
    source.write_bytes(b">P12345 Name\nA\xffT\n")
    for selection in (("P12345",), ("Q99999",), None):
        with pytest.raises(UnicodeDecodeError):
            load_uniprot_names(str(source), selection)
