"""Original occupancy and altloc metadata must survive structure parsing."""

import gzip
import math

import gemmi
import pytest

from pdb2net import data_processor, file_parser, pipeline
from pdb2net.contact_atoms import ContactView, contact_views
from pdb2net.distances import extract_coordinates
from pdb2net.input_contract import InputValidationError
from pdb2net.structure_analysis import prepare_structure


def pdb_atom(serial, chain="A", number="   1", name="CA", alt=" ", occupancy="  1.00", residue="ALA", x=0):
    return (f"ATOM  {serial:5d} {name:^4s}{alt}{residue:3s}{chain:>2s}{number}    "
            f"{x:8.3f}{0.:8.3f}{0.:8.3f}{occupancy} 20.00           C  \n")


def cif_atoms(rows, *, occupancy_column=True):
    fields = ["group_PDB", "id", "type_symbol", "label_atom_id", "label_alt_id", "label_comp_id",
              "label_asym_id", "label_entity_id", "label_seq_id", "pdbx_PDB_ins_code",
              "Cartn_x", "Cartn_y", "Cartn_z", "occupancy", "auth_seq_id", "auth_comp_id",
              "auth_asym_id", "auth_atom_id", "pdbx_PDB_model_num"]
    lines = ["data_1abc\nloop_\n"]
    lines.extend(f"_atom_site.{field}\n" for field in fields if field != "occupancy" or occupancy_column)
    for index, (chain, number, atom, alt, occupancy, x) in enumerate(rows, 1):
        values = ["ATOM", f"atom{index}", "C", atom, alt, "ALA", chain, "1", str(number), "?",
                  str(x), "0", "0", occupancy, str(number), "ALA", chain, atom, "1"]
        if not occupancy_column:
            values.pop(13)
        lines.append(" ".join(values) + "\n")
    return "".join(lines)


def raw_metadata(source):
    parsed = file_parser.parse_structure_input(str(source))
    return data_processor.process_structure({**parsed, "file_path": str(source), "pdb_id": "1ABC"})


@pytest.mark.parametrize("start", [30, 38, 46])
@pytest.mark.parametrize("value", ["", "xyz", "4.000a", "+-4", "1_2", "0x03", "NaN", "-Inf", "1e-9999", "1(2)"])
def test_invalid_pdb_coordinate_cannot_become_a_contact(tmp_path, start, value):
    line = pdb_atom(2, chain="B", x=7.)
    source = tmp_path / "1abc.pdb"
    source.write_text(pdb_atom(1) + line[:start] + value.rjust(8) + line[start + 8:])
    with pytest.raises(InputValidationError, match="INVALID_ATOM_COORDINATES"):
        pipeline.process_single_file(str(source))
    with pytest.raises(InputValidationError, match="INVALID_ATOM_COORDINATES"):
        prepare_structure(source, contact_sink=lambda _: pytest.fail("No partial contacts"))


@pytest.mark.parametrize("extension", ["pdb", "cif"])
def test_real_zero_negative_and_exponent_coordinates_stay_valid(tmp_path, extension):
    source = tmp_path / f"1abc.{extension}.gz"
    if extension == "pdb":
        line = pdb_atom(2, chain="B")
        text = pdb_atom(1) + line[:30] + "    -3.0     +4.   0.000" + line[54:]
    else:
        text = cif_atoms([("A", 1, "CA", ".", "1", 0), ("B", 1, "CA", ".", "1", "-3.0(1)")])
        text = text.replace("-3.0(1) 0 0", "-3.0(1) 40(1)e-1 0")
    source.write_bytes(gzip.compress(text.replace("\n", "\r\n").encode("utf-8-sig")))
    rows = []
    facts = prepare_structure(source, contact_sink=rows.append)
    assert len(rows) == 1 and rows[0][-1] == 5.
    assert facts["pairs"][0]["all_atoms_count"] == 1


@pytest.mark.parametrize("record", ["ATOM  ", "atom  ", "AtOm  "])
def test_short_crlf_record_does_not_hide_invalid_coordinate(tmp_path, record):
    source = tmp_path / "1abc.ent"
    line = pdb_atom(2, chain="B")
    source.write_bytes((pdb_atom(1) + record + line[6:30] + "     xyz" + line[38:53] + "\r\n").encode())
    with pytest.raises(InputValidationError, match="INVALID_ATOM_COORDINATES"):
        prepare_structure(source)


def test_excluded_duplicate_cannot_taint_a_valid_position(tmp_path):
    path = tmp_path / "1abc.pdb"
    second = pdb_atom(2, chain="B", x=5.)
    unused = pdb_atom(3, chain="B", x=7., occupancy="  0.00").replace("   7.000", "     xyz")
    path.write_text(pdb_atom(1) + second + unused)
    rows = []
    prepare_structure(path, contact_sink=rows.append)
    assert [row[-1] for row in rows] == [5.]


@pytest.mark.parametrize("extension", ["pdb", "cif"])
def test_bad_coordinates_in_unselected_model_or_zero_occupancy_are_irrelevant(tmp_path, monkeypatch, extension):
    source = tmp_path / f"1abc.{extension}"
    if extension == "pdb":
        bad = pdb_atom(2, number="   2", x=7.).replace("   7.000", "     xyz")
        text = ("MODEL        7\n" + pdb_atom(1) + bad.replace("  1.00 20.00", "  0.00 20.00")
                + "ENDMDL\nMODEL       42\n" + pdb_atom(1) + bad + "ENDMDL\n")
    else:
        text = cif_atoms([("A", 1, "CA", ".", "1", 0), ("A", 2, "CA", ".", "0", "?"),
                          ("A", 1, "CA", ".", "1", 0), ("A", 2, "CA", ".", "1", "?")])
        text = "\n".join(line[:-1] + "42" if line.startswith(("ATOM atom3 ", "ATOM atom4 ")) else line
                         for line in text.splitlines()) + "\n"
    source.write_text(text)
    monkeypatch.setitem(pipeline.config, "structure_model_policy", "first")
    assert len(prepare_structure(source)["chains"]) == 1
    for model in ("2", "all"):
        monkeypatch.setitem(pipeline.config, "structure_model_policy", model)
        with pytest.raises(InputValidationError, match="INVALID_ATOM_COORDINATES"):
            pipeline.process_single_file(str(source))


@pytest.mark.parametrize("element,residue", [("H", "ALA"), ("D", "ALA"), ("O", "HOH"), ("C", "LIG")])
def test_excluded_pdb_atoms_do_not_disqualify_valid_coordinates(tmp_path, element, residue):
    source = tmp_path / "1abc.pdb"
    other = pdb_atom(3, number="   3", name=element, residue=residue, x=7.)
    if residue != "ALA":
        other = "TER\nHETATM" + other[6:]
    source.write_text(pdb_atom(1) + pdb_atom(2, chain="B", x=4.)
                      + other.replace("   7.000", "     xyz").replace("           C  ", f"          {element:>2}  "))
    rows = []
    prepare_structure(source, contact_sink=rows.append)
    assert [row[-1] for row in rows] == [4.]


def test_modified_polymer_uses_every_eligible_alternative_coordinate(tmp_path):
    source = tmp_path / "1abc.pdb"
    text = (pdb_atom(1) + pdb_atom(2, number="   2", residue="MSE", alt="A", x=3.)
            + pdb_atom(3, number="   2", residue="MSE", alt="B", x=4.)
            + pdb_atom(4, number="   3", x=7.))
    source.write_text(text.replace("ATOM      2", "HETATM    2").replace("ATOM      3", "HETATM    3")
                      .replace("   4.000", "   4bad "))
    with pytest.raises(InputValidationError, match="INVALID_ATOM_COORDINATES"):
        prepare_structure(source)


@pytest.mark.parametrize("extension", ["pdb", "cif"])
def test_missing_zero_and_positive_occupancy_are_distinct(tmp_path, extension):
    rows = [("A", 1, "CA", "A", "?", 0), ("A", 1, "CA", "B", "0.00", 1),
            ("A", 2, "CA", ".", "0.20", 2)]
    text = cif_atoms(rows) if extension == "cif" else "".join([
        pdb_atom(1, alt="A", occupancy="      "),
        pdb_atom(2, alt="B", occupancy="  0.00", x=1),
        pdb_atom(3, number="   2", occupancy="  0.20", x=2),
    ])
    source = tmp_path / f"1abc.{extension}"
    source.write_text(text)
    structure = pipeline.process_single_file(str(source))
    atoms = [a for c in structure["atom_data"] for r in c["residues"] for a in r["atoms"]]
    assert [a["altloc"] for a in atoms] == ["A", "B", ""]
    assert atoms[0]["occupancy"] is None
    assert atoms[1]["occupancy"] == 0
    assert atoms[2]["occupancy"] == pytest.approx(0.2)
    assert [a["coordinates"] for a in atoms] == [[0., 0., 0.], [1., 0., 0.], [2., 0., 0.]]


def test_absent_cif_occupancy_column_is_unknown(tmp_path):
    source = tmp_path / "1abc.cif"
    source.write_text(cif_atoms([("A", 1, "CA", ".", "1", 0)], occupancy_column=False))
    parsed = pipeline.process_single_file(str(source))
    assert parsed["atom_data"][0]["residues"][0]["atoms"][0]["occupancy"] is None


def test_occupancy_follows_identity_when_chain_parts_merge(tmp_path, monkeypatch):
    monkeypatch.setitem(pipeline.config, "structure_model_policy", "all")
    source = tmp_path / "1abc.pdb"
    source.write_text("MODEL        7\n" + pdb_atom(1, occupancy="      ")
                      + pdb_atom(2, chain="B", occupancy="  0.00")
                      + pdb_atom(3, number="   2", occupancy="  0.50")
                      + "ENDMDL\nMODEL       11\n" + pdb_atom(1, occupancy="  1.00") + "ENDMDL\n")
    parsed = raw_metadata(source)
    observed = {(c["model_index"], c["chain_id"], r["residue_number"]): a["occupancy"]
                for c in parsed["atom_data"] for r in c["residues"] for a in r["atoms"]}
    assert observed == {(1, "A", 1): None, (1, "A", 2): 0.5, (1, "B", 1): 0., (2, "A", 1): 1.}


def test_hybrid36_residue_and_two_character_chain_keep_unknown_occupancy(tmp_path):
    source = tmp_path / "1abc.pdb"
    source.write_text(pdb_atom(1, chain="XY", number="A000", occupancy="      "))
    parsed = pipeline.process_single_file(str(source))
    chain = parsed["atom_data"][0]
    assert chain["chain_id"] == "XY"
    assert chain["residues"][0]["residue_number"] == 10000
    assert chain["residues"][0]["atoms"][0]["occupancy"] is None


def test_invalid_occupancy_is_not_misread_as_zero_or_unknown(tmp_path):
    source = tmp_path / "1abc.pdb"
    source.write_text(pdb_atom(1, occupancy="   xyz"))
    parsed = raw_metadata(source)
    assert math.isnan(parsed["atom_data"][0]["residues"][0]["atoms"][0]["occupancy"])
    with pytest.raises(InputValidationError, match="INVALID_ATOM_OCCUPANCY"):
        pipeline.process_single_file(str(source))


def test_conflicting_duplicate_atom_metadata_is_diagnostic(tmp_path):
    source = tmp_path / "1abc.pdb"
    source.write_text(pdb_atom(1, occupancy="      ") + pdb_atom(2, occupancy="  0.00"))
    with pytest.raises(InputValidationError, match="AMBIGUOUS_ATOM_IDENTITY"):
        file_parser.parse_structure_input(str(source))


@pytest.mark.parametrize("column", ["auth_asym_id", "auth_comp_id", "auth_atom_id"])
@pytest.mark.parametrize("missing", ["?", "."])
def test_null_author_fields_use_label_identity(tmp_path, column, missing):
    block = gemmi.cif.read_string(cif_atoms([("A", 1, "CA", ".", "?", 0)]))[0]
    block.find_values("_atom_site." + column)[0] = missing
    source = tmp_path / "1abc.cif"
    source.write_text(block.as_string())
    parsed = pipeline.process_single_file(str(source))
    assert not parsed["input_warnings"]
    assert extract_coordinates(parsed["atom_data"][0], "ca").tolist() == [[0., 0., 0.]]
    assert parsed["atom_data"][0]["residues"][0]["atoms"][0]["occupancy"] is None


@pytest.mark.parametrize("missing", [None, "?", ".", "''", "' '"])
def test_missing_atom_label_uses_author_with_one_file_warning(tmp_path, missing):
    block = gemmi.cif.read_string(cif_atoms([("A", 1, "CA", ".", "1", 0), ("A", 1, "CB", ".", "1", 1)]))[0]
    labels = block.find_values("_atom_site.label_atom_id")
    if missing is None:
        labels.erase()
    else:
        labels[0] = labels[1] = missing
    path = tmp_path / "1abc.cif"
    path.write_text(block.as_string())
    parsed = pipeline.process_single_file(str(path))
    warning, = parsed["input_warnings"]
    assert warning["code"] == "MMCIF_ATOM_LABEL_FALLBACK"
    assert "1abc.cif" in warning["message"] and "2" in warning["message"]
    assert extract_coordinates(parsed["atom_data"][0], "ca").tolist() == [[0., 0., 0.]]


def test_author_swap_preserves_display_and_selects_only_chemical_ca(tmp_path):
    # One residue, two alternatives for the same C-alpha, and a C-beta.
    block = gemmi.cif.read_string(cif_atoms([("A", 1, "CA", "A", "?", 0),
                                             ("A", 1, "CA", "B", "1", 1),
                                             ("A", 1, "CB", ".", "1", 2)]))[0]
    authors = block.find_values("_atom_site.auth_atom_id")
    authors[0], authors[1], authors[2] = "CB", "CB", "CA"
    path = tmp_path / "1abc.cif"
    path.write_text(block.as_string())
    parsed = pipeline.process_single_file(str(path))
    assert not parsed["input_warnings"]
    chain, = parsed["atom_data"]
    assert chain["residues"][0]["atoms"][0]["occupancy"] is None
    expected = [[0., 0., 0.], [1., 0., 0.]]
    assert extract_coordinates(chain, "ca").tolist() == expected
    assert ContactView(chain, "ca").coordinates.tolist() == expected
    all_atoms, alpha = contact_views([chain], prepare=True)
    assert [p.atom_name for p in all_atoms["1ABC:A"].positions] == ["CB", "CB", "CA"]
    assert alpha["1ABC:A"].coordinates.tolist() == expected
    assert len(alpha["1ABC:A"].groups) == 1


def test_quoted_labels_match_the_same_ca_rule_with_or_without_author(tmp_path):
    rows = [("A", i, label, "' '", "1", i) for i, label in enumerate(["'CA'", "' CA '", "' CA '"], 1)]
    block = gemmi.cif.read_string(cif_atoms(rows))[0]
    authors = block.find_values("_atom_site.auth_atom_id")
    authors[0], authors[1], authors[2] = "CX", "CA", "?"
    path = tmp_path / "1abc.cif"
    path.write_text(block.as_string())
    parsed = pipeline.process_single_file(str(path))
    assert not parsed["input_warnings"]
    chain, = parsed["atom_data"]
    assert extract_coordinates(chain, "ca").tolist() == [[1., 0., 0.]]


@pytest.mark.parametrize(("number", "insertion", "expected"), [("1A", "?", "A"), ("1", "' '", "")])
def test_cif_insertion_identity_preserves_case_and_normalizes_blank(tmp_path, number, insertion, expected):
    block = gemmi.cif.read_string(cif_atoms([("A", 1, "CA", ".", "?", 0)]))[0]
    block.find_values("_atom_site.auth_seq_id")[0] = number
    block.find_values("_atom_site.pdbx_PDB_ins_code")[0] = insertion
    source = tmp_path / "1abc.cif"
    source.write_text(block.as_string())
    parsed = pipeline.process_single_file(str(source))
    residue = parsed["atom_data"][0]["residues"][0]
    assert residue.get("insertion_code", "") == expected
    assert residue["atoms"][0]["occupancy"] is None
