"""Content claims, local file exclusions and direct UniProt assignment."""

import copy
import json
import os
import re
import shutil

import pytest

from pdb2net import config_loader, file_parser, pipeline
from pdb2net.input_contract import InputValidationError
from pdb2net.structure_analysis import prepare_structure
from pdb2net.structure_identity import canonical_pdb_id, legacy_pdb_id
from pdb2net.uniprot_matcher import _direct_uniprot_accession_for_structure, extract_direct_uniprot_accession


AF = "AF-P69905-F1-model_v6"


@pytest.mark.parametrize("large", [False, True])
@pytest.mark.parametrize("original,replacement", [
    ("PDB   1BNA", "PDB   4HHB"),
    ("pdb_00001bna", "pdb_00004hhb"),
    ("_struct.entry_id                  1BNA", "_struct.entry_id 4HHB"),
])
def test_mixed_case_identity_conflicts_fail_inspection_and_preparation(
    tmp_path, data_files, monkeypatch, large, original, replacement,
):
    source = data_files["1bna.cif"].read_text()
    assert original in source
    text = re.sub(r"(?m)^_(?:database_2|struct|entry)\.\w+", lambda m: m[0].swapcase(),
                  source.replace(original, replacement, 1))
    path = tmp_path / "1bna.cif"
    path.write_text(text)
    if large:
        monkeypatch.setattr(file_parser, "LARGE_CIF_BYTES", 1)
    assert bool(file_parser._coordinate_bounds(path.read_bytes())) is large
    for read in (file_parser.resolve_structure_identity, prepare_structure):
        with pytest.raises(InputValidationError) as error:
            read(str(path))
        assert error.value.code == "CONFLICTING_STRUCTURE_IDENTITY"


def test_equivalent_current_ids_and_historical_codes_are_distinct(tmp_path):
    path = tmp_path / "1bna.cif"
    path.write_text(
        "data_1bna\n_entry.id PDB_00001BNA\n_struct.Entry_Id 1BnA\n"
        "_pdbx_database_PDB_obs_spr.pdb_id 2XYZ\n"
        "loop_\n_Database_2.Database_Id\n_DATABASE_2.DATABASE_CODE\n"
        "_database_2.PDBX_DATABASE_ACCESSION\n"
        "RCSB BDL001 .\nNDB 2XYZ ?\nPDB 1bna pdb_00001BNA\n"
    )
    identity, warnings, claims = file_parser.resolve_structure_identity(str(path))
    assert identity.key == "pdb_00001bna" and not warnings
    assert {c["source"] for c in claims} == {
        "data_block", "_entry.id", "_struct.entry_id", "filename",
        "_database_2[PDB].database_code", "_database_2[PDB].pdbx_database_accession",
    }


@pytest.mark.parametrize("value", ["pdb_00001abK", "pdb_1000abcı", "1abK"])
def test_official_ids_use_ascii_only(value):
    with pytest.raises(ValueError):
        canonical_pdb_id(value)
    assert legacy_pdb_id(value) is None
    assert file_parser.extract_structure_identity_from_filename(value + ".cif") is None


@pytest.fixture
def frozen_run(tmp_path, integration_config):
    original = copy.deepcopy(config_loader.get_config())
    cfg = copy.deepcopy(integration_config)
    cfg.update(output_path=str(tmp_path / "work"), blast_cache_path=str(tmp_path / "cache.sqlite3"))
    config_loader.activate_config(cfg)
    try:
        yield
    finally:
        config_loader.activate_config(original)


@pytest.mark.integration
def test_bad_local_id_is_skipped_before_parsing_the_good_second_file(tmp_path, data_files, frozen_run):
    inputs = tmp_path / "inputs"
    inputs.mkdir()
    (inputs / "bad.cif").write_text("data_bad/id\n_entry.id bad/id\n")
    shutil.copyfile(data_files["1bna.cif"], inputs / "good.cif")
    files = pipeline.discover_input_files(str(inputs))
    errors = {}
    resolved = pipeline._preflight_structure_identities(files, pipeline.inspect_input_files(files), errors_by_path=errors)
    assert list(resolved) == [str(inputs / "good.cif")]
    assert errors[str(inputs / "bad.cif")].code == "INVALID_STRUCTURE_IDENTITY"
    web = tmp_path / "web"
    pipeline.run_pipeline(str(inputs), web_output_dir=str(web))
    summary = json.loads((web / "summary.json").read_text())
    assert summary["status"] == "success" and summary["input_files"] == ["good.cif"]
    skipped, = [w for w in summary["warnings"] if w["code"] == "INPUT_FILE_SKIPPED"]
    assert "bad.cif" in skipped["message"] and "INVALID_STRUCTURE_IDENTITY" in skipped["message"]


@pytest.mark.skipif(os.sep != "/", reason="Backslash must be a legal filename character.")
def test_invalid_filename_cannot_replace_valid_content_identity(tmp_path, data_files):
    path = tmp_path / "bad\\name.pdb"
    path.write_text("END\n")
    with pytest.raises(InputValidationError, match="INVALID_STRUCTURE_IDENTITY"):
        file_parser.resolve_structure_identity(str(path))
    shutil.copyfile(data_files["4hhb.pdb"], path)
    identity, warnings, _ = file_parser.resolve_structure_identity(str(path))
    assert identity.key == "pdb_00004hhb"
    assert warnings[0]["code"] == "STRUCTURE_FILENAME_ID_MISMATCH"


@pytest.mark.integration
@pytest.mark.parametrize("filename,records,warning", [
    (AF, ("P69905", "P68871"), "UNIPROT_FILENAME_DBREF_MISMATCH"),
    ("AF-P68871-F1-model_v6", ("P69905", "P68871"), "UNIPROT_FILENAME_DBREF_MISMATCH"),
    (AF, ("P69905-1", "P69905-2"), "UNIPROT_FILENAME_DBREF_MISMATCH"),
    ("my-AF-P68871-F1custom", (), "AMBIGUOUS_UNIPROT_IDENTITY"),
    ("AF-P68871-F1_and_AF-P69905-F1", (), "AMBIGUOUS_UNIPROT_IDENTITY"),
])
def test_conflicting_dbrefs_and_partial_names_use_sequence_search(
    tmp_path, data_files, frozen_run, filename, records, warning,
):
    path = tmp_path / (filename + ".pdb")
    source = data_files[AF + ".pdb"].read_text()
    segments = "\n".join(f"DBREF  XXXX A{1 + i * 71:5d} {71 + i * 71:5d}  UNP    {acc}"
                         for i, acc in enumerate(records))
    path.write_text(re.sub(r"(?m)^DBREF .*$", segments, source))
    if not records:
        assert extract_direct_uniprot_accession(str(path)) is None
    structure = pipeline.process_single_file(str(path))
    assert [w["code"] for w in structure["input_warnings"]] == [warning]
    assert pipeline._blast_fallback_needed([structure])
    pipeline._run_blast_annotation([structure])
    chain, = structure["atom_data"]
    assert (chain["annotation_source"], chain["uniprot_id"]) == ("blastp_swissprot", "P69905")


@pytest.mark.parametrize("field", [
    "_ma_target_ref_db_details.db_accession", "_struct_ref.pdbx_db_accession",
    "_struct_ref_seq.pdbx_db_accession", "_database_2.database_code", "filename",
])
def test_single_modelcif_disagreement_blocks_direct_assignment(tmp_path, data_files, field):
    source = data_files[AF + ".cif"].read_text()
    name = AF
    if field == "filename":
        name = AF.replace("P69905", "P68871")
    else:
        source, count = re.subn(
            rf"(?m)^{re.escape(field)} .*", lambda m: m[0].replace(field, field.upper()).replace("P69905", "P68871"),
            source,
        )
        assert count == 1
    path = tmp_path / (name + ".cif")
    path.write_text(source)
    structure = pipeline.process_single_file(str(path))
    assert _direct_uniprot_accession_for_structure(structure) is None
    assert any(w["code"] == "AMBIGUOUS_UNIPROT_IDENTITY" for w in structure["input_warnings"])
    assert pipeline._blast_fallback_needed([structure])
