"""Small fixtures force the same boundaries as large mmCIF and repeated chains."""
import gzip
import hashlib
import pickle
import re
from pathlib import Path

import gemmi
import pytest

from pdb2net import coordinates, distances, file_parser, large_mmcif, network_annotations, pipeline
from pdb2net.config_loader import config
from pdb2net.contact_atoms import ContactView, contact_views, count_contacts, unique_contacts
from pdb2net.input_contract import InputValidationError
from pdb2net.structure_analysis import prepare_structure


DATA = Path(__file__).parent / "fixtures/core_reference/structures"


@pytest.fixture(autouse=True)
def policies(monkeypatch):
    monkeypatch.setitem(config, "structure_model_policy", "first")
    monkeypatch.setitem(config, "structure_assembly_policy", "auto")
    monkeypatch.setitem(config, "open_in_cytoscape", False)


def force_splitting(monkeypatch, size=1):
    monkeypatch.setattr(file_parser, "LARGE_CIF_BYTES", 1)
    monkeypatch.setattr(pipeline, "LARGE_CIF_BYTES", 1)
    monkeypatch.setattr(large_mmcif, "CHUNK_BYTES", size)


@pytest.mark.parametrize("chunked", [False, True])
def test_cif_field_case_preserves_assemblies_and_contact_rows(tmp_path, monkeypatch, chunked):
    source = DATA / "1a8o.cif"
    text = source.read_text()
    variant = tmp_path / source.name
    variant.write_text(re.sub(r"^_\S+", lambda m: m[0].swapcase(), text, flags=re.MULTILINE))
    expected_rows, actual_rows = [], []
    expected = prepare_structure(source, contact_sink=expected_rows.append)
    if chunked:
        force_splitting(monkeypatch, 4096)
        assert file_parser._coordinate_bounds(variant.read_bytes())
    actual = prepare_structure(variant, contact_sink=actual_rows.append)
    for key in ("coordinates", "chains", "pairs"):
        assert actual[key] == expected[key]
    assert actual_rows == expected_rows and len(actual_rows) == 262


def source_bytes():
    fields = ("group_PDB id type_symbol label_atom_id label_alt_id label_comp_id label_asym_id "
              "label_entity_id label_seq_id pdbx_PDB_ins_code Cartn_x Cartn_y Cartn_z occupancy "
              "auth_seq_id auth_comp_id auth_asym_id auth_atom_id pdbx_PDB_model_num")
    table = "data_1abc\n_entry.id 1abc\n#\nloop_\n"
    table += "".join("_atom_site." + field + "\n" for field in fields.split())
    for number in (7, 42):
        for label, author in (("X", "A-1"), ("Y", "B-1"), ("Z", "C-1")):
            for index, name in enumerate(("N", "CA", "C")):
                occupancy = ("?", "1", "0")[index]
                chain = f"'{author}'" if index == 2 else author
                table += (f"ATOM {index + 1} {name[0]} {name} . ALA {label} 1 1 ? "
                          f"{index} 0 0 {occupancy} 1 ALA {chain} {name} {number}\n")
    return (table + "#\n_exptl.method 'SOLUTION NMR'\n_pdbx_nmr_representative.conformer_id 42\n#\n").encode()


@pytest.mark.parametrize("filename", ["1bna.cif", "1a8o.cif", "6m17.cif", "pdb_00008aly_xyz-enrich.cif.gz"])
def test_chunked_facts_and_every_contact_row_match(filename, monkeypatch):
    path = DATA / filename
    rows, native, other_rows, other_native = [], [], [], []
    expected = prepare_structure(path, contact_sink=rows.append, native_source_sink=native.append)
    force_splitting(monkeypatch, 4096)
    observed = prepare_structure(path, contact_sink=other_rows.append, native_source_sink=other_native.append)
    assert observed == expected
    assert native == other_native and rows == other_rows


def test_chunks_preserve_quoted_chain_names_and_all_models(tmp_path, monkeypatch):
    path = tmp_path / "1abc.cif.gz"
    data = source_bytes().replace(b"\n", b"\r\n")
    path.write_bytes(gzip.compress(data))
    config["structure_model_policy"] = "all"
    expected = pipeline.process_single_file(str(path))
    force_splitting(monkeypatch)
    calls = []
    read = gemmi.make_structure_from_block

    def track(block):
        calls.append(len(block.find_values("_atom_site.id")))
        return read(block)

    monkeypatch.setattr(gemmi, "make_structure_from_block", track)
    result = pipeline.process_single_file(str(path))
    assert 0 < max(calls) < 18
    assert result["source_sha256"] == hashlib.sha256(data).hexdigest()
    assert result["coordinates"]["representative"] == 2
    for chain in result["atom_data"]:
        assert len(chain["residues"]) == 1
        for residue in chain["residues"]:
            residue["atoms"] = list(residue["atoms"])
    assert result == expected


def test_ca_selection_follows_each_model_across_fragments(tmp_path, monkeypatch):
    source = source_bytes().replace(b" A-1 CA 42", b" A-1 CX 42").replace(b" A-1 N 42", b" A-1 CA 42")
    source = source.replace(b" C CA . ALA Y", b" C ? . ALA Y")
    path = tmp_path / "1abc.cif.gz"
    path.write_bytes(gzip.compress(source))
    config["structure_model_policy"] = "all"
    for chunked in (False, True):
        if chunked:
            force_splitting(monkeypatch)
        parsed = pipeline.process_single_file(str(path))
        warning, = parsed["input_warnings"]
        assert warning["code"] == "MMCIF_ATOM_LABEL_FALLBACK" and "2" in warning["message"]
        _, ca = contact_views(parsed["atom_data"], prepare=True)
        assert len(ca) == 6
        assert [view.coordinates.tolist() for view in ca.values()] == [[[1., 0., 0.]]] * 6


def test_nextgen_ca_names_use_chemical_labels_in_both_parsers(tmp_path, monkeypatch):
    original = DATA.parents[1] / "nextgen/pdb_00008aly_xyz-enrich.cif"
    path = tmp_path / original.name
    path.write_bytes(original.read_bytes().replace(b" E CA 1", b" E CX 1"))
    for chunked in (False, True):
        if chunked:
            force_splitting(monkeypatch)
        parsed = pipeline.process_single_file(str(path))
        assert parsed["input_kind"] == "nextgen_enriched_mmcif"
        chain, = parsed["atom_data"]
        assert [p.atom_name for p in ContactView(chain, "ca").positions] == ["CX", "CX"]


def test_nextgen_coordinate_failure_precedes_fragment_contact_export(tmp_path, monkeypatch):
    original = DATA.parents[1] / "nextgen/pdb_00008aly_xyz-enrich.cif"
    path = tmp_path / (original.name + ".gz")
    path.write_bytes(gzip.compress(original.read_bytes().replace(b"229.550", b"?")))
    force_splitting(monkeypatch)
    with pytest.raises(InputValidationError, match="INVALID_ATOM_COORDINATES"):
        prepare_structure(path, contact_sink=lambda _: pytest.fail("No incomplete contact stream"))


def test_chunked_atom_limit_is_global(tmp_path, monkeypatch):
    path = tmp_path / "1abc.cif"
    path.write_bytes(source_bytes())
    force_splitting(monkeypatch)
    monkeypatch.setattr(network_annotations, "MAX_CHAIN_MAPPING_ROWS", 17)
    with pytest.raises(InputValidationError, match="STRUCTURE_ATOM_LIMIT_EXCEEDED"):
        pipeline.process_single_file(str(path))


@pytest.mark.parametrize("axis", ["Cartn_x", "Cartn_y", "Cartn_z"])
@pytest.mark.parametrize("token", ["?", ".", "NaN", "Inf", "4.000a", "+-4", "1.0()", None])
def test_invalid_mmcif_coords_are_file_errors_in_both_parsers(tmp_path, monkeypatch, axis, token):
    block = gemmi.cif.read_string(source_bytes())[0]
    column = block.find_values("_atom_site." + axis)
    if token is None:
        column.erase()
    else:
        column[7] = token  # Third chain of the selected model, after earlier valid atoms.
    path = tmp_path / "1abc.mmcif.gz"
    path.write_bytes(gzip.compress(block.as_string().replace("\n_exptl.", "\n#\n_exptl.").encode()))
    for chunked in (False, True):
        if chunked:
            force_splitting(monkeypatch)
            assert file_parser._coordinate_bounds(gzip.decompress(path.read_bytes()))
        with pytest.raises(InputValidationError, match="INVALID_ATOM_COORDINATES"):
            pipeline.process_single_file(str(path))


def test_identity_reuses_original_but_copy_limits_still_apply(monkeypatch):
    monkeypatch.setattr(coordinates, "MAX_EXPANDED_ATOMS", 1)
    monkeypatch.setattr(coordinates, "MAX_CANDIDATES", 1)
    source = pipeline.process_single_file(str(DATA / "4hhb.pdb"), prepare=True)
    assert len(source["atom_data"]) == 4
    assert source["coordinates"]["assemblies"][0]["independent"] is False
    with pytest.raises(InputValidationError, match="ASSEMBLY_LIMIT_EXCEEDED"):
        pipeline.process_single_file(str(DATA / "1a8o.cif"), prepare=True)


def test_transformed_atoms_reuse_source_and_survive_process_transfer():
    parsed = pipeline.process_single_file(str(DATA / "1a8o.cif"), prepare=True)
    src, original, copy = pickle.loads(pickle.dumps(parsed))["atom_data"]
    left, right = src["residues"][0]["atoms"], copy["residues"][0]["atoms"]
    assert right.source is left
    assert left[0]["coordinates"] != right[0]["coordinates"]
    atoms, _ = contact_views([original, copy])
    a, b = atoms.values()
    assert a.groups is b.groups
    assert a.positions[0].coordinates == tuple(left[0]["coordinates"])
    assert b.positions[0].coordinates == tuple(right[0]["coordinates"])
    assert len(list(unique_contacts(a, b, 5.))) == count_contacts(a, b, 5.) == 262


def test_spatial_pruning_preserves_order_and_boundary_pairs():
    def chain(i, x):
        return dict(chain_id=str(i), unique_chain_id=f"T:{i}", molecule_type="Protein", residues=[
            dict(residue_name="ALA", residue_number=1, atoms=[
                dict(atom_name="CA", coordinates=[x, 0., 0.]),
                dict(atom_name="CA", altloc="B", coordinates=[x, 1., 0.]),
            ])])
    chains = [chain(i, i * 22.) for i in range(70)]
    chains[1] = chain(1, 5.)
    chains[18] = chain(18, 5.0001)
    views, ca = contact_views(chains)
    assert len(views) == len(ca) == len(chains)
    pairs = list(distances.chain_pairs(chains, views, 5.))
    assert pairs == [(chains[0], chains[1]), (chains[1], chains[18])]
    for a, b in pairs:
        left, right = views[a["unique_chain_id"]], views[b["unique_chain_id"]]
        assert list(unique_contacts(left, right, 5.)) == list(unique_contacts(ContactView(a), ContactView(b), 5.))
        assert count_contacts(left, right, 5.) == 1


def test_oversized_raw_file_gets_an_isolated_batch(monkeypatch):
    monkeypatch.setattr(pipeline, "LARGE_CIF_BYTES", 100)
    monkeypatch.setitem(config, "resource_limits", {})
    paths = ["a", "b", "c", "d"]
    inv = pipeline.InputInventory((10, 10, 10, 10), (50, 100, 30, 12))
    assert list(pipeline.create_processing_batches(paths, inv)) == [["a"], ["b"], ["c", "d"]]


def test_identity_pair_budget_counts_only_possible_intersections(monkeypatch):
    monkeypatch.setattr(coordinates, "MAX_CANDIDATES", 1)
    with pytest.raises(InputValidationError, match="ASSEMBLY_LIMIT_EXCEEDED"):
        prepare_structure(DATA / "4hhb.pdb")

    chains = [{"chain_id": str(i), "unique_chain_id": f"S:{i}", "residues": [
        {"residue_name": "ALA", "residue_number": 1,
         "atoms": [{"atom_name": "CA", "coordinates": [x, 0., 0.]}]}]}
              for i, x in enumerate((0., 5., 25., 35.))]
    atoms, _ = contact_views(chains)
    assert list(distances.chain_pairs(chains, atoms, 5., original_pair_budget=1)) == [(chains[0], chains[1])]


@pytest.mark.parametrize("indent", ["", "  "])
def test_anisotropic_files_retain_native_parser(tmp_path, monkeypatch, indent):
    path = tmp_path / "1abc.cif"
    tags = ("id", "U[1][1]", "U[2][2]", "U[3][3]", "U[1][2]", "U[1][3]", "U[2][3]")
    anisotropic = "loop_\n" + "".join(f"{indent}_atom_site_anisotrop.{tag}\n" for tag in tags)
    source = source_bytes() + (anisotropic + "1 1 1 1 0.1 0.1 0.1\n#\n").encode()
    path.write_bytes(source)
    force_splitting(monkeypatch)
    assert file_parser._coordinate_bounds(source) is None
    structure = file_parser.parse_structure_input(str(path))["structure"]
    assert structure[0][0][0][0].aniso.u11 == 1.


def test_large_preflight_keeps_content_identity_and_transport_validation(tmp_path, monkeypatch):
    source = b"\xef\xbb\xbf" + source_bytes().replace(b"1abc", b"XXXX")
    path = tmp_path / "8cta.cif.gz"
    path.write_bytes(gzip.compress(source))
    force_splitting(monkeypatch)
    expected = "sha256-" + hashlib.sha256(source).hexdigest()
    assert file_parser.get_structure_identity(str(path)).canonical_id == expected
    assert pipeline.process_single_file(str(path))["structure_identity"]["canonical_id"] == expected
    with pytest.raises(InputValidationError, match="INPUT_FILE_EXPANDED_BYTES_LIMIT_EXCEEDED"):
        file_parser.parse_structure_input(str(path), maximum_expanded_bytes=len(source) - 1)
    path.write_bytes(gzip.compress(source)[:-3])
    with pytest.raises(InputValidationError, match="INVALID_GZIP_INPUT"):
        file_parser.parse_structure_input(str(path))


@pytest.mark.integration
def test_large_raw_input_matches_small_file_outputs_in_a_mixed_batch(tmp_path, integration_config, monkeypatch):
    import copy
    from pdb2net.config_loader import activate_config

    original = copy.deepcopy(dict(config))
    cfg = copy.deepcopy(integration_config)
    cfg.update(open_in_cytoscape=False, output_path=str(tmp_path / "runs"),
               structure_assembly_policy="auto", export_detailed_interactions=True)
    inputs = tmp_path / "inputs"
    inputs.mkdir()
    for name in ("1a8o.cif", "4hhb.pdb"):
        (inputs / name).write_bytes((DATA / name).read_bytes())
    try:
        activate_config(cfg)
        pipeline.run_pipeline(str(inputs), str(tmp_path / "normal"))
        force_splitting(monkeypatch)
        monkeypatch.setattr(pipeline, "ProcessPoolExecutor", lambda **kw: pytest.fail("serialized native atoms"))
        pipeline.run_pipeline(str(inputs), str(tmp_path / "compact"))
        for folder in ("networks", "interactions"):
            def files(name):
                return {p.name: p.read_bytes() for p in (tmp_path / name / folder).iterdir()}

            assert files("normal") == files("compact") != {}
    finally:
        activate_config(original)
