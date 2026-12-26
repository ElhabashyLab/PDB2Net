"""Independent choices of deposited coordinate models and assembly operations."""
import copy
import csv
import gzip
import json
from pathlib import Path

import gemmi
import pytest

from pdb2net import pipeline
from pdb2net.config_loader import activate_config, config, load_config
from pdb2net.file_parser import get_structure_identity
from pdb2net.input_contract import InputValidationError
from pdb2net.structure_analysis import analyze_prepared, prepare_structure
from pdb2net.structure_facts import validate_facts

DATA = Path(__file__).parent / "fixtures/core_reference/structures"


@pytest.fixture(autouse=True)
def isolated():
    previous = copy.deepcopy(dict(config))
    activate_config(dict(load_config(), open_in_cytoscape=False, structure_model_policy="first",
                         structure_assembly_policy="auto"))
    yield
    activate_config(previous)


def example(path, numbers=(7, 42), *, nmr=False):
    # A and B have contact in the first model only. Assembly Q is a subset.
    text = "HEADER".ljust(62) + "1ABC\n"
    for i, serial in enumerate(numbers):
        text += f"MODEL     {serial:4d}\n"
        for chain, x in [("A", 0.), ("B", 4. + i * 10)]:
            text += (f"ATOM  {ord(chain):5d}  P     U {chain}   1    {x:8.3f}{0.:8.3f}{0.:8.3f}"
                     "  1.00 20.00           P  \n")
        text += "ENDMDL\n"
    structure = gemmi.read_pdb_string(text + "END\n")
    structure.name = "1ABC"
    structure.setup_entities()
    doc = structure.make_mmcif_document()
    block = doc.sole_block()
    a, b = [chain[0].subchain for chain in structure[0]]
    block.set_pair("_exptl.method", "'SOLUTION NMR'" if nmr else "'X-RAY DIFFRACTION'")
    if nmr:
        block.set_pair("_pdbx_nmr_representative.conformer_id", "42")
    block.set_mmcif_category("_pdbx_struct_assembly.", {"id": ["Q", "B2"], "details": ["author_defined_assembly"] * 2})
    block.set_mmcif_category("_pdbx_struct_assembly_gen.", {
        "assembly_id": ["Q", "B2"], "asym_id_list": [a, f"{a},{b}"], "oper_expression": ["1", "1"],
    })
    block.set_mmcif_category("_pdbx_struct_oper_list.", {
        "id": ["1"], **{f"matrix[{r}][{c}]": [str(int(r == c))] for r in (1, 2, 3) for c in (1, 2, 3)},
        **{f"vector[{r}]": ["0"] for r in (1, 2, 3)},
    })
    path.write_text(doc.as_string())
    return str(path)


@pytest.mark.parametrize("streamed", [False, True])
def test_nonfinite_assembly_position_is_a_file_local_error(tmp_path, monkeypatch, streamed):
    from pdb2net import coordinates
    path = tmp_path / "1abc.cif"
    block = gemmi.cif.read(example(path, numbers=(1,))).sole_block()
    block.find_values("_atom_site.Cartn_x")[0] = "1.4e308"
    block.find_values("_pdbx_struct_oper_list.vector[1]")[0] = "1e308"
    path.write_text(block.as_string())
    if streamed:
        monkeypatch.setattr(coordinates, "MAX_CANDIDATES", 0)
    for action in (pipeline.process_single_file, prepare_structure):
        with pytest.raises(InputValidationError, match="INVALID_ATOM_COORDINATES"):
            action(str(path))
    config["structure_assembly_policy"] = "asymmetric_unit"
    assert len(pipeline.process_single_file(str(path))["atom_data"]) == 2


@pytest.mark.parametrize("fmt", ["cif", "pdb"])
def test_dimer_matches_independent_deposited_biomt(fmt):
    source = str(DATA / ("1a8o." + fmt))
    a, b = pipeline.process_single_file(source)["atom_data"]
    assert a["chain_id"] != b["chain_id"]
    assert a["source_chain_id"] == b["source_chain_id"] == "A"
    # REMARK 350, operation 2, from the frozen PDB file.
    def coords(chain):
        return [atom["coordinates"] for r in chain["residues"] for atom in r["atoms"]]

    for (x, y, z), other in zip(coords(a), coords(b), strict=True):
        assert other == pytest.approx((41.98 - y, 41.98 - x, 44.46 - z), abs=1e-6)
    config["structure_assembly_policy"] = "asymmetric_unit"
    assert len(pipeline.process_single_file(source)["atom_data"]) == 1


def test_model_position_and_explicit_representative_are_distinct(tmp_path):
    path = example(tmp_path / "1abc.cif", nmr=True)
    parsed = pipeline.process_single_file(path)
    assert parsed["coordinates"]["representative"] == 2
    assert parsed["coordinates"]["model_numbers"] == [7, 42]
    assert parsed["variants"] == [{"id": None, "label": "1ABC", "models": [1]}]
    config["structure_model_policy"] = "2"
    assert [c["model_index"] for c in pipeline.process_single_file(path)["atom_data"]] == [2, 2]
    config["structure_model_policy"] = "42"
    with pytest.raises(InputValidationError, match="MODEL_UNAVAILABLE"):
        pipeline.process_single_file(path)


@pytest.mark.parametrize("suffix", [".cif", ".mmcif.gz", ".pdb", ".ent.gz"])
def test_automatic_nmr_uses_position_of_declared_serial(tmp_path, suffix):
    from pdb2net.structure_analysis import reusable_upload

    source = example(tmp_path / "source.cif", nmr=True)
    data = Path(source).read_bytes()
    if suffix.startswith((".pdb", ".ent")):
        pdb = gemmi.read_structure(source).make_pdb_string()
        data = pdb.encode()
        remark = b"REMARK 210 BEST REPRESENTATIVE CONFORMER IN THIS ENSEMBLE : 42\n"
        data = data.replace(b"MODEL ", remark + b"MODEL ", 1)
    path = tmp_path / ("1abc" + suffix)
    path.write_bytes(gzip.compress(data) if suffix.endswith(".gz") else data)
    config["structure_model_policy"] = "auto"
    result = pipeline.process_single_file(str(path))
    assert result["variants"][0]["models"] == [2]
    assert result["coordinates"]["model_numbers"] == [7, 42]
    facts = prepare_structure(path)
    assert facts["pairs"] == []
    assert [c["model_index"] for c in facts["chains"]] == [2, 2]
    assert reusable_upload(path, facts, config)
    config["structure_model_policy"] = "first"
    assert not reusable_upload(path, facts, config)
    with pytest.raises(InputValidationError, match="STRUCTURE_PROFILE_UNSUPPORTED"):
        prepare_structure(path)
    facts["coordinates"]["representative"] = None
    with pytest.raises(InputValidationError, match="INVALID_STRUCTURE_FACTS"):
        validate_facts(facts)


@pytest.mark.parametrize("serial,position", [("' 42 '", 2), ("+42", 2), ("0042", 2), ("'42,7'", 1), ("?", 1)])
def test_auto_mmcif_accepts_exactly_one_number(tmp_path, serial, position):
    path = tmp_path / "1abc.cif"
    example(path, nmr=True)
    tag = "_pdbx_nmr_representative.conformer_id "
    path.write_text(path.read_text().replace(tag + "42", tag + serial))
    config["structure_model_policy"] = "auto"
    assert pipeline.process_single_file(str(path))["variants"][0]["models"] == [position]


@pytest.mark.parametrize("values", [[], ["2, 3"], ["2A"], ["2", "?"], ["2", "2"], ["3"], ["0"]])
def test_auto_requires_one_unambiguous_declaration(tmp_path, values):
    path = tmp_path / "1abc.pdb"
    remarks = "".join(f"REMARK 210 BEST REPRESENTATIVE CONFORMER IN THIS ENSEMBLE : {v}\n" for v in values)
    atom = "ATOM      1  P     U A   1       0.000   0.000   0.000  1.00 20.00           P  \n"
    path.write_text("EXPDTA    SOLUTION NMR\n" + remarks
                    + "".join(f"MODEL     {i:4d}\n{atom}ENDMDL\n" for i in [1, 2]) + "END\n")
    config["structure_model_policy"] = "auto"
    result = pipeline.process_single_file(str(path))
    assert result["coordinates"]["nmr"] and result["coordinates"]["representative"] is None
    assert result["variants"][0]["models"] == [1]


def test_alphafold_only_uses_version_for_matching_accession_isoform_and_fragment(tmp_path):
    from pdb2net.file_parser import resolve_structure_identity

    content = b"data_AF-P69905-2-F1\n_entry.id AF-P69905-2-F1\n"
    identities = []
    for version in [5, 6]:
        path = tmp_path / f"AF-P69905-2-F1-model_v{version}.cif.gz"
        path.write_bytes(gzip.compress(content))
        identity, warnings, _ = resolve_structure_identity(str(path))
        assert not warnings
        assert identity.alphafold_model == {"entry_id": "AF-P69905-2-F1", "version": version}
        identities.append(identity)
    assert identities[0].key != identities[1].key
    assert identities[0].display_id != identities[1].display_id
    for other in ["AF-P69905-F1", "AF-P69905-2-F2", "AF-P69905-3-F1", "AF-P12345-2-F1"]:
        path = tmp_path / f"{other}-model_v6.cif"
        path.write_bytes(content)
        identity, warnings, _ = resolve_structure_identity(str(path))
        assert identity.display_id == "AF-P69905-2-F1"
        assert identity.alphafold_model is None
        assert warnings[0]["code"] == "STRUCTURE_FILENAME_ID_MISMATCH"


def test_xxxx_content_identity(tmp_path):
    content = b"data_XXXX\n_entry.id XXXX\n"
    paths = [tmp_path / "8cta.cif", tmp_path / "copy.cif.gz", tmp_path / "8cta.mmcif"]
    paths[0].write_bytes(content)
    paths[1].write_bytes(gzip.compress(content))
    paths[2].write_bytes(content + b"# other\n")
    a, b, c = [get_structure_identity(str(p)) for p in paths]
    assert a.source == "local" and a.key == b.key != c.key
    assert a.display_id != c.display_id
    assert a.display_id.startswith("8cta-")


def test_assembly_facts_and_corruption(tmp_path):
    path = example(tmp_path / "1abc.cif")
    parsed = pipeline.process_single_file(path)
    assert parsed["variants"][0]["id"] == "Q"
    assert len(parsed["atom_data"]) == 1
    facts = prepare_structure(path)
    assert len(facts["chains"]) == 2 and len(facts["pairs"]) == 1
    facts["coordinates"]["assemblies"][0]["chains"].append("missing")
    with pytest.raises(InputValidationError, match="INVALID_STRUCTURE_FACTS"):
        validate_facts(facts)


@pytest.mark.parametrize("policy", ["0", "01", "1.0", "١", "-1", 1, None, False])
def test_bad_model_position(policy):
    config["structure_model_policy"] = policy
    with pytest.raises(InputValidationError, match="INVALID_STRUCTURE_MODEL_POLICY"):
        pipeline._validate_analysis_config()


def test_explicit_and_unavailable_assembly(tmp_path):
    path = example(tmp_path / "1abc.cif")
    config["structure_assembly_policy"] = "B2"
    assert len(pipeline.process_single_file(path)["atom_data"]) == 2
    config["structure_assembly_policy"] = "1"
    with pytest.raises(InputValidationError, match="ASSEMBLY_UNAVAILABLE"):
        pipeline.process_single_file(path)


@pytest.mark.integration
@pytest.mark.parametrize("model,assembly,nets", [("auto", "auto", 1), ("first", "auto", 1), ("all", "auto", 2),
                                                 ("2", "B2", 1), ("all", "all", 4), ("first", "all", 2)])
def test_end_to_end_selection(tmp_path, integration_config, model, assembly, nets):
    inputs = tmp_path / "inputs"
    inputs.mkdir()
    path = example(inputs / "1abc.cif", nmr=model == "auto")
    cfg = copy.deepcopy(integration_config)
    cfg.update(structure_assembly_policy=assembly, structure_model_policy=model,
               output_path=str(tmp_path / "work"), export_detailed_interactions=True)
    cfg["networks"] = {k: k == "chain_per_pdb" for k in cfg["networks"]}
    activate_config(cfg)
    pipeline.run_pipeline(str(inputs), str(tmp_path / "web"))
    report = json.loads((tmp_path / "web/summary.json").read_text())
    assert len(report["networks"]) == nets
    assert len(report["structure_inputs"]) == 1
    assert sum(a["edges"] for a in report["artifacts"]["networks"]) == (1 if assembly == "all" else 0)
    files = {f.name: f.read_text() for f in (tmp_path / "web/interactions").glob("*.csv")}
    assert len(files) == (2 if assembly == "all" else 1)
    if assembly == "all":
        assert sum(len(list(csv.DictReader(s.splitlines()))) for s in files.values()) == 1
    if model == "auto":
        assert report["structure_inputs"][0]["variants"][0]["models"] == [2]
    if model in ("auto", "first"):
        rows = []
        facts = prepare_structure(path, contact_sink=rows.append)
        analyze_prepared([facts], cfg, contact_sources={"pdb_00001abc": lambda: iter(rows)},
                         web_output_dir=str(tmp_path / "prepared"))
        assert files == {f.name: f.read_text() for f in (tmp_path / "prepared/interactions").glob("*.csv")}


def test_unrepresentable_composed_translation_is_a_file_error(tmp_path):
    path = example(tmp_path / "1abc.cif", (1,))
    block = gemmi.cif.read(path).sole_block()
    ops = {k: v * 2 for k, v in block.get_mmcif_category("_pdbx_struct_oper_list.").items()}
    ops["id"] = ["1", "2"]
    # The binary sum is finite, but combining the declared decimals overflows.
    ops["vector[1]"] = ["1.0606389495687662e307", "1.6916292399054392e308"]
    block.set_mmcif_category("_pdbx_struct_oper_list.", ops)
    block.find_values("_pdbx_struct_assembly_gen.oper_expression")[0] = "(1)(2)"
    Path(path).write_text(block.as_string())
    with pytest.raises(InputValidationError, match="INVALID_ATOM_COORDINATES"):
        prepare_structure(path)


def test_product_order_and_expansion_limit():
    from pdb2net.coordinates import _operations

    rotate = gemmi.Transform()
    rotate.mat.fromlist([[0, -1, 0], [1, 0, 0], [0, 0, 1]])
    translate = gemmi.Transform()
    translate.vec.fromlist([3., 0., 0.])
    ops = {"1": rotate, "2": translate}
    assert [op.apply(gemmi.Position(1., 0., 0.)).tolist()
            for _, op in _operations("(1)(2)", ops)] == [[0., 4., 0.]]
    assert len(list(_operations("(1-2,1)", ops))) == 2
    with pytest.raises(InputValidationError):
        list(_operations("(1-99999999)", ops))


@pytest.mark.parametrize("cutoff", [5., 12.])
def test_composed_operations_preserve_distinct_boundary_copies(tmp_path, cutoff):
    from pdb2net.contact_atoms import contact_views, count_contacts, unique_contacts

    path = example(tmp_path / "1abc.cif", (1,))
    doc = gemmi.cif.read(path)
    block = doc.sole_block()
    ops = block.get_mmcif_category("_pdbx_struct_oper_list.")
    for values in ops.values():
        values *= 5
    ops["id"] = list("12345")
    ops["vector[1]"] = ["0", str(cutoff), "-1e-16", "1e-16", "1e17"]
    block.set_mmcif_category("_pdbx_struct_oper_list.", ops)
    # All three products round to the same float. Only the middle one
    # duplicates the straightforward shift in the second generator.
    block.set_mmcif_category("_pdbx_struct_assembly_gen.", {
        "assembly_id": ["Q", "Q", "B2"],
        "asym_id_list": [block.find_values("_pdbx_struct_assembly_gen.asym_id_list")[0]] * 3,
        "oper_expression": ["1,2", "(2)(3,1,4)", "5"],
    })
    doc.write_file(path)
    chains = pipeline.process_single_file(path)["atom_data"]
    assert [c["operator"] for c in chains] == ["1", "2", "2*3", "2*4"]
    views = list(contact_views(chains)[0].values())
    assert [count_contacts(views[0], b, cutoff) for b in views[1:]] == [1, 1, 0]
    assert [len(list(unique_contacts(views[0], b, cutoff))) for b in views[1:]] == [1, 1, 0]


@pytest.mark.parametrize("bad", ["missing", "shear", "operator", "chain"])
def test_invalid_assembly_requires_explicit_original(tmp_path, bad):
    path = example(tmp_path / "1abc.cif")
    doc = gemmi.cif.read(path)
    block = doc.sole_block()
    if bad == "chain":
        block.find_values("_pdbx_struct_assembly_gen.asym_id_list")[0] += ",NO_SUCH_CHAIN"
    elif bad == "operator":
        block.find_values("_pdbx_struct_assembly_gen.oper_expression")[0] = "999"
    else:
        block.find_values("_pdbx_struct_oper_list.matrix[1][2]")[0] = "." if bad == "missing" else "0.5"
    doc.write_file(path)
    with pytest.raises(InputValidationError, match="INVALID_ASSEMBLY"):
        pipeline.process_single_file(path)
    config["structure_assembly_policy"] = "asymmetric_unit"
    assert len(pipeline.process_single_file(path)["atom_data"]) == 2


def test_bad_biomt_serial(tmp_path):
    text = (DATA / "1a8o.pdb").read_text()
    path = tmp_path / "1a8o.pdb"
    path.write_text(text.replace("BIOMT2   2", "BIOMT2   8"))
    with pytest.raises(InputValidationError, match="INVALID_ASSEMBLY"):
        pipeline.process_single_file(str(path))


def test_model_specific_membership_and_missing_middle_model(tmp_path):
    path = example(tmp_path / "1abc.cif", (3, 5, 7))
    doc = gemmi.cif.read(path)
    block = doc.sole_block()
    block.find_values("_atom_site.label_asym_id")[2] = "Z"
    doc.write_file(path)
    config.update(structure_model_policy="all", structure_assembly_policy="Q")
    result = pipeline.process_single_file(path)
    assert result["variants"][0]["models"] == [1, 3]
    assert "INCOMPLETE_MODEL_CHAINS" in {w["code"] for w in result["input_warnings"]}
    assert [c["model_index"] for c in result["atom_data"]] == [1, 3]


@pytest.mark.integration
def test_per_assembly_contacts_read_once_without_cross_edges(tmp_path, integration_config):
    path = example(tmp_path / "1abc.cif")
    doc = gemmi.cif.read(path)
    labels = doc.sole_block().find_values("_pdbx_struct_assembly_gen.asym_id_list")
    labels[1] = labels[1].split(",")[-1]
    doc.write_file(path)
    cfg = copy.deepcopy(integration_config)
    cfg.update(structure_assembly_policy="all", output_path=str(tmp_path / "work"),
               networks={k: False for k in cfg["networks"]}, export_detailed_interactions=True)
    activate_config(cfg)
    rows = []
    facts = prepare_structure(path, contact_sink=rows.append)
    assert len(rows) == 1
    calls = []

    def contacts():
        calls.append(True)
        return iter(rows)

    result = analyze_prepared([facts], cfg, contact_sources={"pdb_00001abc": contacts})
    summary = json.loads(Path(result.summary_file).read_text())
    assert len(calls) == 1 and summary["counts"]["interactions"] == 0
    assert summary["counts"]["network_files"] == 0
    tables = list(Path(result.distances_dir).glob("*.csv"))
    assert len(tables) == 2 and all(len(f.read_text().splitlines()) == 1 for f in tables)


def test_early_web_limit_counts_models_and_tables():
    config.update(networks={"chain_per_pdb": True}, export_detailed_interactions=True)
    records = [{"variants": [{"models": list(range(1, 26))}]}] * 39
    with pytest.raises(InputValidationError, match="TOO_MANY_WEB_ARTIFACTS"):
        pipeline._check_web_output_count(records)
    config["networks"]["chain_per_pdb"] = False
    assert pipeline._check_web_output_count(records) == 39


@pytest.mark.parametrize("cutoff", [5.0, 12.0])
@pytest.mark.parametrize("offset,expected", [(-1e-6, 1), (0., 1), (1e-6, 0)])
def test_operator_does_not_round_a_contact_into_range(tmp_path, cutoff, offset, expected):
    from pdb2net.contact_atoms import ContactView, count_contacts

    path = example(tmp_path / "1abc.cif", (1,))
    doc = gemmi.cif.read(path)
    block = doc.sole_block()
    ops = block.get_mmcif_category("_pdbx_struct_oper_list.")
    for values in ops.values():
        values.append(values[0])
    ops["id"][1] = "2"
    ops["vector[1]"][1] = str(cutoff + offset)
    block.set_mmcif_category("_pdbx_struct_oper_list.", ops)
    block.find_values("_pdbx_struct_assembly_gen.oper_expression")[0] = "1,2"
    doc.write_file(path)
    left, right = pipeline.process_single_file(path)["atom_data"]
    assert count_contacts(ContactView(left), ContactView(right), cutoff) == expected


def test_all_assemblies_suppresses_only_implicit_combined_settings(tmp_path, monkeypatch):
    cfg = tmp_path / "run.json"
    base = Path(__file__).parents[1] / "pdb2net/configs/config.base.json"
    (tmp_path / "config.base.json").write_bytes(base.read_bytes())
    monkeypatch.setenv("PDB2NET_CONFIG_DIR", str(tmp_path))
    cfg.write_text(json.dumps({"structure_assembly_policy": "all"}))
    settings = load_config(explicit_file=cfg)
    assert not settings["networks"]["combined_chain_network"]
    assert not settings["networks"]["combined_protein_network"]
    cfg.write_text(json.dumps({"structure_assembly_policy": "all", "networks": {"combined_chain_network": True}}))
    activate_config(load_config(explicit_file=cfg))
    with pytest.raises(InputValidationError, match="COMBINED_NETWORKS_UNSUPPORTED"):
        pipeline._validate_analysis_config()
