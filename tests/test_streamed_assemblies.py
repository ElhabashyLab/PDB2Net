"""Small structures exercise large-copy budgets with exact coordinate oracles."""
import copy
import pickle
from pathlib import Path

import gemmi
import pytest

from pdb2net import contact_atoms, coordinates, distances, pipeline
from pdb2net.config_loader import activate_config, config
from pdb2net.detailed_results_exporter import DetailedInteractionBudget
from pdb2net.input_contract import InputValidationError
from pdb2net.structure_analysis import analyze_prepared, prepare_structure
from pdb2net.structure_identity import ChainIdentity


DATA = Path(__file__).parent / "fixtures/core_reference/structures"


@pytest.fixture(autouse=True)
def policies(monkeypatch):
    monkeypatch.setitem(config, "structure_model_policy", "auto")
    monkeypatch.setitem(config, "structure_assembly_policy", "auto")
    monkeypatch.setitem(config, "open_in_cytoscape", False)


@pytest.mark.parametrize("ext", ["pdb", "cif"])
def test_streamed_real_dimer_matches_facts_rows_and_native_records(monkeypatch, ext):
    path = DATA / ("1a8o." + ext)
    rows, native, streamed, origins = [], [], [], []
    expected = prepare_structure(path, contact_sink=rows.append, native_source_sink=native.append)
    monkeypatch.setattr(coordinates, "MAX_EAGER_ATOMS", 800)
    data = pipeline.process_single_file(str(path))
    assert all(isinstance(c["residues"], coordinates.PlacedResidues) for c in data["atom_data"])
    actual = prepare_structure(path, contact_sink=streamed.append, native_source_sink=origins.append)
    assert actual == expected
    assert streamed == rows and len(rows) == 262
    assert origins == native


@pytest.mark.integration
def test_raw_and_prepared_exports_agree_with_the_ordinary_path(tmp_path, integration_config, monkeypatch):
    previous = copy.deepcopy(dict(config))
    inputs = tmp_path / "inputs"
    inputs.mkdir()
    path = inputs / "1a8o.cif"
    path.write_bytes((DATA / path.name).read_bytes())
    cfg = dict(copy.deepcopy(integration_config), open_in_cytoscape=False, output_path=str(tmp_path / "work"),
               structure_model_policy="auto", structure_assembly_policy="auto", export_detailed_interactions=True)
    try:
        activate_config(cfg)
        pipeline.run_pipeline(str(inputs), str(tmp_path / "normal"))
        monkeypatch.setattr(coordinates, "MAX_EAGER_ATOMS", 800)
        pipeline.run_pipeline(str(inputs), str(tmp_path / "streamed"))
        rows = []
        facts = prepare_structure(path, contact_sink=rows.append)
        analyze_prepared([facts], cfg, contact_sources={"pdb_00001a8o": lambda: iter(rows)},
                         web_output_dir=str(tmp_path / "prepared"))
        for folder in ("networks", "interactions"):
            def files(name):
                return {p.name: p.read_bytes() for p in (tmp_path / name / folder).iterdir()}

            expected = files("normal")
            assert expected and files("streamed") == expected
            if folder == "networks":
                # Only the input provenance differs for an explicit prepared ID.
                expected = {name: data.replace(b'"1a8o.cif"', b'"pdb:pdb_00001a8o"')
                            for name, data in expected.items()}
            assert files("prepared") == expected
    finally:
        activate_config(previous)


def chain(model, residues, name="A"):
    identity = ChainIdentity("local:TEST", "TEST", name, model)
    return dict(chain_identity=identity.as_dict(), unique_chain_id=identity.node_id(include_model=True),
                model_index=model, chain_id=name, residues=residues, molecule_type="Protein")


def residue(number, x, label="X", alternative=False):
    atoms = [dict(atom_name="CA", coordinates=[x, 0., 0.], altloc="A" if alternative else "")]
    if alternative:
        atoms.append(dict(atom_name="CA", coordinates=[x + .4, 0., 0.], altloc="B"))
    return dict(subchain=label, residue_number=number, residue_name="ALA", insertion_code="B", atoms=atoms)


def placement(name, x, y=0., labels="X"):
    op = gemmi.Transform()
    op.vec.fromlist([x, y, 0.])
    return frozenset(labels), name, op


def expand(chains, definitions):
    data = {"atom_data": chains, "file_path": "test.cif", "pdb_id": "TEST"}
    info = {"assemblies": [], "default": "1"}
    parsed = {"coordinates": (info, definitions), "input_format": "mmcif"}
    coordinates.build_assemblies(data, parsed, "all")
    coordinates.select_coordinates(data, dict(config, structure_assembly_policy="all"))
    return pickle.loads(pickle.dumps(data))


def test_partial_chains_and_models_keep_exact_occupancy_and_site_identity(monkeypatch):
    # Both assemblies use the same noncontiguous selection in each model.
    # The two models have matching site labels but different geometry.
    definitions = [(key, "example", [placement("1", 0.), placement("2", d)])
                   for key, d in [("1", 5.3), ("2", 7.5)]]

    def measure():
        chains = [chain(i, [residue(1, 0., alternative=True), residue(2, 0., "Y"), residue(3, x)])
                  for i, x in enumerate([1., 3.], 1)]
        data = expand(chains, definitions)
        values = data["atom_data"]
        assert len(values) == 8
        assert all([r["residue_number"] for r in c["residues"]] == [1, 3] for c in values)
        views, ca = contact_atoms.contact_views(values)
        results = []
        for left, right in distances.chain_pairs(values, views, 5., spatial_budget=data.get("_spatial_pair_budget")):
            assert left["model_index"] == right["model_index"] and left["assembly_id"] == right["assembly_id"]
            a, b = left["unique_chain_id"], right["unique_chain_id"]
            rows = list(contact_atoms.unique_contacts(views[a], views[b], 5.))
            assert len(rows) == contact_atoms.count_contacts(views[a], views[b], 5.)
            if rows:
                results.append((a, b, contact_atoms.count_contacts(ca[a], ca[b], 12.), rows))
        return results

    expected = measure()
    assert len(expected) == 3 and any(row[0].altloc == "B" for *_, rows in expected for row in rows)
    # Three distinct positions per model, shared between both assembly definitions.
    monkeypatch.setattr(coordinates, "MAX_EAGER_ATOMS", 6)
    assert measure() == expected
    monkeypatch.setattr(coordinates, "MAX_EAGER_ATOMS", 5)
    with pytest.raises(InputValidationError, match="ASSEMBLY_LIMIT_EXCEEDED"):
        measure()


def test_budget_ignores_nearby_chains_in_disjoint_assemblies(monkeypatch):
    # A-D are close, but only AB and CD occur together. EF is distant.
    chains = [chain(1, [residue(1, x, label=name)], name)
              for name, x in zip("ABCDEF", (0., 1., 2., 3., 100., 200.))]
    definitions = [(str(i), "example", [(frozenset(labels), "1", gemmi.Transform())])
                   for i, labels in enumerate(("AB", "CD", "EF", "AB"), 1)]
    monkeypatch.setitem(config, "interaction_filters", {"protein_protein_min_ca_neighbors": 1})
    monkeypatch.setattr(coordinates, "MAX_CANDIDATES", 2)
    data = expand(chains, definitions)
    assert data["_spatial_pair_budget"] == 2
    edges, _ = distances.measure_structure(data)
    assert [(e["chain_a"][-1], e["chain_b"][-1]) for e in edges] == [("A", "B"), ("C", "D")]

    # Without a selection all original pairs are still needed for preparation.
    for c in data["atom_data"]:
        del c["_memberships"]
    with pytest.raises(InputValidationError, match="ASSEMBLY_LIMIT_EXCEEDED"):
        distances.measure_structure(data)


@pytest.mark.parametrize("selections", [("ABCD",), ("ABCD", "AB"), ("AB", "CD", "ABCD"),
                                        ("ABCD", "AB", "CD", "AB")])
def test_original_and_shared_subsets_charge_each_spatial_pair_once(monkeypatch, selections):
    monkeypatch.setitem(config, "interaction_filters", {"protein_protein_min_ca_neighbors": 1})
    monkeypatch.setattr(coordinates, "MAX_CANDIDATES", 2)
    chains = [chain(1, [residue(1, x, label=name)], name)
              for name, x in zip("ABCD", (0., 1., 100., 101.))]
    definitions = [(str(i), "example", [(frozenset(labels), "1", gemmi.Transform())])
                   for i, labels in enumerate(selections, 1)]
    data = expand(chains, definitions)
    edges, _ = distances.measure_structure(data)
    assert [(e["chain_a"][-1], e["chain_b"][-1]) for e in edges] == [("A", "B"), ("C", "D")]


def test_shared_subsets_reuse_pairs_but_transformed_groups_consume_budget(monkeypatch):
    monkeypatch.setitem(config, "interaction_filters", {"protein_protein_min_ca_neighbors": 1})
    chains = [chain(1, [residue(1, x, label=name)], name)
              for name, x in zip("ABCD", (0., 1., 100., 101.))]
    definitions = [("1", "whole", [(frozenset("ABCD"), "1", gemmi.Transform())]),
                   ("2", "subset", [(frozenset("AB"), "1", gemmi.Transform())]),
                   ("3", "moved", [placement("2", 7., labels="AB")])]
    monkeypatch.setattr(coordinates, "MAX_CANDIDATES", 3)
    edges, _ = distances.measure_structure(expand(chains, definitions))
    assert [(e["chain_a"][-1], e["chain_b"][-1]) for e in edges] == [("A", "B"), ("C", "D"), ("A", "B")]
    monkeypatch.setattr(coordinates, "MAX_CANDIDATES", 2)
    with pytest.raises(InputValidationError, match="ASSEMBLY_LIMIT_EXCEEDED"):
        distances.measure_structure(expand(chains, definitions))


def test_spatial_budget_includes_diagonal_boundary_and_all_assemblies(monkeypatch):
    monkeypatch.setattr(coordinates, "MAX_CANDIDATES", 1)
    first = ("1", "example", [placement("1", 0.), placement("2", 3., 4.), placement("3", 40.)])
    data = expand([chain(1, [residue(1, 0.)])], [first])
    monkeypatch.setitem(config, "interaction_filters", {"protein_protein_min_ca_neighbors": 1})
    edges, _ = distances.measure_structure(data)
    assert [edge["all_atoms_count"] for edge in edges] == [1]

    second = ("2", "example", [placement("1", 0.), placement("2", 4.)])
    data = expand([chain(1, [residue(1, 0.)])], [first, second])
    monkeypatch.setattr(distances, "count_contacts", lambda *args: pytest.fail("measured before guard"))
    with pytest.raises(InputValidationError, match="ASSEMBLY_LIMIT_EXCEEDED"):
        distances.measure_structure(data)


@pytest.mark.parametrize("delta,expected", [(-1e-6, 1), (0., 1), (1e-6, 0)])
@pytest.mark.parametrize("radius", [5., 12.])
def test_streamed_boundary_is_inclusive_without_rounding(monkeypatch, radius, delta, expected):
    monkeypatch.setattr(coordinates, "MAX_EAGER_ATOMS", 1)
    ops = [placement("1", 0.), placement("2", radius + delta)]
    data = expand([chain(1, [residue(1, 0.)])], [("1", "example", ops)])
    atoms, ca = contact_atoms.contact_views(data["atom_data"])
    a, b = (atoms if radius == 5 else ca).values()
    assert contact_atoms.count_contacts(a, b, radius) == expected
    assert len(list(contact_atoms.unique_contacts(a, b, radius))) == expected


@pytest.mark.parametrize("streamed", [False, True])
@pytest.mark.parametrize("radius", [5., 12.])
def test_common_motion_preserves_exact_cutoffs(monkeypatch, streamed, radius):
    if streamed:
        monkeypatch.setattr(coordinates, "MAX_EAGER_ATOMS", 2)
    rotate = gemmi.Transform()
    rotate.mat.fromlist([[.6, -.8, 0.], [.8, .6, 0.], [0., 0., 1.]])
    # (3, 4) and (7.2, 9.6) have lengths 5 and 12 before and after rotation.
    for dx, expected in [(-.001, 1), (0., 1), (.001, 0)]:
        for op, x, y in [(placement("shift", 3.), radius, 0.),
                         ((frozenset("X"), "rotate", rotate), .6 * radius, .8 * radius)]:
            a, b = residue(1, .001), residue(1, round(.001 + x + dx, 3))
            a["atoms"][0]["coordinates"][1] = .024 if y else 0.
            b["atoms"][0]["coordinates"][1] = round(.024 + y, 3) if y else 0.
            # Two definitions place four atoms but share the same two source sites.
            definitions = [(str(i), "copy", [op]) for i in (1, 2)]
            data = expand([chain(1, [a]), chain(1, [b], "B")], definitions)
            atoms, ca = contact_atoms.contact_views(data["atom_data"])
            a1, b1, a2, b2 = (atoms if radius == 5 else ca).values()
            for left, right in [(a1, b1), (a2, b2)]:
                assert contact_atoms.count_contacts(left, right, radius) == expected
                rows = list(contact_atoms.unique_contacts(left, right, radius))
                assert len(rows) == expected
                if dx == 0:
                    assert rows[0][2] == radius


@pytest.mark.parametrize("radius,x", [(5., .137), (12., .274)])
def test_different_placements_recheck_source_coordinates_at_cutoff(radius, x):
    ops = [placement("1", 0.), placement("2", radius)]
    data = expand([chain(1, [residue(1, x)])], [("1", "copy", ops)])
    for a, b in [contact_atoms.contact_views(data["atom_data"])[0].values(),
                 [contact_atoms.ContactView(c) for c in data["atom_data"]]]:
        assert contact_atoms.count_contacts(a, b, radius) == 1
        assert [d for _, _, d in contact_atoms.unique_contacts(a, b, radius)] == [radius]


def test_rounded_rotation_is_not_exactly_rigid():
    rotate = gemmi.Transform()
    # Printed coefficients describe a tiny stretch. It must not be discarded
    # by the looser orthogonality check used to accept assembly definitions.
    rotate.mat.fromlist([[.707107, -.707107, 0.], [.707107, .707107, 0.], [0., 0., 1.]])
    ops = [placement("original", 0.), (frozenset("X"), "rounded", rotate)]
    data = expand([chain(1, [residue(1, 0.)]), chain(1, [residue(1, 5.)], "B")],
                  [("1", "copy", ops)])
    a, a2, b, b2 = contact_atoms.contact_views(data["atom_data"])[0].values()
    assert contact_atoms.count_contacts(a, b, 5.) == 1
    assert contact_atoms.count_contacts(a2, b2, 5.) == 0
    assert not list(contact_atoms.unique_contacts(a2, b2, 5.))


def test_reuse_keeps_selection_radius_and_copy_labels_separate(monkeypatch):
    a = chain(1, [residue(1, .001, alternative=True), residue(2, 2.)])
    a["residues"][1]["atoms"][0]["atom_name"] = "CB"
    b = chain(1, [residue(1, 5.001)], "B")
    definitions = [(str(i), "copy", [placement("shift", x)]) for i, x in enumerate([3., 10.], 1)]
    data = expand([a, b], definitions)
    atoms, ca = contact_atoms.contact_views(data["atom_data"])
    a1, b1, a2, b2 = atoms.values()
    assert contact_atoms.count_contacts(a1, b1, 5.) == 2
    abandoned = contact_atoms.unique_contacts(a1, b1, 5.)
    next(abandoned)
    abandoned.close()
    assert len(list(contact_atoms.unique_contacts(a1, b1, 5.))) == 2
    with monkeypatch.context() as patch:
        def unexpected(*args):
            pytest.fail("measured the same pair twice")
        patch.setattr(contact_atoms, "_count_contacts", unexpected)
        patch.setattr(contact_atoms, "_witnesses", unexpected)
        assert contact_atoms.count_contacts(a2, b2, 5.) == 2
        rows = list(contact_atoms.unique_contacts(a2, b2, 5.))
        assert [x.coordinates[0] for x, _, _ in rows] == pytest.approx([10.401, 12.])
        assert [x.altloc for x, _, _ in rows] == ["B", ""]
        with pytest.raises(InputValidationError, match="DETAILED_INTERACTION_ROW_LIMIT_EXCEEDED"):
            list(contact_atoms.unique_contacts(a2, b2, 5., budget=DetailedInteractionBudget(max_rows=1)))
    assert contact_atoms.count_contacts(a2, b2, 4.) == 1
    assert contact_atoms.count_contacts(a1, b2, 5.) == 0
    assert contact_atoms.count_contacts(*list(ca.values())[:2], 5.) == 1


@pytest.mark.parametrize("max_pairs,max_rows", [(0, 100), (1, 1), (1, 2)])
def test_pair_cache_limits_never_truncate_rows_or_reuse_callback_lists(monkeypatch, max_pairs, max_rows):
    monkeypatch.setattr(contact_atoms._PairCache, "MAX_PAIRS", max_pairs)
    monkeypatch.setattr(contact_atoms._PairCache, "MAX_ROWS", max_rows)
    sources = [chain(1, [residue(1, 0.), residue(2, 1.)]), chain(1, [residue(1, 5.)], "B")]
    data = expand(sources, [("1", "first", [placement("op", 3.)]),
                            ("2", "second", [placement("op", 7.)])])
    views, _ = contact_atoms.contact_views(data["atom_data"], prepare=True)
    a, b, c, d = views
    for left, right in [(a, b), (c, d)]:
        assert contact_atoms.count_contacts(views[left], views[right], 5.) == 2
        rows = list(contact_atoms.iter_contact_rows(views, left, right, 5.))
        assert [(r[0], r[1], r[2], r[-1]) for r in rows] == [(left, right, "1", 5.), (left, right, "2", 4.)]
        rows[0].clear()
    cache = views[a].template.reuse
    assert len(cache.counts) == max_pairs
    assert cache.row_count == (2 if max_pairs and max_rows >= 2 else 0)


@pytest.mark.parametrize("streamed", [False, True])
def test_placement_roundoff_cannot_prune_pairs_or_create_them(monkeypatch, streamed):
    # Opposite terms cancel. The tree sees 5.025, the decimal distance is 5.
    # At even larger offsets two distinct positions can round to the same float.
    if streamed:
        monkeypatch.setattr(coordinates, "MAX_CANDIDATES", 1)
    for x, y, t, u, expected in [
        (1_000_000_000_000_000.1, -4.9, -1e15, 0., 1),
        (0., 7., 1e17, 1e17, 0),
        (0., -10., 1e17, 1e17 + 16., 0),
    ]:
        ops = [placement("1", t, labels="X"), placement("2", u, labels="Y")]
        definitions = [("1", "copy", ops)]
        if streamed:
            # The second distant pair forces the shared spatial budget.
            definitions.append(("2", "far", [ops[0], placement("3", -1e18, labels="Y")]))
        data = expand([chain(1, [residue(1, x)]), chain(1, [residue(1, y, "Y")], "B")], definitions)
        views, _ = contact_atoms.contact_views(data["atom_data"])
        if streamed:
            assert len(list(distances.chain_pairs(data["atom_data"], views, 5., spatial_budget=1))) == 1
        a, b = list(views.values())[:2]
        assert contact_atoms.count_contacts(a, b, 5.) == expected
        assert len(list(contact_atoms.unique_contacts(a, b, 5.,
                        budget=DetailedInteractionBudget(max_rows=expected)))) == expected


def test_work_limit_counts_all_independent_assemblies(monkeypatch):
    monkeypatch.setattr(coordinates, "MAX_EXPANDED_ATOMS", 3)
    ops = [placement("1", 0.), placement("2", 1.)]
    with pytest.raises(InputValidationError, match="ASSEMBLY_LIMIT_EXCEEDED"):
        expand([chain(1, [residue(1, 0.)])], [(key, "example", ops) for key in ("1", "2")])


def test_limited_tree_cache_and_distinct_source_coordinates(monkeypatch):
    monkeypatch.setattr(coordinates, "MAX_EAGER_ATOMS", 1)
    monkeypatch.setattr(contact_atoms._PlacementCache, "MAX_POSITIONS", 2)
    ops = [placement(str(i), x) for i, x in enumerate((0., 2., 4., 20.))]
    data = expand([chain(1, [residue(1, 0.)])], [("1", "example", ops)])
    views, _ = contact_atoms.contact_views(data["atom_data"], prepare=True)
    a, b, c, d = views.values()
    assert contact_atoms.count_contacts(a, b, 5.) == 1
    assert contact_atoms.count_contacts(c, d, 5.) == 0
    assert len(a.cache.views) == a.cache.size == 2
    assert all("residues" not in v for v in data["atom_data"])
    assert contact_atoms.count_contacts(a, b, 5.) == 1
    assert contact_atoms.count_contacts(a, d, 5.) == 0

    # A new pass must use the current source, even with the same labels and operations.
    changed = expand([chain(1, [residue(1, 20.)])], [("1", "example", ops)])
    fresh, _ = contact_atoms.contact_views(changed["atom_data"])
    assert contact_atoms.count_contacts(a, next(iter(fresh.values())), 5.) == 0
