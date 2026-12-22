"""Cross-check native provenance, observed identities and contextual search caching."""
import copy
import json
from pathlib import Path
import subprocess

import gemmi
import numpy as np
import pytest

from pdb2net import config_loader, pipeline, uniprot_matcher as matcher
from pdb2net.input_contract import InputValidationError
from pdb2net.native_sources import (
    _without_atom_site_loop, mmcif_native_taxids, pdb_native_taxids, prepare_native_sources,
)
from pdb2net.structure_analysis import prepare_structure, reusable_upload
from pdb2net.structure_facts import canonical_json, materialize_facts, profile_id
from pdb2net.taxonomy import Taxonomy, configured_taxonomy


@pytest.fixture
def taxonomy(tmp_path):
    parents = np.zeros(32632, dtype=np.int32)
    parents[[1, 2, 3, 4, 5, 6, 7, 32630, 32631]] = [1, 1, 2, 2, 3, 7, 6, 1, 32630]
    np.save(tmp_path / "parents.npy", parents)
    (tmp_path / "merged.json").write_text('{"8":9,"9":5,"10":11,"11":10}')
    return Taxonomy(tmp_path)


def test_only_known_incompatible_lineages_veto(taxonomy):
    for taxid in (None, 0, 1, -1, 6, 10, 32630, 32631, 1234567):
        assert not taxonomy.lineage(taxid)
        assert not taxonomy.incompatible(taxid, 4)
        assert not taxonomy.incompatible(4, taxid)
    assert taxonomy.lineage(8) == (5, 3, 2)
    assert not taxonomy.incompatible(8, 3)
    assert not taxonomy.incompatible(2, 8)
    assert taxonomy.incompatible(4, 8)


def test_explicit_taxonomy_cannot_silently_disappear(tmp_path, monkeypatch):
    monkeypatch.setenv("PDB2NET_TAXONOMY", str(tmp_path))
    assert config_loader.load_config()["taxonomy_path"] == str(tmp_path)
    monkeypatch.setitem(matcher.config, "taxonomy_path", str(tmp_path))
    with pytest.raises(InputValidationError, match="INVALID_TAXONOMY"):
        configured_taxonomy()
    monkeypatch.setitem(matcher.config, "taxonomy_path", "")
    assert configured_taxonomy() is None


def row(acc="P12345", taxid=3, *, identical=100, end=100, pid=100, bits=220):
    title = f"Test OS=Species OX={taxid} GN=ABC" if taxid else "Test without source"
    return f"query\tsp|{acc}|TEST\t{pid}\t100\t1\t{end}\t100\t{end}\t1e-70\t{bits}\t{title}\t{identical}"


def decide(taxonomy, rows, *, source=5, sequence="A" * 100):
    data = matcher._parse_alignments(sequence, rows, use_qcovs=True)
    return matcher._lineage_resolve(sequence, data, source_taxid=source, taxonomy=taxonomy)


def test_exact_competition_precedes_quality_and_prevents_fallback(taxonomy):
    rival = row("Q99999", 4, bits=10)
    compatible = row()
    partial = row("P11111", 5, identical=98, bits=400)
    for rows in ([rival, compatible, partial], [partial, compatible, rival]):
        assert decide(taxonomy, rows).hit.accession == "P12345"
        assert decide(taxonomy, rows, source=None).reason == "multiple_full_observed_matches"
        assert decide(None, rows).hit is None
        assert decide(taxonomy, rows, source=4).reason == "original_quality_rejection"
    assert decide(taxonomy, [rival, partial]).reason == "no_full_observed_match_no_fallback"
    assert decide(taxonomy, [compatible, row("Q99999", None)]).hit is None
    assert decide(taxonomy, [compatible, compatible]).hit.accession == "P12345"
    assert decide(taxonomy, [compatible], sequence="X" + "A" * 99).reason == "observed_identity95"


def test_observed_denominator_and_no_runner_up_after_veto(taxonomy):
    assert decide(taxonomy, [row(identical=76, end=80, pid=76)]).hit
    assert decide(taxonomy, [row(identical=75, end=80, pid=99)]).reason == "observed_identity_below95"
    rows = [row(taxid=4, identical=99), row("Q99999", 3, identical=99, bits=150)]
    assert decide(taxonomy, rows).reason == "incompatible_native_lineage"
    assert decide(taxonomy, rows, source=None).hit.accession == "P12345"


@pytest.mark.parametrize("bad", [row().rsplit("\t", 1)[0], row(identical=101), row(end=0)])
def test_bad_blast_fields_are_errors(monkeypatch, bad):
    def run(_self, args, *, tool):
        Path(args[args.index("-out") + 1]).write_text(bad + "\n")
        return subprocess.CompletedProcess(args, 0)

    monkeypatch.setattr(matcher.SearchProcesses, "run", run)
    with pytest.raises(matcher.SequenceSearchError, match="BLASTP"):
        matcher._run_blastp_swissprot_search("A" * 100)


def test_search_once_decide_per_context_and_cache_both_outcomes(tmp_path, monkeypatch, taxonomy):
    previous = copy.deepcopy(dict(matcher.config))
    cfg = dict(previous, taxonomy_path=str(tmp_path), blast_cache_path=str(tmp_path / "cache.sqlite"),
               diamond={"enabled": False}, blast_db_path=str(tmp_path / "db"))
    calls = []

    def search(_self, args, *, tool):
        assert "nident" in args[args.index("-outfmt") + 1].split()
        calls.append(Path(args[args.index("-query") + 1]).read_text())
        Path(args[args.index("-out") + 1]).write_text(row() + "\n" + row("Q99999", 4) + "\n")
        return subprocess.CompletedProcess(args, 0)

    def annotate():
        chains = [
            {"chain_id": str(i), "structure_sequence": "A" * 100, "native_taxid": taxid,
             "molecule_type": "Protein"} for i, taxid in enumerate([8, 4, None, 5])
        ]
        data = [{"pdb_id": "1ABC", "file_path": "1abc.cif", "atom_data": chains}]
        matcher.parallel_blast_search(data)
        assert chains[0]["lineage_check"] == "compatible"
        assert chains[0]["alignment_identity_percent"] == chains[0]["query_coverage_percent"] == 100
        assert chains[0]["search_evalue"] == 1e-70
        assert "alignment_identity_percent" not in chains[2]
        return [c.get("uniprot_id") for c in chains], pipeline._annotation_summary(data)["swissprot"]

    monkeypatch.setattr(matcher.SearchProcesses, "run", search)
    monkeypatch.setattr(matcher, "_CACHE_ENABLED", True)
    try:
        config_loader.activate_config(cfg)
        geometry = profile_id()
        ids, summary = annotate()
        assert ids == ["P12345", "Q99999", None, "P12345"]
        assert summary["decisions"] == {"unique_full_observed_match": 3, "multiple_full_observed_matches": 1}
        assert summary["queries_with_native_lineage"] == 3 and summary["queries_without_native_lineage"] == 1
        assert summary["taxonomy_sha256"] == taxonomy.generation
        config_loader.activate_config(cfg)
        assert annotate() == (ids, summary)
        assert calls == [">query\n" + "A" * 100 + "\n"]
        (tmp_path / "merged.json").write_text('{"8":4}')
        config_loader.activate_config(cfg)
        changed, updated = annotate()
        assert changed[0] == "Q99999" and len(calls) == 2
        assert updated["taxonomy_sha256"] != summary["taxonomy_sha256"] and profile_id() == geometry
    finally:
        if matcher._CACHE_CONN is not None:
            matcher._CACHE_CONN.close()
        matcher._CACHE_CONN = None
        config_loader.activate_config(previous)


def test_native_mmcif_auth_chains_ignore_expression_host_and_ambiguous_origins():
    block = gemmi.cif.read_string("""data_test
loop_
_entity_src_gen.entity_id
_entity_src_gen.pdbx_gene_src_ncbi_taxonomy_id
_entity_src_gen.pdbx_host_org_ncbi_taxonomy_id
1 9606 562
2 10090 562
2 9606 562
3 ? 562
loop_
_entity_src_nat.entity_id
_entity_src_nat.pdbx_ncbi_taxonomy_id
4 123
loop_
_pdbx_entity_src_syn.entity_id
_pdbx_entity_src_syn.ncbi_taxonomy_id
5 32630
loop_
_entity_poly.entity_id
_entity_poly.pdbx_strand_id
1 'A, BB, F'
2 C
3 'D, F'
4 E
5 G
""").sole_block()
    assert mmcif_native_taxids(block) == {"A": 9606, "BB": 9606, "E": 123, "G": 32630}


@pytest.mark.parametrize("newline", [b"\n", b"\r\n"])
def test_native_backfill_omits_coordinates_but_keeps_later_categories(newline):
    payload = b"""\xef\xbb\xbfdata_test
_entity_poly.entity_id 1
_entity_poly.pdbx_strand_id 'Ab, B'
#
loop_
_ATOM_SITE.group_PDB
_atom_site.id
ATOM 1
HETATM 2
#
loop_
_entity_src_nat.entity_id
_entity_src_nat.pdbx_ncbi_taxonomy_id
1 9606
""".replace(b"\n", newline)
    reduced = _without_atom_site_loop(payload)
    assert b"ATOM 1" not in reduced and b"HETATM 2" not in reduced
    for data in (payload, reduced):
        block = gemmi.cif.read_string(data.decode("utf-8-sig")).sole_block()
        assert mmcif_native_taxids(block) == {"Ab": 9606, "B": 9606}


@pytest.mark.parametrize("body", [
    b"_note.text\n;example\nloop_\n_atom_site.id\nATOM 1\n#\n_tag.name value\n;\n",
    b"loop_\n_atom_site.group_PDB\nATOM \n#\nHETATM\n#\n",
    b"loop_\n_atom_site.group_PDB\n_atom_site.auth_asym_id\nATOM A\nATOM \n#\nloop_test\n#\n",
    b"loop_\n_atom_site.group_PDB\nATOM \n_entity_src_nat.entity_id 1\n#\n",
    b"loop_\n_atom_site.group_PDB\n_atom_site.id\nATOM \xff\n#\n",
])
def test_ambiguous_mmcif_or_non_ascii_rows_keep_full_parser_input(body):
    payload = b"data_test\n" + body
    assert _without_atom_site_loop(payload) == payload


def test_pdb_mol_id_continuations_and_missing_native_origin():
    assert pdb_native_taxids("""COMPND    MOL_ID: 1; CHAIN: A,
COMPND   2 B; MOL_ID: 2; CHAIN: C; MOL_ID: 3; CHAIN: D;
COMPND   3 MOL_ID: 4; CHAIN: E;
SOURCE    MOL_ID: 2; EXPRESSION_SYSTEM_TAXID: 562;
SOURCE   2 MOL_ID: 1; ORGANISM_TAXID: 9606; EXPRESSION_SYSTEM_TAXID: 562;
SOURCE   3 MOL_ID: 3; ORGANISM_TAXID: 9606, 562;
SOURCE   4 MOL_ID: 4; ORGANISM_TAXID: 9606; SYNTHETIC: YES;
""") == {"A": 9606, "B": 9606}


@pytest.mark.parametrize(("name", "expected"), [("4hhb.pdb", 9606), ("1a8o.cif", 11676)])
def test_existing_new_and_reused_upload_sources_match_without_changing_facts(name, expected, monkeypatch):
    monkeypatch.setitem(matcher.config, "structure_model_policy", "first")
    path = Path(__file__).parent / "fixtures/core_reference/structures" / name
    emitted = []
    facts = prepare_structure(path, native_source_sink=emitted.append)
    original = canonical_json(facts)
    record = prepare_native_sources(path.read_bytes(), facts)
    assert emitted == [record] and record["taxids"]["A"] == expected
    assert "native_taxid" not in materialize_facts(facts)["atom_data"][0]
    restored = materialize_facts(facts, native_source=json.loads(json.dumps(record)))
    assert restored["atom_data"][0]["native_taxid"] == expected
    assert canonical_json(facts) == original
    upload = {}
    assert reusable_upload(path, facts, matcher.config, native_sources=upload)
    assert upload == {record["pdb_id"]: record}
    with pytest.raises(InputValidationError, match="INVALID_NATIVE_SOURCES"):
        prepare_native_sources(path.read_bytes() + b" ", facts)
    if name == "1a8o.cif":
        payload = path.read_bytes()
        assert b"HETATM 1 " not in _without_atom_site_loop(payload)
        changed = payload.replace(b"HETATM 1 ", b"HETATM 9 ", 1)
        with pytest.raises(InputValidationError, match="INVALID_NATIVE_SOURCES"):
            prepare_native_sources(changed, facts)
    for wrong in ({"source_sha256": "0"*64}, {"pdb_id": "other"}, {"taxids": {"A": True}},
                  {"taxids": {"unknown": 123}}, {"extraneous": 1}):
        with pytest.raises(InputValidationError, match="INVALID_NATIVE_SOURCES"):
            materialize_facts(facts, native_source=dict(record, **wrong))


@pytest.mark.parametrize("second", ["?", ".", "'9606,562'"])
def test_one_missing_or_ambiguous_mmcif_source_prevents_lineage_evidence(second):
    block = gemmi.cif.read_string(f"""data_test
loop_
_entity_src_gen.entity_id
_entity_src_gen.pdbx_gene_src_ncbi_taxonomy_id
1 9606
1 {second}
2 9606
_entity_src_nat.entity_id 2
loop_
_entity_poly.entity_id
_entity_poly.pdbx_strand_id
1 A
2 B
""").sole_block()
    assert mmcif_native_taxids(block) == {}


@pytest.mark.parametrize("identical, accepted", [(84, False), (133, True)])
def test_identity_uses_the_quality_passing_hsp_of_the_selected_accession(identical, accepted):
    sequence = "A" * 200
    rows = [
        "q\tsp|P12345|ONE\t100\t95\t1\t95\t200\t1e-50\t215\tOne\t95",
        f"q\tsp|P12345|ONE\t{identical / 1.4}\t140\t61\t200\t200\t1e-45\t174\tOne\t{identical}",
    ]
    for order in (rows, rows[::-1]):
        data = matcher._parse_alignments(sequence, order, use_qcovs=False)
        outcome = matcher._lineage_resolve(sequence, data, source_taxid=None, taxonomy=None, use_qcovs=False)
        assert bool(outcome.hit) is accepted
        assert outcome.reason == ("observed_identity95" if accepted else "observed_identity_below95")


def test_mixed_case_mmcif_tags_preserve_chain_identifiers():
    block = gemmi.cif.read_string("""data_case
_ENTITY_SRC_GEN.ENTITY_ID A
_ENTITY_SRC_GEN.PDBX_GENE_SRC_NCBI_TAXONOMY_ID 9606
_ENTITY_SRC_NAT.entity_id a
_ENTITY_SRC_NAT.Pdbx_Ncbi_Taxonomy_Id 562
loop_
_ENTITY_POLY.Entity_ID
_ENTITY_POLY.PDBX_STRAND_ID
A 'Ab, B'
a ab
""").sole_block()
    assert mmcif_native_taxids(block) == {"Ab": 9606, "B": 9606, "ab": 562}
