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


def row(acc="P12345", taxid=3, *, identical=100, end=100, bits=220):
    title = f"Test OS=Species OX={taxid} GN=ABC" if taxid else "Test without source"
    return f"query\tsp|{acc}|TEST\t{identical}\t100\t1\t{end}\t100\t{end}\t1e-70\t{bits}\t{title}\t{identical}"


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
    assert decide(taxonomy, [row(identical=76, end=80)]).hit
    assert decide(taxonomy, [row(identical=75, end=80)]).reason == "observed_identity_below95"
    rows = [row(taxid=4, identical=99), row("Q99999", 3, identical=99, bits=150)]
    assert decide(taxonomy, rows).reason == "incompatible_native_lineage"
    assert decide(taxonomy, rows, source=None).hit.accession == "P12345"


@pytest.mark.parametrize("identical", [95, 99])
@pytest.mark.parametrize("unknown", [False, True])
def test_equal_top_rank_requires_one_known_matching_lineage(taxonomy, identical, unknown):
    sequence = ("X" if unknown else "A") + "A" * 99
    for first, second in [("P12345", "Q99999"), ("Q99999", "P12345")]:
        one = row(first, 4, identical=identical)
        two = row(second, 3, identical=identical)
        for rows in ([one, two], [two, one]):
            assert decide(taxonomy, rows, source=8, sequence=sequence).hit.accession == second
            assert decide(taxonomy, rows, source=4, sequence=sequence).hit.accession == first
            assert decide(None, rows, sequence=sequence).hit is None
            for source in (None, 2, 32630):
                assert decide(taxonomy, rows, source=source, sequence=sequence).hit is None
            for rival in (None, 1, 1234567, 32630, 5):
                assert decide(taxonomy, [*rows, row("P11111", rival, identical=identical)],
                              sequence=sequence).hit is None


def test_exact_tie_never_promotes_a_lower_rank_or_relaxes_identity(taxonomy):
    rows = [row("P12345", 4, identical=97), row("Q99999", 4, identical=97)]
    lower = row("P11111", 5, identical=97, bits=219)
    assert decide(taxonomy, [*rows, lower]).hit is None
    # A slightly lower bitscore is outside the tied set even for the same organism.
    rows[1] = row("Q99999", 5, identical=97)
    assert decide(taxonomy, [*rows, lower]).hit.accession == "Q99999"
    poor = [row("P12345", 4, identical=94), row("Q99999", 5, identical=94)]
    assert decide(taxonomy, poor).reason == "observed_identity_below95"
    assert decide(taxonomy, [rows[0], row("Q99999", 5, identical=96)]).hit is None
    assert decide(taxonomy, [rows[0], rows[1].replace("1e-70", "1e-69")]).hit is None


@pytest.mark.parametrize("use_qcovs", [True, False])
def test_tied_accession_must_pass_on_its_own_alignment(taxonomy, use_qcovs):
    # Both alignments have 90% BLAST identity. Only the second has at least
    # 95% identical residues over the observed 100-position query span.
    coverage = "\t100" if use_qcovs else ""
    records = [
        f"q\tsp|P12345|ONE\t90\t100\t1\t100\t100{coverage}\t1e-60\t200\tOne OX=3\t90",
        f"q\tsp|Q99999|TWO\t90\t110\t1\t100\t100{coverage}\t1e-60\t200\tTwo OX=4\t99",
    ]
    seq = "A" * 100
    for order in (records, records[::-1]):
        data = matcher._parse_alignments(seq, order, use_qcovs=use_qcovs)
        hit = matcher._lineage_resolve(seq, data, source_taxid=4, taxonomy=taxonomy, use_qcovs=use_qcovs).hit
        assert (hit.accession, hit.title) == ("Q99999", "Two OX=4")
        rejected = matcher._lineage_resolve(seq, data, source_taxid=3, taxonomy=taxonomy, use_qcovs=use_qcovs)
        assert rejected.reason == "observed_identity_below95"


@pytest.mark.parametrize("use_qcovs", [True, False])
@pytest.mark.parametrize(("length", "nident", "pid", "reason"), [
    (101, 100, "99.010", "unique_full_observed_match"),  # Query gap.
    (100, 95, "95.000", "observed_identity95"),
    (192, 99, "51.562", "observed_identity95"),  # 51.5625 can round either way.
    (192, 99, "51.563", "observed_identity95"),
])
def test_blast_identity_uses_rounded_alignment_percent_and_exact_counts(use_qcovs, length, nident, pid, reason):
    coverage = "\t100" if use_qcovs else ""
    record = f"query\tP12345\t{pid}\t{length}\t1\t100\t100{coverage}\t1e-60\t200\tTest\t{nident}"
    sequence = "A" * 100
    data = matcher._parse_alignments(sequence, [record], use_qcovs=use_qcovs)
    outcome = matcher._lineage_resolve(sequence, data, source_taxid=None, taxonomy=None, use_qcovs=use_qcovs)
    assert outcome.reason == reason and outcome.hit.pident == float(pid)


@pytest.mark.parametrize(("end", "coverage"), [(141, 99), (71, 100)])
def test_blast_subject_coverage_can_round_down_or_cover_multiple_hsps(end, coverage):
    record = f"query\tP12345\t100\t{end}\t1\t{end}\t142\t{coverage}\t1e-60\t200\tTest\t{end}"
    assert matcher._parse_alignments("A" * 142, [record], use_qcovs=True)[0].rank[2] == coverage / 100


@pytest.mark.parametrize(("column", "bad"), [
    (1, ""), (1, "sp||TEST"), (2, "33.333"), (2, "99.999"), (3, "bad"), (3, "1"),
    (5, "0"), (6, "99"), (7, "99"), (8, "-1"), (9, "-1"), (9, "nan"),
    (11, "101"), (11, None), (11, "100\textra"),
])
def test_bad_blast_fields_are_errors_without_cache_write(tmp_path, monkeypatch, column, bad):
    fields = row().split("\t")
    if bad is None:
        fields.pop(column)
    else:
        fields[column] = bad
    calls = []

    def run(_self, args, *, tool):
        calls.append(tool)
        Path(args[args.index("-out") + 1]).write_text("\t".join(fields) + "\n")
        return subprocess.CompletedProcess(args, 0)

    monkeypatch.setattr(matcher.SearchProcesses, "run", run)
    monkeypatch.setattr(matcher, "_CACHE_ENABLED", True)
    monkeypatch.setattr(matcher, "_CACHE_CONN", None)
    monkeypatch.setattr(matcher, "_CACHE_DB_SIG", None)
    monkeypatch.setitem(matcher.config, "blast_cache_path", str(tmp_path / "cache.sqlite"))
    monkeypatch.setitem(matcher.config, "blast_db_path", str(tmp_path))
    chain = {"chain_id": "A", "structure_sequence": "A" * 100, "molecule_type": "Protein"}
    try:
        with pytest.raises(matcher.SequenceSearchError, match="BLASTP"):
            matcher.parallel_blast_search([{"pdb_id": "TEST", "atom_data": [chain]}])
        assert calls == ["BLASTP"]
        assert matcher._CACHE_CONN.execute("SELECT COUNT(*) FROM blast_cache").fetchone() == (0,)
    finally:
        if matcher._CACHE_CONN is not None:
            matcher._CACHE_CONN.close()


@pytest.mark.parametrize("identical", [100, 97])
def test_search_once_decide_per_context_and_cache_both_outcomes(tmp_path, monkeypatch, taxonomy, identical):
    previous = copy.deepcopy(dict(matcher.config))
    cfg = dict(previous, taxonomy_path=str(tmp_path), blast_cache_path=str(tmp_path / "cache.sqlite"),
               blast_db_path=str(tmp_path / "db"))
    calls = []

    def search(_self, args, *, tool):
        assert "nident" in args[args.index("-outfmt") + 1].split()
        calls.append(Path(args[args.index("-query") + 1]).read_text())
        records = [row(identical=identical), row("Q99999", 4, identical=identical)]
        Path(args[args.index("-out") + 1]).write_text("\n".join(records) + "\n")
        return subprocess.CompletedProcess(args, 0)

    def annotate():
        chains = [
            {"chain_id": str(i), "structure_sequence": "A" * 100, "native_taxid": taxid,
             "molecule_type": "Protein"} for i, taxid in enumerate([8, 4, None, 5])
        ]
        data = [{"pdb_id": "1ABC", "file_path": "1abc.cif", "atom_data": chains}]
        matcher.parallel_blast_search(data)
        assert chains[0]["lineage_check"] == "compatible"
        assert chains[0]["alignment_identity_percent"] == identical
        assert chains[0]["query_coverage_percent"] == 100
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
        assert summary["selection_policy"]["version"] == 6
        if identical == 100:
            assert summary["decisions"] == {"unique_full_observed_match": 3, "multiple_full_observed_matches": 1}
        else:
            assert summary["decisions"] == {"observed_identity95": 3, "baseline_abstention": 1}
        assert summary["queries_with_native_lineage"] == 3 and summary["queries_without_native_lineage"] == 1
        assert summary["taxonomy_sha256"] == taxonomy.generation
        config_loader.activate_config(cfg)
        assert annotate() == (ids, summary)
        assert calls == [">query\n" + "A" * 100 + "\n"]
        cfg["blastp_executable"] = str(tmp_path / "different-blastp")
        config_loader.activate_config(cfg)
        assert annotate() == (ids, summary)
        assert len(calls) == 2 and profile_id() == geometry
        (tmp_path / "merged.json").write_text('{"8":4}')
        config_loader.activate_config(cfg)
        changed, updated = annotate()
        assert changed[0] == "Q99999" and len(calls) == 3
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
""") == {"A": 9606, "B": 9606, "E": 9606}


def test_synthetic_pdb_and_mmcif_agree_on_explicit_origin_only(taxonomy):
    pdb = pdb_native_taxids("""COMPND    MOL_ID: 1; CHAIN: A; MOL_ID: 2; CHAIN: B;
COMPND   2 MOL_ID: 3; CHAIN: C; MOL_ID: 4; CHAIN: D;
SOURCE    MOL_ID: 1; SYNTHETIC: YES; ORGANISM_TAXID: 5;
SOURCE   2 EXPRESSION_SYSTEM_TAXID: 4;
SOURCE   3 MOL_ID: 2; SYNTHETIC: YES; EXPRESSION_SYSTEM_TAXID: 4;
SOURCE   4 MOL_ID: 3; SYNTHETIC: YES; ORGANISM_TAXID: 5, 4;
SOURCE   5 MOL_ID: 4; SYNTHETIC: YES; ORGANISM_TAXID: 32630;
""")
    block = gemmi.cif.read_string("""data_synthetic
loop_
_entity_poly.entity_id
_entity_poly.pdbx_strand_id
1 A
2 B
3 C
4 D
loop_
_pdbx_entity_src_syn.entity_id
_pdbx_entity_src_syn.ncbi_taxonomy_id
1 5
2 ?
3 5
3 4
4 32630
""").sole_block()
    assert pdb == mmcif_native_taxids(block) == {"A": 5, "D": 32630}
    hits = [row("P12345", 5), row("Q99999", 4)]
    assert decide(taxonomy, hits, source=pdb["A"]).hit.accession == "P12345"
    for chain in "BCD":
        assert decide(taxonomy, hits, source=pdb.get(chain)).reason == "multiple_full_observed_matches"


def test_synthetic_pdb_preserves_native_origin_in_preparation_and_upload(tmp_path):
    original = Path(__file__).parent / "fixtures/core_reference/structures/4hhb.pdb"
    payload = original.read_bytes().replace(b"ORGANISM_TAXID: 9606;", b"SYNTHETIC: YES; ORGANISM_TAXID: 9606;")
    path = tmp_path / original.name
    path.write_bytes(payload)
    emitted = []
    facts = prepare_structure(path, native_source_sink=emitted.append)
    record = prepare_native_sources(payload, facts)
    assert emitted == [record]
    assert record["taxids"] == dict.fromkeys("ABCD", 9606)
    upload = {}
    assert reusable_upload(path, facts, matcher.config, native_sources=upload)
    assert upload == {record["pdb_id"]: record}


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
