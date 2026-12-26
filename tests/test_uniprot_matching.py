import copy
import itertools
import subprocess
from pathlib import Path

import pytest

from pdb2net import uniprot_matcher
from pdb2net.uniprot_matcher import BlastHit, extract_direct_uniprot_accession, parallel_blast_search


@pytest.mark.parametrize(
    ("name", "expected"),
    [
        ("AF-Q9BYF1-F1-model_v4.cif", "Q9BYF1"),
        ("AF-F4HVG8-2-F1-model_v4.cif", "F4HVG8-2"),
        ("AF_Q9BYF1_model_v4.cif", "Q9BYF1"),
        ("Q8WZ42-F1.cif", "Q8WZ42"),
        ("123456.cif", None),
        ("my_model.cif", None),
    ],
)
def test_extract_direct_uniprot_accession_from_alphafold_style_names(name: str, expected: str | None) -> None:
    assert extract_direct_uniprot_accession(name) == expected


def test_alphafold_single_chain_direct_uniprot_skips_blast(monkeypatch: pytest.MonkeyPatch) -> None:
    def fail_blast(*_args, **_kwargs):
        raise AssertionError("BLAST should not run when a direct AlphaFold UniProt ID is available")

    monkeypatch.setattr(uniprot_matcher, "run_blast_search", fail_blast)
    monkeypatch.setattr(uniprot_matcher, "_lookup_direct_uniprot_name", lambda _accession: "Test protein")

    parsed_data = [
        {
            "file_path": "/tmp/AF-Q9BYF1-F1-model_v4.cif",
            "pdb_id": "AF_Q9BYF1_F1_MODEL_V4",
            "atom_data": [
                {
                    "chain_id": "A",
                    "unique_chain_id": "AF_Q9BYF1_F1_MODEL_V4:A",
                    "molecule_type": "Unknown",
                    "uniprot_id": None,
                    "residues": [{"residue_name": "ALA"}, {"residue_name": "GLY"}],
                }
            ],
        }
    ]

    parallel_blast_search(parsed_data, max_workers=1)

    chain = parsed_data[0]["atom_data"][0]
    assert chain["uniprot_id"] == "Q9BYF1"
    assert chain["molecule_type"] == "Protein"
    assert chain["molecule_name"] == "Test protein"


@pytest.mark.parametrize(
    ("case", "expected_id", "expected_type", "needs_search"),
    [
        ("external_ambiguous", None, "Protein", False),
        ("embedded_ambiguous", None, "Protein", False),
        ("rna", None, "RNA", False),
        ("inferred_rna", None, "RNA", False),
        ("official_identity", None, "Protein", True),
        ("local_content_identity", None, "Protein", True),
        ("content_alphafold", "Q9BYF1", "Protein", False),
        ("existing_sifts", "Q99999", "Protein", False),
        ("legacy_official_identity", None, "Protein", True),
        ("legacy_local_identity", None, "Protein", True),
        ("filename_only", "P69905", "Protein", False),
    ],
)
def test_direct_annotation_preserves_authoritative_identity_and_chain_evidence(
    monkeypatch, case, expected_id, expected_type, needs_search
):
    from pdb2net import pipeline
    from pdb2net.structure_identity import StructureIdentity

    chain = {
        "chain_id": "A", "unique_chain_id": "TEST:A",
        "molecule_type": "Protein", "uniprot_id": None,
        "residues": [{"residue_name": "ALA"}, {"residue_name": "GLY"}],
    }
    identity = StructureIdentity("alphafold", "AF-P69905-F1")
    if case == "external_ambiguous":
        chain["external_sifts_status"] = "ambiguous_external_mapping"
    elif case == "embedded_ambiguous":
        chain.update(embedded_uniprot_status="ambiguous_multi_mapping",
                     annotation_source="embedded_sifts")
    elif case in {"rna", "inferred_rna"}:
        chain["molecule_type"] = "RNA" if case == "rna" else "Unknown"
        chain["residues"] = [{"residue_name": "U"}]
    elif case == "official_identity":
        identity = StructureIdentity("pdb", "pdb_00001abc")
    elif case == "local_content_identity":
        identity = StructureIdentity("local", "CUSTOM")
    elif case == "content_alphafold":
        identity = StructureIdentity("alphafold", "AF-Q9BYF1-F1")
    elif case == "existing_sifts":
        chain.update(uniprot_id="Q99999", annotation_source="sifts")
    structure = {
        "file_path": "AF-P69905-F1-model_v6.cif",
        "pdb_id": identity.display_id,
        "structure_identity": identity.as_dict(),
        "atom_data": [chain],
    }
    if case.startswith("legacy_"):
        del structure["structure_identity"]
        structure["pdb_id"] = "1ABC" if case == "legacy_official_identity" else "CUSTOM"
    elif case == "filename_only":
        del structure["structure_identity"]
        del structure["pdb_id"]
    searches = []

    def no_hit(queries, **_kwargs):
        searches.extend(queries)
        return {key: uniprot_matcher._no_hit_outcome() for key, _seq, _label in queries}

    monkeypatch.setattr(uniprot_matcher, "_run_blastp_swissprot_batch", no_hit)
    monkeypatch.setattr(uniprot_matcher, "_cache_get", lambda _key: None)
    monkeypatch.setattr(uniprot_matcher, "_cache_put", lambda *_args: None)
    monkeypatch.setattr(uniprot_matcher, "_lookup_direct_uniprot_name", lambda _acc: None)

    original = copy.deepcopy(structure)
    assert pipeline._blast_fallback_needed([structure]) is needs_search
    assert structure == original  # Preflight must not annotate or mutate inputs.
    parallel_blast_search([structure], max_workers=1)

    assert chain["uniprot_id"] == expected_id
    assert chain["molecule_type"] == expected_type
    assert bool(searches) is needs_search
    if case in {"content_alphafold", "filename_only"}:
        assert pipeline._annotation_summary([structure])["by_source"] == {"direct_uniprot": 1}


def test_short_blast_query_uses_more_targets_one_hsp_and_blastp_short(
    tmp_path, monkeypatch: pytest.MonkeyPatch
) -> None:
    commands: list[list[str]] = []

    def fake_run(cmd, capture_output, text):
        commands.append(cmd)
        output_path = cmd[cmd.index("-out") + 1]
        with open(output_path, "w", encoding="utf-8") as handle:
            handle.write("")
        return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")

    monkeypatch.setattr(uniprot_matcher.SearchProcesses, "run",
                        lambda self, command, *, tool: fake_run(command, capture_output=True, text=True))
    monkeypatch.setitem(uniprot_matcher.config, "blast_db_path", str(tmp_path))
    monkeypatch.setitem(uniprot_matcher.config, "blastp_executable", "blastp")

    hit = uniprot_matcher.run_blast_search("ACDEFGHIKLMNPQRSTVWY")

    assert hit is None
    assert len(commands) == 1
    cmd = commands[0]
    assert cmd[0] == "blastp"
    assert cmd[cmd.index("-max_target_seqs") + 1] == "100"
    assert cmd[cmd.index("-max_hsps") + 1] == "1"
    assert cmd[cmd.index("-task") + 1] == "blastp-short"


def test_single_blast_search_returns_swissprot_hit(monkeypatch: pytest.MonkeyPatch) -> None:
    swissprot_hit = BlastHit(
        accession="P12345",
        reviewed=True,
        bitscore=200.0,
        evalue=1e-50,
        qcov=0.99,
        pident=98.0,
        title="sp|P12345| Example protein",
    )

    monkeypatch.setattr(
        uniprot_matcher,
        "_run_blastp_swissprot_batch",
        lambda queries, **_kwargs: {
            key: uniprot_matcher._hit_outcome(swissprot_hit)
            for key, _sequence, _label in queries
        },
    )

    assert uniprot_matcher.run_blast_search("A" * 100) == swissprot_hit


def test_swissprot_batch_uses_one_multifasta_process_for_same_task_group(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    commands: list[list[str]] = []
    query_fastas: list[str] = []

    def fake_run(cmd, capture_output, text):
        commands.append(cmd)
        query_path = Path(cmd[cmd.index("-query") + 1])
        query_fastas.append(query_path.read_text(encoding="utf-8"))
        output_path = Path(cmd[cmd.index("-out") + 1])
        output_path.write_text(
            "q000000\tsp|P11111|SYNTH_TEST\t99.0\t100\t1\t100\t100\t100\t1e-70\t230\t"
            "sp|P11111|SYNTH_TEST Synthetic Swiss-Prot enzyme OS=Testus exampleus\t99\n",
            encoding="utf-8",
        )
        return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")

    monkeypatch.setattr(uniprot_matcher.SearchProcesses, "run",
                        lambda self, command, *, tool: fake_run(command, capture_output=True, text=True))
    monkeypatch.setitem(uniprot_matcher.config, "blast_db_path", str(tmp_path))
    monkeypatch.setitem(uniprot_matcher.config, "blastp_executable", "blastp")
    monkeypatch.setitem(
        uniprot_matcher.config,
        "blast",
        {"batch_max_sequences": 5000, "batch_max_fasta_bytes": 50 * 1024 * 1024},
    )

    results = uniprot_matcher._run_blastp_swissprot_batch(
        [
            ("first", "A" * 100, "first chain"),
            ("second", "C" * 100, "second chain"),
        ],
        max_workers=2,
    )

    assert len(commands) == 1
    assert query_fastas == [f">q000000\n{'A' * 100}\n>q000001\n{'C' * 100}\n"]
    assert results["first"].hit is not None
    assert results["first"].hit.accession == "P11111"
    assert results["second"].status == "no_hit"


def test_swissprot_batch_chunks_at_configured_sequence_limit(monkeypatch: pytest.MonkeyPatch) -> None:
    commands = []

    def run(_self, cmd, *, tool):
        commands.append(cmd)
        Path(cmd[cmd.index("-out") + 1]).write_text("", encoding="utf-8")
        return subprocess.CompletedProcess(cmd, 0)

    monkeypatch.setattr(uniprot_matcher.SearchProcesses, "run", run)
    monkeypatch.setitem(uniprot_matcher.config, "blast", {"batch_max_sequences": 2})
    results = uniprot_matcher._run_blastp_swissprot_batch(
        [(str(index), letter * 100, str(index)) for index, letter in enumerate("ACDEF")]
    )

    assert len(commands) == 3
    assert {key: outcome.status for key, outcome in results.items()} == {
        str(index): "no_hit" for index in range(5)
    }


def test_parallel_search_deduplicates_queries_and_preserves_swissprot_misses(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    swiss_hit = BlastHit(
        accession="P11111",
        reviewed=True,
        bitscore=200.0,
        evalue=1e-50,
        qcov=1.0,
        pident=100.0,
        title="sp|P11111| Swiss hit",
    )
    swiss_queries: list[str] = []

    def fake_swiss(queries, **_kwargs):
        swiss_queries.extend(sequence for _key, sequence, _label in queries)
        return {
            key: (uniprot_matcher._hit_outcome(swiss_hit) if sequence == "AG"
                  else uniprot_matcher._SearchOutcome("no_hit", reason="baseline_abstention"))
            for key, sequence, _label in queries
        }

    monkeypatch.setattr(uniprot_matcher, "_CACHE_ENABLED", False)
    monkeypatch.setattr(uniprot_matcher, "_run_blastp_swissprot_batch", fake_swiss)

    def chain(chain_id: str, residues: list[str]) -> dict:
        return {
            "chain_id": chain_id,
            "unique_chain_id": f"TST1:{chain_id}",
            "molecule_type": "Unknown",
            "uniprot_id": None,
            "residues": [{"residue_name": residue} for residue in residues],
        }

    parsed_data = [
        {
            "file_path": "/tmp/model.cif",
            "pdb_id": "TST1",
            "atom_data": [
                chain("A", ["ALA", "GLY"]),
                chain("B", ["VAL", "LEU"]),
                chain("C", ["VAL", "LEU"]),
            ],
        }
    ]

    parallel_blast_search(parsed_data, max_workers=2)

    assert sorted(swiss_queries) == ["AG", "VL"]
    matched, *unmatched = parsed_data[0]["atom_data"]
    assert matched["uniprot_id"] == matched["matched_id"] == matched["representative_accession"] == "P11111"
    assert matched["molecule_name"] == "Swiss hit"
    for chain in unmatched:
        assert chain["uniprot_id"] is None
        assert chain["swissprot_decision"] == "baseline_abstention"
        assert "annotation_source" not in chain and "matched_id" not in chain


@pytest.mark.parametrize("failure_mode", ["nonzero", "missing_output", "exception"])
def test_batch_failures_are_distinct_from_no_hit(
    failure_mode: str,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    def fake_run(cmd, capture_output, text):
        if failure_mode == "exception":
            raise OSError("search process could not start")
        if failure_mode == "nonzero":
            return subprocess.CompletedProcess(cmd, 2, stdout="", stderr="fatal search error")
        return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")

    monkeypatch.setattr(uniprot_matcher.SearchProcesses, "run",
                        lambda self, command, *, tool: fake_run(command, capture_output=True, text=True))
    query = [("query-key", "ACDEFGHIKLMNPQRSTVWY" * 5, "test query")]
    monkeypatch.setitem(uniprot_matcher.config, "blast_db_path", str(tmp_path))
    outcome = uniprot_matcher._run_blastp_swissprot_batch(query)["query-key"]

    assert outcome.status == "error"
    assert outcome.hit is None
    assert outcome.error


def test_successful_empty_batch_output_is_a_real_no_hit(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    def fake_run(cmd, capture_output, text):
        Path(cmd[cmd.index("-out") + 1]).write_text("", encoding="utf-8")
        return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")

    monkeypatch.setattr(uniprot_matcher.SearchProcesses, "run",
                        lambda self, command, *, tool: fake_run(command, capture_output=True, text=True))
    query = [("query-key", "ACDEFGHIKLMNPQRSTVWY" * 5, "test query")]
    monkeypatch.setitem(uniprot_matcher.config, "blast_db_path", str(tmp_path))
    outcome = uniprot_matcher._run_blastp_swissprot_batch(query)["query-key"]

    assert outcome.status == "no_hit"
    assert outcome.hit is None
    assert not outcome.error


def test_search_error_is_not_cached(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(uniprot_matcher, "_cache_get", lambda _key: None)
    monkeypatch.setattr(
        uniprot_matcher,
        "_cache_put",
        lambda *_args, **_kwargs: (_ for _ in ()).throw(AssertionError("search errors must not be cached")),
    )
    monkeypatch.setattr(
        uniprot_matcher,
        "_run_blastp_swissprot_batch",
        lambda queries, **_kwargs: {
            key: uniprot_matcher._error_outcome("blast failed")
            for key, _sequence, _label in queries
        },
    )
    parsed_data = [
        {
            "file_path": "/tmp/model.cif",
            "pdb_id": "TST1",
            "atom_data": [
                {
                    "chain_id": "A",
                    "unique_chain_id": "TST1:A",
                    "molecule_type": "Unknown",
                    "uniprot_id": None,
                    "residues": [{"residue_name": "ALA"}, {"residue_name": "GLY"}],
                }
            ],
        }
    ]

    with pytest.raises(uniprot_matcher.SequenceSearchError, match="blast failed"):
        parallel_blast_search(parsed_data, max_workers=1)

    assert parsed_data[0]["atom_data"][0].get("uniprot_id") is None


def test_legitimate_no_hit_is_persistently_cacheable(monkeypatch: pytest.MonkeyPatch) -> None:
    cache_writes = []
    monkeypatch.setattr(uniprot_matcher, "_cache_get", lambda _key: None)
    monkeypatch.setattr(uniprot_matcher, "_cache_put", lambda key, hit: cache_writes.append((key, hit)))
    monkeypatch.setattr(
        uniprot_matcher,
        "_run_blastp_swissprot_batch",
        lambda queries, **_kwargs: {
            key: uniprot_matcher._no_hit_outcome()
            for key, _sequence, _label in queries
        },
    )
    parsed_data = [
        {
            "file_path": "/tmp/model.cif",
            "pdb_id": "TST1",
            "atom_data": [
                {
                    "chain_id": "A",
                    "unique_chain_id": "TST1:A",
                    "molecule_type": "Unknown",
                    "uniprot_id": None,
                    "residues": [{"residue_name": "ALA"}, {"residue_name": "GLY"}],
                }
            ],
        }
    ]

    parallel_blast_search(parsed_data, max_workers=1)

    assert len(cache_writes) == 1
    assert cache_writes[0][1] == uniprot_matcher._no_hit_outcome()


def test_cache_signature_tracks_result_policies_but_not_chunk_sizes(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    swissprot = tmp_path / "uniprot_sprot.fasta"
    swissprot.write_text(">sp|P12345|TEST\nACDEFGHIK\n", encoding="utf-8")
    monkeypatch.setitem(uniprot_matcher.config, "uniprot_fasta_path", str(swissprot))
    monkeypatch.setitem(uniprot_matcher.config, "blast_db_path", str(tmp_path))
    baseline_config = {
        "max_target_seqs_default": 50,
        "max_hsps": 1,
        "batch_max_sequences": 5000,
        "batch_max_fasta_bytes": 50 * 1024 * 1024,
    }

    def signature(**overrides):
        monkeypatch.setitem(uniprot_matcher.config, "blast", {**baseline_config, **overrides})
        return uniprot_matcher._db_signature()

    baseline = signature()
    assert signature(max_target_seqs_default=51) != baseline
    assert signature(max_hsps=2) != baseline
    assert signature(batch_max_sequences=1, batch_max_fasta_bytes=1024) == baseline

    payload = uniprot_matcher._search_policy_payload()
    assert set(payload) == {"swissprot"}
    assert "thresholds" in payload["swissprot"]
    assert "batch_max_sequences" not in payload["swissprot"]


def test_cache_signature_tracks_every_blast_component_and_reference_manifest(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    fasta = tmp_path / "uniprot_sprot.fasta"
    fasta.write_text(">sp|P11111|TEST\nAAAA\n", encoding="utf-8")
    blast_dir = tmp_path / "blast"
    blast_dir.mkdir()
    for suffix in ("pin", "phr", "psq"):
        (blast_dir / f"uniprot_db.{suffix}").write_bytes(suffix.encode("ascii"))
    monkeypatch.setitem(uniprot_matcher.config, "uniprot_fasta_path", str(fasta))
    monkeypatch.setitem(uniprot_matcher.config, "blast_db_path", str(blast_dir))
    monkeypatch.setitem(uniprot_matcher.config, "reference_manifest_id", "release-a")
    baseline = uniprot_matcher._db_signature()

    (blast_dir / "uniprot_db.psq").write_bytes(b"changed component")
    component_changed = uniprot_matcher._db_signature()
    monkeypatch.setitem(uniprot_matcher.config, "reference_manifest_id", "release-b")

    assert component_changed != baseline
    assert uniprot_matcher._db_signature() != component_changed
    assert uniprot_matcher._search_policy_payload()["swissprot"]["selection_policy"]["version"] == 6


def test_cache_tracks_resolved_executable(tmp_path, monkeypatch):
    first, second = tmp_path / "first", tmp_path / "second"
    for folder in (first, second):
        folder.mkdir()
        command = folder / "blastp.exe"
        command.write_bytes(b"version 1")
        command.chmod(0o755)
    monkeypatch.setitem(uniprot_matcher.config, "blast_db_path", str(tmp_path))
    monkeypatch.setitem(uniprot_matcher.config, "blastp_executable", "blastp.exe")
    monkeypatch.setenv("PATH", str(first))
    baseline = uniprot_matcher._db_signature()
    monkeypatch.setenv("PATH", str(second))
    changed = uniprot_matcher._db_signature()
    assert changed != baseline
    (second / "blastp.exe").write_bytes(b"replacement")
    assert uniprot_matcher._db_signature() != changed


def test_cache_tracks_symlinked_blast_components(tmp_path, monkeypatch, make_symlink):
    target = tmp_path / "sequence-data"
    target.write_bytes(b"original")
    make_symlink(tmp_path / "uniprot_db.psq", target)
    monkeypatch.setitem(uniprot_matcher.config, "blast_db_path", str(tmp_path))
    baseline = uniprot_matcher._db_signature()
    target.write_bytes(b"replacement")
    assert uniprot_matcher._db_signature() != baseline


def _swissprot_row(accession: str, *, pident: float = 100.0, bitscore: float = 250.0) -> str:
    return (
        f"query\tsp|{accession}|TEST\t{pident}\t100\t1\t100\t100\t100\t"
        f"1e-80\t{bitscore}\tsp|{accession}|TEST Synthetic protein"
    )


def test_perfect_swissprot_ties_without_lineage_abstain_across_all_row_orders() -> None:
    rows = [_swissprot_row(accession) for accession in ("P33333", "P22222", "P11111")]
    selected = {
        uniprot_matcher._select_blastp_swissprot_hit(
            "A" * 100,
            list(permutation),
            use_qcovs=True,
        )
        for permutation in itertools.permutations(rows)
    }

    assert selected == {None}


def test_perfect_tie_escape_requires_every_contender_to_be_near_perfect() -> None:
    hit = uniprot_matcher._select_blastp_swissprot_hit(
        "A" * 100,
        [
            _swissprot_row("P11111", pident=100.0, bitscore=250.0),
            _swissprot_row("P22222", pident=99.0, bitscore=249.0),
            _swissprot_row("P33333", pident=98.0, bitscore=248.0),
        ],
        use_qcovs=True,
    )

    assert hit is None


def test_noncanonical_blast_subject_preserves_evidence_without_assigning_uniprot_id(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    upi_hit = BlastHit(
        accession="UPI000012345678",
        reviewed=False,
        bitscore=240.0,
        evalue=1e-70,
        qcov=1.0,
        pident=99.0,
        title="UPI000012345678 Synthetic protein",
    )
    monkeypatch.setattr(uniprot_matcher, "_CACHE_ENABLED", False)
    monkeypatch.setattr(
        uniprot_matcher,
        "_run_blastp_swissprot_batch",
        lambda queries, **_kwargs: {
            key: uniprot_matcher._hit_outcome(upi_hit)
            for key, _sequence, _label in queries
        },
    )
    parsed_data = [
        {
            "file_path": "/tmp/model.cif",
            "pdb_id": "TST1",
            "atom_data": [
                {
                    "chain_id": "A",
                    "unique_chain_id": "TST1:A",
                    "molecule_type": "Unknown",
                    "uniprot_id": None,
                    "residues": [{"residue_name": "ALA"}, {"residue_name": "GLY"}],
                }
            ],
        }
    ]

    parallel_blast_search(parsed_data, max_workers=1)

    chain = parsed_data[0]["atom_data"][0]
    assert chain.get("uniprot_id") is None
    assert chain["annotation_source"] == "blastp_swissprot"
    assert chain["matched_id"] == "UPI000012345678"
    assert chain["representative_accession"] == "UPI000012345678"
    assert chain["annotation_confidence"] == "high"


@pytest.mark.parametrize(
    ("accession", "expected"),
    [
        ("P12345", True),
        ("Q9BYF1", True),
        ("A0A1B2", True),
        ("P12345-2", True),
        ("UPI000012345678", False),
        ("sp|P12345|TEST", False),
        ("prefix-P12345-suffix", False),
    ],
)
def test_uniprotkb_accession_validation_requires_a_complete_accession(
    accession: str,
    expected: bool,
) -> None:
    assert uniprot_matcher._is_uniprotkb_accession(accession) is expected


@pytest.mark.parametrize("limit", [12, 16, 27, 28])
def test_fasta_byte_cap_uses_bytes_given_to_blastp(monkeypatch, limit):
    files = []

    def run(_self, args, *, tool):
        files.append(Path(args[args.index("-query") + 1]).read_bytes())
        Path(args[args.index("-out") + 1]).write_bytes(b"")
        return subprocess.CompletedProcess(args, 0)

    monkeypatch.setattr(uniprot_matcher.SearchProcesses, "run", run)
    monkeypatch.setitem(uniprot_matcher.config, "blast", {"batch_max_fasta_bytes": limit})
    queries = [("a", "AAAA", "first"), ("b", "CCCC", "second"), ("x" * 50, "GGGG", "third")]
    results = uniprot_matcher._run_blastp_swissprot_batch(queries)
    assert [results[key].status for key, _, _ in queries] == ["no_hit"] * 3
    assert files == ([b">q000000\nAAAA\n>q000001\nCCCC\n", b">query\nGGGG\n"] if limit == 28
                     else [b">query\nAAAA\n", b">query\nCCCC\n", b">query\nGGGG\n"])
    assert all(len(data) <= limit for data in files)


def test_single_oversized_fasta_query_aborts_before_launch(monkeypatch):
    monkeypatch.setattr(uniprot_matcher.SearchProcesses, "run", lambda *_a, **_kw: pytest.fail("unexpected launch"))
    monkeypatch.setitem(uniprot_matcher.config, "blast", {"batch_max_fasta_bytes": 12})
    with pytest.raises(uniprot_matcher.SequenceSearchError, match=r"13 bytes.*blast\.batch_max_fasta_bytes"):
        uniprot_matcher._run_blastp_swissprot_batch([("a", "AAAA", "first"), ("b", "CCCCC", "oversized")])
