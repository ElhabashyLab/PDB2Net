"""A replay must cover every decision and both scored scenarios."""
import hashlib
import json
from types import SimpleNamespace

import pytest

from scripts import verify_lineage


def test_replay_checks_decision_and_score_coverage(tmp_path, monkeypatch):
    monkeypatch.setattr(verify_lineage, "Taxonomy", lambda _: SimpleNamespace(generation="test"))
    stage = tmp_path / "stage4"
    search = stage / "results/confirmation_search_complete"
    results = stage / "results/confirmation"
    for directory in (search, results, stage / "data"):
        directory.mkdir(parents=True)
    query = [{"qid": "q1", "sequence": "XXX", "eligible": False, "native_taxid": None}]
    data = json.dumps(query).encode()
    (stage / "data/confirmation.json").write_bytes(data)
    (search / "SUCCESS.json").write_text(json.dumps({
        "complete": True, "dataset_sha256": hashlib.sha256(data).hexdigest(),
        "total_queries": 1, "all_eligible_queries_searched": 0,
    }))
    decisions = results / "decisions_all.tsv"
    precision = results / "precision.tsv"
    head = "variant\tqid\tscenario\tassigned\treason\ttrustworthy_label\tevidence_correct\n"
    d1, d2 = [f"lineage_resolve\tq1\t{s}\t\tineligible\tTrue\tFalse\n" for s in ("natural", "source_missing")]
    scores = "variant\tscenario\tn\taccepted\tevidence_correct\n"
    s1, s2 = [f"lineage_resolve\t{s}\t1\t0\t0\n" for s in ("natural", "source_missing")]
    decisions.write_text(head + d1 + d2)
    precision.write_text(scores + s1 + s2)
    verify_lineage.verify(tmp_path)
    # A new policy can have separate expectations for the same frozen inputs.
    expected = tmp_path / "policy"
    expected.mkdir()
    (expected / decisions.name).write_text(head + d1 + d2)
    (expected / precision.name).write_text(scores + s1 + s2)
    decisions.write_text(head)
    precision.write_text(scores)
    verify_lineage.verify(tmp_path, expected_dir=expected)
    (expected / decisions.name).write_text(head + d1 + d2.replace("ineligible", "baseline_abstention"))
    with pytest.raises(ValueError, match="expected"):
        verify_lineage.verify(tmp_path, expected_dir=expected)
    decisions.write_text(head + d1 + d2)
    for rows in ("", s1, s2, s1 + s1 + s2, s1 + s2.replace("source_missing", "other")):
        precision.write_text(scores + rows)
        with pytest.raises(ValueError, match="score"):
            verify_lineage.verify(tmp_path)
    precision.write_text(scores + s1 + s2)
    for rows in (d1, d2, d1 + d2 + d2, d1 + d2.replace("q1", "q2")):
        decisions.write_text(head + rows)
        with pytest.raises(ValueError, match="decision|Incomplete replay"):
            verify_lineage.verify(tmp_path)
