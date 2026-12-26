"""Replay the frozen confirmation cohort against Core, without launching a search."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
from pathlib import Path

from Bio import SeqIO

from pdb2net.taxonomy import Taxonomy
from pdb2net.uniprot_matcher import _lineage_resolve, _parse_alignments, _prepare_blast_sequence


def verify(root: Path, *, expected_dir: Path | None = None):
    taxonomy = Taxonomy(root / "stage3/data/taxonomy")
    results = root / "stage4/results"
    if expected_dir is None:
        expected_dir = results / "confirmation"
    search = results / "confirmation_search_complete"
    manifest = json.loads((search / "SUCCESS.json").read_text())
    dataset = (root / "stage4/data/confirmation.json").read_bytes()
    if not manifest["complete"] or hashlib.sha256(dataset).hexdigest() != manifest["dataset_sha256"]:
        raise ValueError("Invalid confirmation cohort")
    queries = json.loads(dataset)
    contexts = {q["qid"]: q for q in queries}
    if len(contexts) != len(queries):
        raise ValueError("Duplicate query in confirmation cohort")
    rows = defaultdict(list)
    searched = set()
    for path in sorted(search.glob("job_*.tsv")):
        metadata = json.loads(path.with_suffix(".json").read_text())
        if metadata["returncode"] or hashlib.sha256(path.read_bytes()).hexdigest() != metadata["output_sha256"]:
            raise ValueError(f"Invalid raw hits in {path.name}")
        batch = set()
        for record in SeqIO.parse(path.with_suffix(".fasta"), "fasta"):
            if record.id in searched or contexts[record.id]["sequence"] != str(record.seq):
                raise ValueError(f"Duplicate or incorrect sequence for {record.id}")
            batch.add(record.id)
            searched.add(record.id)
        # The frozen search also recorded four diagnostic columns after
        # nident. Project only this known format to the strict runtime format.
        extended = ("6 qseqid sseqid pident length qstart qend qlen qcovs evalue "
                    "bitscore stitle nident gaps qseq sseq slen") in metadata.get("command", [])
        with path.open() as stream:
            for line in stream:
                if extended:
                    fields = line.rstrip("\r\n").split("\t")
                    if len(fields) != 16:
                        raise ValueError(f"Bad confirmation row in {path.name}")
                    line = "\t".join(fields[:12])
                key = line.split("\t", 1)[0]
                if key not in batch:
                    raise ValueError(f"Unexpected result for {key}")
                rows[key].append(line)

    observed = {}
    for key, query in contexts.items():
        sequence, eligible = _prepare_blast_sequence({"structure_sequence": query["sequence"]})
        if eligible != (key in searched) or eligible != query["eligible"]:
            raise ValueError(f"Eligibility differs for {key}")
        alignments = _parse_alignments(sequence, rows[key], use_qcovs=True)
        for scenario, source in (("natural", query["native_taxid"]), ("source_missing", None)):
            if not eligible:
                observed[key, scenario] = ("", "ineligible")
                continue
            outcome = _lineage_resolve(sequence, alignments, source_taxid=int(source) if source else None, taxonomy=taxonomy)
            observed[key, scenario] = (outcome.hit.accession if outcome.hit else "", outcome.reason)

    # Reference decisions and scoring labels are used only after all predictions.
    counts = defaultdict(Counter)
    with (expected_dir / "decisions_all.tsv").open() as stream:
        for record in csv.DictReader(stream, delimiter="\t"):
            if record["variant"] != "lineage_resolve":
                continue
            key, scenario = record["qid"], record["scenario"]
            actual = observed.pop((key, scenario), None)
            if actual is None:
                raise ValueError(f"Unexpected or duplicate decision for {key} ({scenario})")
            expected = (record["assigned"], record["reason"].split(";")[0])
            if actual != expected:
                raise ValueError(f"{key} ({scenario}) expected {expected}, got {actual}")
            group = counts[scenario]
            group["verified"] += 1
            if record["trustworthy_label"] == "True":
                group["n"] += 1
                group["accepted"] += bool(actual[0])
                group["evidence_correct"] += record["evidence_correct"] == "True"
    if observed or len(contexts) != manifest["total_queries"] or len(searched) != manifest["all_eligible_queries_searched"]:
        raise ValueError("Incomplete replay")
    missing = {"natural", "source_missing"}
    with (expected_dir / "precision.tsv").open() as stream:
        for score in csv.DictReader(stream, delimiter="\t"):
            if score["variant"] == "lineage_resolve":
                scenario = score["scenario"]
                if scenario not in missing:
                    raise ValueError(f"Unexpected or duplicate score for {scenario}")
                missing.remove(scenario)
                group = counts[scenario]
                if any(group[k] != int(score[k]) for k in ("n", "accepted", "evidence_correct")):
                    raise ValueError("Scored cohort differs")
    if missing:
        raise ValueError(f"Missing scores for {sorted(missing)}")
    print(json.dumps({"taxonomy_sha256": taxonomy.generation, "searched": len(searched), **counts}, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("benchmark_root", type=Path)
    parser.add_argument("--expected-dir", type=Path, help="Frozen decisions_all.tsv and precision.tsv for the policy under test.")
    args = parser.parse_args()
    verify(args.benchmark_root, expected_dir=args.expected_dir)
