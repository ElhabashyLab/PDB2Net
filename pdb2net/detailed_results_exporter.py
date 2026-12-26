"""Bounded detailed atom-interaction CSV export utilities.

Detailed interaction tables can be substantially larger than the network
artifacts they accompany.  Rows are therefore serialized incrementally and
published atomically instead of being accumulated in a DataFrame.
"""

from __future__ import annotations

import csv
from contextlib import ExitStack, contextmanager
from dataclasses import dataclass
import io
from itertools import groupby
from operator import itemgetter
import os
from pathlib import Path
import shutil
from typing import Any, BinaryIO, Dict, List, Sequence

from .artifact_names import portable_artifact_stem
from .contact_atoms import ContactView, iter_contact_rows
from .csv_text import csv_cell
from .input_contract import InputValidationError

DETAILED_INTERACTION_COLUMNS = (
    "PDB_ID",
    "Chain_A",
    "Residue_A",
    "Atom_A",
    "Chain_B",
    "Residue_B",
    "Atom_B",
    "Distance",
    "UniProt_A",
    "UniProt_B",
    "Interaction_Type",
)
DETAILED_INTERACTION_FILENAME_SUFFIX = "_detailed_interactions"


_WRITE_BUFFER_BYTES = 1024 * 1024


def _residue_cell(number: str, insertion: str, label: str) -> str:
    if insertion and not (len(insertion) == 1 and insertion.isascii() and insertion.isalpha()):
        # Stored labels concatenate the original number and insertion. Keep
        # the suffix intact even if the insertion or name contains a colon.
        suffix = label[len(number) + len(insertion):]
        code = insertion.replace("\\", "\\\\").replace("[", "\\[").replace("]", "\\]")
        label = f"{number}[{code}]{suffix}"
    return csv_cell(label)


class _TableLimit(InputValidationError):
    """Only errors from the CSV budget can be treated as optional."""


@dataclass
class DetailedInteractionBudget:
    """Cumulative detailed-export budget shared by every structure in a run."""

    max_rows: int | None = None
    max_bytes: int | None = None
    min_free_bytes: int | None = None
    rows: int = 0
    bytes: int = 0
    skipped: list[dict] | None = None

    @contextmanager
    def table_group(self, label):
        """Only optional tables may be omitted. One input's variants commit together."""
        before = self.rows, self.bytes
        try:
            yield
        except _TableLimit as exc:
            if self.skipped is None:
                raise
            self.rows, self.bytes = before
            self.skipped.append({"output_type": "detailed_interactions", "name": portable_artifact_stem(label),
                                 "reason": exc.code.lower()})

    def report_skips(self, generated, skipped, warnings):
        if not self.skipped:
            return
        if not generated["network_files"] and not generated["interaction_csv_files"]:
            raise InputValidationError(self.skipped[0]["reason"].upper(),
                                       "The contact table exceeded the configured limit and no other output was produced.")
        skipped.extend(self.skipped)
        for item in self.skipped:
            unit = "row" if item["reason"] == "detailed_interaction_row_limit_exceeded" else "byte"
            warnings.append({"code": item["reason"].upper(), "output": item["name"],
                             "message": f"Atom-contact CSV omitted for {item['name']} because of the job's {unit} limit."})

    def ensure_rows_available(self, additional_rows: int) -> None:
        """Fail before materializing a neighbour list that cannot fit."""
        if additional_rows < 0:
            raise ValueError("additional_rows must not be negative")
        if self.max_rows is not None and self.rows + additional_rows > self.max_rows:
            raise _TableLimit(
                "DETAILED_INTERACTION_ROW_LIMIT_EXCEEDED",
                (
                    "Detailed interaction export exceeds the configured per-run "
                    f"limit of {self.max_rows} rows."
                ),
            )

    def reserve(self, serialized_bytes: int, *, rows: int = 0) -> None:
        """Reserve exact serialized bytes and data rows before buffering them."""
        if serialized_bytes < 0 or rows < 0:
            raise ValueError("Detailed interaction reservations must not be negative")
        self.ensure_rows_available(rows)
        if self.max_bytes is not None and self.bytes + serialized_bytes > self.max_bytes:
            raise _TableLimit(
                "DETAILED_INTERACTION_BYTE_LIMIT_EXCEEDED",
                (
                    "Detailed interaction export exceeds the configured per-run "
                    f"limit of {self.max_bytes} bytes."
                ),
            )
        self.rows += rows
        self.bytes += serialized_bytes

    def ensure_storage_available(self, path: Path, pending_bytes: int) -> None:
        """Keep the configured free-space reserve before each bounded write."""
        if self.min_free_bytes is None:
            return
        try:
            free_bytes = shutil.disk_usage(path).free
        except OSError as exc:
            raise InputValidationError(
                "DETAILED_INTERACTION_STORAGE_RESERVE_LOW",
                "Free space for detailed interaction export could not be determined.",
            ) from exc
        if free_bytes - pending_bytes < self.min_free_bytes:
            raise InputValidationError(
                "DETAILED_INTERACTION_STORAGE_RESERVE_LOW",
                (
                    "Detailed interaction export would cross the configured "
                    f"free-space reserve of {self.min_free_bytes} bytes."
                ),
            )

    def as_dict(self, *, enabled: bool = True) -> dict[str, int | bool | None]:
        return {
            "enabled": enabled,
            "rows": self.rows,
            "bytes": self.bytes,
            "max_rows": self.max_rows,
            "max_bytes": self.max_bytes,
            "min_free_bytes": self.min_free_bytes,
        }


class _AtomicBoundedCsvWriter:
    def __init__(self, output_file: Path, budget: DetailedInteractionBudget) -> None:
        self.output_file = output_file
        self.budget = budget
        self.temporary_file = output_file.with_name(
            f".{output_file.name}.{os.getpid()}.tmp"
        )
        self._handle: BinaryIO | None = None
        self._buffer = bytearray()
        self._row = io.StringIO(newline="")
        # CRLF makes the writer quote fields containing either CR or LF.
        self._writer = csv.writer(self._row, lineterminator="\r\n")

    def __enter__(self) -> "_AtomicBoundedCsvWriter":
        if self.output_file.exists() or self.output_file.is_symlink():
            raise FileExistsError(
                f"Detailed interaction output already exists: {self.output_file}"
            )
        try:
            self._handle = self.temporary_file.open("xb")
            self.write(DETAILED_INTERACTION_COLUMNS, rows=0)
        except Exception:
            self._abort()
            raise
        return self

    def write(self, values: Sequence[object], *, rows: int = 1) -> None:
        self._row.seek(0)
        self._row.truncate()
        self._writer.writerow(values)
        # Keep the existing LF record separator and count only emitted bytes.
        payload = (self._row.getvalue()[:-2] + "\n").encode("utf-8")
        self.budget.reserve(len(payload), rows=rows)
        if self._buffer and len(self._buffer) + len(payload) > _WRITE_BUFFER_BYTES:
            self._flush()
        self._buffer.extend(payload)
        if len(self._buffer) >= _WRITE_BUFFER_BYTES:
            self._flush()

    def _flush(self) -> None:
        if not self._buffer:
            return
        if self._handle is None:
            raise RuntimeError("Detailed CSV writer is not open")
        self.budget.ensure_storage_available(self.output_file.parent, len(self._buffer))
        self._handle.write(self._buffer)
        self._buffer.clear()

    def __exit__(self, exc_type, exc, traceback) -> bool:
        if exc_type is not None:
            self._abort()
            return False
        try:
            self._flush()
            if self._handle is None:
                raise RuntimeError("Detailed CSV writer is not open")
            self._handle.flush()
            os.fsync(self._handle.fileno())
            self._handle.close()
            self._handle = None
            os.replace(self.temporary_file, self.output_file)
            try:
                directory = os.open(self.output_file.parent, os.O_RDONLY)
            except OSError:
                directory = None
            if directory is not None:
                try:
                    os.fsync(directory)
                finally:
                    os.close(directory)
        except Exception:
            self._abort()
            raise
        return False

    def _abort(self) -> None:
        if self._handle is not None:
            try:
                self._handle.close()
            except OSError:
                pass
            self._handle = None
        try:
            self.temporary_file.unlink(missing_ok=True)
        except OSError:
            pass


def export_detailed_interactions(
    structure_data: Dict[str, Any],
    interactions: List[Dict[str, Any]],
    run_output_path: str,
    *,
    budget: DetailedInteractionBudget | None = None,
    contact_rows=None,
    contact_views=None,
) -> DetailedInteractionBudget:
    """Write one bounded per-structure detailed interaction table."""
    pdb_id = structure_data["pdb_id"]
    atom_data = structure_data["atom_data"]

    from .config_loader import config

    radius = float(config["distance_thresholds"]["all_atoms_radius"])
    include_models = str(config.get("structure_model_policy", "auto")).strip().lower() not in ("auto", "first")
    active_budget = budget or DetailedInteractionBudget()

    chains_by_unique_id = {
        str(chain.get("unique_chain_id") or chain["chain_id"]): chain for chain in atom_data
    }

    output_root = Path(run_output_path)
    output_root.mkdir(parents=True, exist_ok=True)
    accepted = {(str(edge["chain_a"]), str(edge["chain_b"])): edge for edge in interactions}

    def measured_rows():
        views = {} if contact_views is None else contact_views
        for a, b in accepted:
            if a not in chains_by_unique_id or b not in chains_by_unique_id:
                continue
            for key in (a, b):
                if key not in views:
                    views[key] = ContactView(chains_by_unique_id[key])
            yield from iter_contact_rows(views, a, b, radius, budget=active_budget)

    variants = structure_data.get("variants") or [{"label": pdb_id, "id": None}]
    rows = measured_rows() if contact_rows is None else contact_rows
    # Route each candidate once, even when several assemblies share a contact.
    # Do not repeat gigabytes of failed writes for each remaining input.
    if active_budget.skipped and active_budget.skipped[-1]["reason"] == "detailed_interaction_byte_limit_exceeded":
        active_budget.skipped.append(dict(active_budget.skipped[-1], name=portable_artifact_stem(pdb_id)))
        return active_budget
    with active_budget.table_group(pdb_id), ExitStack() as stack:
        if active_budget.max_rows is not None:
            total = 0
            for (a, b), edge in accepted.items():
                copies = 1
                if len(variants) > 1:
                    copies = len(chains_by_unique_id[a]["_memberships"] & chains_by_unique_id[b]["_memberships"])
                total += edge.get("all_atoms_count", 0) * copies
            active_budget.ensure_rows_available(total)
        writers = {}
        for variant in variants:
            stem = portable_artifact_stem(variant["label"] + DETAILED_INTERACTION_FILENAME_SUFFIX)
            writers[variant["id"]] = stack.enter_context(_AtomicBoundedCsvWriter(output_root / f"{stem}.csv", active_budget))
        if contact_rows is not None and active_budget.skipped is not None:
            # Only a stream opened after header checks needs its remaining
            # rows validated when a byte overflow would otherwise be optional.
            def finish_validation(_type, error, _traceback):
                if isinstance(error, _TableLimit):
                    for _ in rows:
                        pass
            stack.push(finish_validation)
        pdb_cell = csv_cell(pdb_id)
        # Contact streams are ordered by pair. Encode shared text and select
        # destination tables once per pair while streaming individual rows.
        for pair, contacts in groupby(rows, key=itemgetter(0, 1)):
            edge = accepted.get(pair)
            if edge is None:
                continue
            a, b = pair
            left, right = chains_by_unique_id[a], chains_by_unique_id[b]
            chain_a = csv_cell(a if include_models else str(left.get("chain_id") or ""))
            chain_b = csv_cell(b if include_models else str(right.get("chain_id") or ""))
            uniprot_a = csv_cell(left.get("uniprot_id", "UNKNOWN"))
            uniprot_b = csv_cell(right.get("uniprot_id", "UNKNOWN"))
            interaction = csv_cell(edge.get("interaction_type", "AA"))
            destinations = writers.values()
            if len(writers) > 1:
                destinations = [writers[key] for key in left["_memberships"] & right["_memberships"]]
            for row in contacts:
                values = (
                    pdb_cell, chain_a, _residue_cell(row[2], row[3], row[4]), csv_cell(row[5]),
                    chain_b, _residue_cell(row[6], row[7], row[8]), csv_cell(row[9]), round(row[10], 2),
                    uniprot_a, uniprot_b, interaction,
                )
                for writer in destinations:
                    writer.write(values)
    return active_budget
