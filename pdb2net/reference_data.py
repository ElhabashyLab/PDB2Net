"""Cached loaders for external reference data files."""

from __future__ import annotations

import csv
from array import array
from functools import lru_cache
import os
import re
from typing import Dict, List, Optional


def _split_structure_chain_token(token: str) -> tuple[str, str] | None:
    """Split FASTA tokens for legacy and extended IDs at the final underscore."""
    if "_" not in token:
        return None
    structure_id, chain_id = token.rsplit("_", 1)
    if not structure_id or not chain_id:
        return None
    return structure_id, chain_id


@lru_cache(maxsize=None)
def load_valid_pdb_ids(pdb_fasta_path: str) -> set[str]:
    """Load all uppercase PDB IDs observed in a pdb_seqres-style FASTA."""
    valid_pdb_ids: set[str] = set()
    with open(pdb_fasta_path, "r", encoding="utf-8") as handle:
        for line in handle:
            if not line.startswith(">"):
                continue

            token = line.split()[0][1:]
            parsed = _split_structure_chain_token(token)
            if parsed:
                valid_pdb_ids.add(parsed[0].upper())

    return valid_pdb_ids


@lru_cache(maxsize=None)
def load_pdb_fasta(pdb_fasta_path: str) -> Dict[str, Dict[str, str]]:
    """Parse pdb_seqres.txt-like FASTA and return per-chain info/sequences."""
    pdb_sequences: Dict[str, Dict[str, str]] = {}
    with open(pdb_fasta_path, "r", encoding="utf-8", errors="ignore") as handle:
        current_key: Optional[str] = None
        current_seq: List[str] = []
        for line in handle:
            if line.startswith(">"):
                if current_key and current_seq:
                    pdb_sequences[current_key]["sequence"] = "".join(current_seq)

                parts = line.split()
                fasta_header = parts[0][1:]
                parsed = _split_structure_chain_token(fasta_header)
                if parsed:
                    pdb_id, chain_id = parsed
                    formatted_key = f"{pdb_id.lower()}_{chain_id}"
                    pdb_sequences[formatted_key] = {"info": " ".join(parts[1:]), "sequence": ""}
                    current_key = formatted_key
                    current_seq = []
                else:
                    current_key = None
                    current_seq = []
            elif current_key is not None:
                current_seq.append(line.strip())

        if current_key and current_seq:
            pdb_sequences[current_key]["sequence"] = "".join(current_seq)

    return pdb_sequences


class _ReferenceLines:
    """Avoid rescanning an immutable file for every batch of an offline export."""

    def __init__(self, path: str, kind: str):
        self.path = path
        self.kind = kind
        self.errors = "strict" if kind == "uniprot" else "ignore"
        self.scanned = False
        self.indexed = False
        self.offsets = None

    def _index(self):
        import numpy as np

        # One key hash and byte offset per record. These stay in this process.
        # Readers always compare the full identifier, including on hash collisions.
        hashes = array("q")
        position = 0
        with open(self.path, "rb") as source:
            offsets = array("I" if os.fstat(source.fileno()).st_size < 2**32 else "Q")
            for raw in source:
                start = position
                position += len(raw)
                # The normal text/CSV reader also supports old Mac files and
                # quoted, possibly multiline rows. Keep those on that path.
                if b"\r" in raw.rstrip(b"\r\n") or (self.kind == "sifts" and b'"' in raw):
                    return None
                if self.kind == "uniprot":
                    if raw[0] != ord(">"):
                        if not start:
                            raise ValueError("This FASTA file does not start with a header.")
                        continue
                    key = _uniprot_title_key(raw[1:].decode("utf-8").rstrip())
                elif self.kind == "pdb":
                    if raw[0] != ord(">") and raw[0] < 128:
                        continue
                    # Match the streaming reader even when it ignores an invalid prefix.
                    line = raw.decode("utf-8", "ignore")
                    if not line.startswith(">"):
                        continue
                    token = line.split(None, 1)[0][1:]
                    parsed = _split_structure_chain_token(token)
                    if not parsed:
                        continue
                    key = parsed[0].lower()
                else:
                    key = raw.partition(b"\t")[0].decode("utf-8", "ignore").strip().lower()
                    if key.startswith("#") or key == "pdb":
                        key = None  # Include headers in their original order.
                hashes.append(hash(key))
                offsets.append(start)
        keys = np.asarray(hashes)
        order = keys.argsort()
        return keys[order], np.asarray(offsets)[order]

    def selected(self, wanted: set[str] | None):
        # A typical one-batch job streams once and allocates no index.
        if wanted is not None and self.scanned and not self.indexed:
            self.offsets = self._index()
            self.indexed = True
        if wanted is None or self.offsets is None:
            with open(self.path, encoding="utf-8", errors=self.errors) as source:
                yield from source
            self.scanned = True
            return
        keys, offsets = self.offsets
        wanted_hashes = {hash(key) for key in wanted}
        if self.kind == "sifts":
            wanted_hashes.add(hash(None))  # Keep headers.
        positions = []
        for key in wanted_hashes:
            positions.extend(offsets[keys.searchsorted(key):keys.searchsorted(key, "right")])
        with open(self.path, "rb") as source:
            for offset in sorted(positions):
                source.seek(int(offset))
                yield source.readline().decode("utf-8", self.errors)


@lru_cache(maxsize=3)
def _reference_lines(path: str, kind: str) -> _ReferenceLines:
    return _ReferenceLines(path, kind)


@lru_cache(maxsize=4)
def load_pdb_fasta_headers(
    pdb_fasta_path: str,
    pdb_ids: tuple[str, ...] | None = None,
) -> Dict[str, Dict[str, str]]:
    """Return per-chain header metadata without retaining reference sequences.

    Molecule classification only consumes the FASTA header text. Keeping a
    dedicated lightweight lookup prevents every web job from holding the full
    PDB SEQRES sequence corpus in memory unnecessarily.
    """
    pdb_headers: Dict[str, Dict[str, str]] = {}
    wanted_ids = {value.lower() for value in pdb_ids} if pdb_ids is not None else None
    for line in _reference_lines(pdb_fasta_path, "pdb").selected(wanted_ids):
        if not line.startswith(">"):
            continue
        parsed = _split_structure_chain_token(line.split(None, 1)[0][1:])
        if not parsed:
            continue
        pdb_id, chain_id = parsed
        if wanted_ids is not None and pdb_id.lower() not in wanted_ids:
            continue
        formatted_key = f"{pdb_id.lower()}_{chain_id}"
        pdb_headers[formatted_key] = {"info": " ".join(line.split()[1:])}
    return pdb_headers


_UNIPROT_ACCESSION_RE = re.compile(
    r"^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})(?:-[0-9]+)?$"
)


def is_uniprot_accession(value: object) -> bool:
    """Return whether a complete UniProtKB accession (including isoforms) was supplied."""
    return _UNIPROT_ACCESSION_RE.fullmatch(str(value or "").strip().upper()) is not None


def uniprot_key(accession: str) -> str:
    """Fold only complete UniProt accessions for lookup, preserving isoform suffixes."""
    if accession.isupper() or not accession.isascii():
        return accession
    upper = accession.upper()
    return upper if _UNIPROT_ACCESSION_RE.fullmatch(upper) else accession


@lru_cache(maxsize=4)
def load_sifts_segments(
    tsv_path: str, pdb_ids: tuple[str, ...] | None = None,
) -> Dict[str, tuple[Dict[str, str], ...]]:
    """Keep all segments of the requested structures, or all structures by default."""
    wanted = {pdb_id.lower() for pdb_id in pdb_ids} if pdb_ids is not None else None
    segments: Dict[str, List[Dict[str, str]]] = {}
    header: list[str] | None = None
    lines = _reference_lines(tsv_path, "sifts").selected(wanted)
    for row in csv.reader(lines, delimiter="\t"):
        if not row or len(row) < 3:
            continue
        pdb_id = row[0].strip().lower()
        if pdb_id == "pdb" or pdb_id.startswith("#"):
            if pdb_id.lstrip("#").strip() == "pdb" and row[1].strip().lower() == "chain":
                header = [value.strip().lstrip("#").strip().lower() for value in row]
                continue
            if pdb_id.startswith("#"):
                continue
        if wanted is not None and pdb_id not in wanted:
            continue
        cleaned = [value.strip() for value in row]
        chain = cleaned[1]
        uniprot_id = uniprot_key(cleaned[2])
        if not pdb_id or not chain or not is_uniprot_accession(uniprot_id):
            continue
        key = f"{pdb_id}_{chain}"
        if header is None:
            names = [
                "pdb",
                "chain",
                "sp_primary",
                "res_beg",
                "res_end",
                "pdb_beg",
                "pdb_end",
                "sp_beg",
                "sp_end",
            ]
        else:
            names = header
        segment = {
            names[index] if index < len(names) and names[index] else f"column_{index + 1}": value
            for index, value in enumerate(cleaned)
        }
        segment["pdb"] = pdb_id
        segment["chain"] = chain
        segment["accession"] = uniprot_id
        segments.setdefault(key, []).append(segment)

    result: Dict[str, tuple[Dict[str, str], ...]] = {}
    for key, values in segments.items():
        unique = {
            tuple(sorted(segment.items())): segment
            for segment in values
        }
        result[key] = tuple(unique[item] for item in sorted(unique))
    return result


@lru_cache(maxsize=4)
def load_sifts_mapping(tsv_path: str, pdb_ids: tuple[str, ...] | None = None) -> Dict[str, str]:
    """Compatibility view containing only unambiguous chain mappings."""
    pdb_to_uniprot: Dict[str, str] = {}
    segments_by_chain = load_sifts_segments(tsv_path) if pdb_ids is None else load_sifts_segments(tsv_path, pdb_ids)
    for key, segments in segments_by_chain.items():
        accessions = {segment["accession"] for segment in segments}
        if len(accessions) == 1:
            pdb_to_uniprot[key] = next(iter(accessions))

    return pdb_to_uniprot


def _uniprot_title_key(title: str) -> str:
    record_id = title.split(None, 1)[0] if title else ""
    fields = record_id.split("|", 2)
    return uniprot_key(fields[1] if len(fields) > 1 else record_id)


@lru_cache(maxsize=4)
def load_uniprot_names(
    fasta_path: str, accessions: tuple[str, ...] | None = None,
) -> Dict[str, str]:
    """Read FASTA display names for a selection or the full reference."""
    wanted = {uniprot_key(key) for key in accessions} if accessions is not None else None
    uniprot_names: Dict[str, str] = {}
    lines = _reference_lines(fasta_path, "uniprot").selected(wanted)
    for index, line in enumerate(lines):
        if line[0] != ">":
            if index == 0:
                raise ValueError("This FASTA file does not start with a header.")
            continue
        title = line[1:].rstrip()
        accession = _uniprot_title_key(title)
        if wanted is None or accession in wanted:
            uniprot_names[accession] = title.split(" ", 1)[-1]
    return uniprot_names
