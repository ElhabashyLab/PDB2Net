"""Preserve sparse occupancy and C-alpha metadata alongside Gemmi atoms."""

from __future__ import annotations

from dataclasses import dataclass, field
import math
from pathlib import Path
import re
from typing import Iterator

import gemmi

from .input_contract import InputValidationError


def cif_category(block: gemmi.cif.Block, prefix: str) -> dict:
    """Gemmi preserves tag suffix spelling. Fold only field names, never values."""
    return {key.lower(): column for key, column in block.get_mmcif_category(prefix).items()}


AtomKey = tuple[int, str, int | None, str, str, str, str]


@dataclass(slots=True)
class AtomMetadata:
    occupancies: dict[AtomKey, float | None] = field(default_factory=dict)
    ca_overrides: dict[AtomKey, bool] = field(default_factory=dict)
    label_fallbacks: int = 0


def atom_key(model_number: int, chain: str, residue, atom) -> AtomKey:
    return (model_number, chain.strip(), residue.seqid.num, residue.seqid.icode.strip(),
            residue.name, atom.name, atom.altloc.replace("\x00", "").strip())


def _pdb_number(value: str) -> int | None:
    """Read a PDB residue number, including the hybrid-36 form Gemmi accepts."""
    stripped = value.strip()
    if not stripped:
        return None
    if stripped[0] in "-+0123456789":
        return int(stripped)
    width = len(value)
    offset = -10 if stripped[0].isupper() else 16
    return int(stripped, 36) + offset * 36 ** (width - 1) + 10 ** width


def _override(token: str) -> tuple[bool, float | None]:
    number = gemmi.cif.as_number(token) if token else None
    needed = (number is None or not math.isfinite(number)
              or (number != 0 and (abs(number) < 1e-37 or abs(number) > 1e38)))
    return needed, number


def _pdb_records(text: str) -> Iterator[tuple[AtomKey, float | None]]:
    model = 1
    for line in text.splitlines():
        if line.startswith("MODEL "):
            model = int(line[10:14].strip() or "0")
        elif line.startswith(("ATOM  ", "HETATM")):
            needed, number = _override(line[54:60].strip())
            if not needed:
                continue
            # PDB permits Gemmi's two-character chain extension in columns 21–22.
            key = (model, line[20:22].strip(), _pdb_number(line[22:26]), line[26:27].strip(),
                   line[17:20].strip(), line[12:16].strip(), line[16:17].strip())
            yield key, number


def read_mmcif_atoms(block: gemmi.cif.Block, source: bytes, start=0, end=None) -> gemmi.Structure:
    """Keep invalid Cartesian values nonfinite until contact eligibility is known."""
    if block.find_values("_atom_site.id"):
        # Gemmi returns NaN for nulls, invalid numbers and overflows. Guard
        # two spellings it accepts as finite and retain CIF uncertainties.
        unusual = any(source.find(marker, start, end) >= 0 for marker in (b"+-", b"()", b")e", b")E"))
        for axis in "xyz":
            column = block.find_values("_atom_site.Cartn_" + axis)
            if not column:
                raise InputValidationError("INVALID_ATOM_COORDINATES", "The mmCIF atom table lacks a Cartesian coordinate column.")
            if unusual:
                for i, token in enumerate(column):
                    if token.startswith("+-") or token.endswith("()"):
                        column[i] = "?"
                    elif "(" in token and not token.endswith(")"):
                        # CIF permits a standard uncertainty before the exponent.
                        match = re.fullmatch(
                            r"([+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+))\([0-9]+\)([eE][+-]?[0-9]+)", token
                        )
                        if match:
                            column[i] = match[1] + match[2]
    return gemmi.make_structure_from_block(block)


def _cif_records(block: gemmi.cif.Block, metadata: AtomMetadata) -> Iterator[tuple[AtomKey, float | None]]:
    # Column views avoid copying the entire atom_site table into Python.
    names = ["occupancy", "Cartn_x", "pdbx_PDB_model_num", "pdbx_PDB_ins_code", "label_alt_id"]
    names += [prefix + field for prefix in ("auth_", "label_")
              for field in ("asym_id", "seq_id", "comp_id", "atom_id")]
    columns = {name: block.find_values("_atom_site." + name) for name in names}

    def value(name: str, index: int, fallback: str = "") -> str:
        column = columns[name]
        return column.str(index) if column else fallback

    occupancies = columns["occupancy"]
    labels, authors = columns["label_atom_id"], columns["auth_atom_id"]
    for index in range(len(columns["Cartn_x"])):
        needed, occupancy = _override(occupancies.str(index) if occupancies else "")
        # Gemmi retains the author name when present. Only a disagreement
        # about C-alpha membership needs extra storage, never a second atom table.
        label = labels.str(index) if labels else ""
        name = authors.str(index) if authors else ""
        if name and (not label or label.isspace()):
            metadata.label_fallbacks += 1
            label = name
        different_ca = name and (label == "CA") != (name == "CA")
        if not needed and not different_ca:
            continue
        def author(name: str) -> str:
            return value("auth_" + name, index) or value("label_" + name, index)

        number = author("seq_id") or value("label_seq_id", index)
        seqid = gemmi.SeqId(number) if number else None
        # SeqId's string constructor lowercases suffixes; the mmCIF reader
        # preserves their source case. Do not use the constructor's icode.
        suffix = number[-1] if seqid and seqid.icode.strip() else ""
        insertion = value("pdbx_PDB_ins_code", index).strip() or suffix
        key = (int(value("pdbx_PDB_model_num", index, "1") or "0"), author("asym_id").strip(),
               seqid.num if seqid else None, insertion, author("comp_id"), author("atom_id"),
               value("label_alt_id", index).strip())
        if different_ca:
            metadata.ca_overrides[key] = label == "CA"
        if needed:
            yield key, occupancy


def add_occupancy_records(overrides, records, file_path):
    try:
        for key, number in records:
            if key in overrides:
                raise ValueError("duplicate atom metadata")
            overrides[key] = number
    except (ValueError, RuntimeError, IndexError) as exc:
        raise InputValidationError(
            "AMBIGUOUS_ATOM_IDENTITY",
            f"Cannot associate atom metadata unambiguously: {Path(file_path).name}",
        ) from exc


def atom_metadata(structure: gemmi.Structure, *, text: str, block, file_path: str, metadata=None) -> AtomMetadata:
    """Associate exceptions by stable atom identity after merging chain parts.

    Normal numeric occupancies stay on Gemmi atoms. Sparse overrides avoid a
    second complete Python atom table for ordinary deposited structures.
    NaN marks invalid source text; contact selection diagnoses it when relevant.
    """
    if metadata is None:
        metadata = AtomMetadata()
        records = _cif_records(block, metadata) if block is not None else _pdb_records(text)
        add_occupancy_records(metadata.occupancies, records, file_path)
    overrides, ca = metadata.occupancies, metadata.ca_overrides
    try:
        if overrides or ca:
            seen: set[AtomKey] = set()
            for model in structure:
                for chain in model:
                    for residue in chain:
                        for atom in residue:
                            key = atom_key(model.num, chain.name, residue, atom)
                            if key in overrides or key in ca:
                                if key in seen:
                                    raise ValueError("ambiguous atom metadata")
                                seen.add(key)
            if not (overrides.keys() <= seen and ca.keys() <= seen):
                raise ValueError("unmatched atom metadata")
    except (ValueError, RuntimeError, IndexError) as exc:
        raise InputValidationError(
            "AMBIGUOUS_ATOM_IDENTITY",
            f"Cannot associate atom metadata unambiguously: {Path(file_path).name}",
        ) from exc
    return metadata
