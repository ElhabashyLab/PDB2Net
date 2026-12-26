"""Shared residue constants and lightweight classification helpers."""

from __future__ import annotations

from collections.abc import Mapping
from typing import Iterable, Iterator


AMINO_ACIDS = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS",
    "ILE", "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP",
    "TYR", "VAL", "SEC", "PYL",
}

DNA_RESIDUES = {"DA", "DT", "DG", "DC", "DI"}
RNA_RESIDUES = {"A", "U", "G", "C", "I"}
NUCLEIC_ACID_TYPES = {"Nucleic Acid", "DNA", "RNA", "DNA/RNA"}
POLYMER_MOLECULE_TYPES = {
    "PeptideL": "Protein", "PeptideD": "Protein", "CyclicPseudoPeptide": "Protein",
    "Dna": "DNA", "Rna": "RNA", "DnaRnaHybrid": "DNA/RNA",
}

MODIFIED_RESIDUES_3TO3 = {
    "MSE": "MET",
    "SEP": "SER",
    "TPO": "THR",
    "PTR": "TYR",
    "CSO": "CYS",
    "HYP": "PRO",
}


def normalize_residue_name(name: object) -> str:
    """Return an uppercase residue code with common modified residues normalized."""
    residue = str(name or "").strip().upper()
    return MODIFIED_RESIDUES_3TO3.get(residue, residue)


def _length_unit(name, kind):
    if kind in (None, "", "Unknown"):
        if name in AMINO_ACIDS:
            return "aa"
        if name in DNA_RESIDUES or name in RNA_RESIDUES:
            return "nt"
    elif kind in POLYMER_MOLECULE_TYPES:
        return "aa" if POLYMER_MOLECULE_TYPES[kind] == "Protein" else "nt"
    return None


def observed_positions(residues: Iterable[object]) -> Iterator[tuple[str | None, str | None]]:
    """Yield one normalized name and length unit per observed position in one chain.

    A missing name denotes conflicting identities. All source records,
    including alternative atoms, remain intact for contact measurement.
    """
    subchains = {}
    for index, residue in enumerate(residues):
        if not isinstance(residue, Mapping):
            residue = {"residue_name": residue}
        if residue.get("is_polymer") is False:
            continue
        subchain = residue.get("subchain")
        label = residue.get("label_seq_id")
        number = residue.get("residue_number")
        kind = residue.get("polymer_type")
        author = (number, residue.get("insertion_code") or "") if number is not None else None
        # Untyped legacy lists without polymer metadata count each entry.
        if not subchain and label is None and kind not in POLYMER_MOLECULE_TYPES:
            author = None
        subchains.setdefault(subchain, []).append((label, author, index, residue))

    for entries in subchains.values():
        # A usable label sequence must cover the subchain and never collapse
        # different author positions (including insertions) onto one label.
        authors = {}
        numbered = all(type(label) is int and label > 0 and authors.setdefault(label, author) == author
                       for label, author, _, _ in entries)
        positions = {}
        for label, author, index, residue in entries:
            site = label if numbered else author or index
            name = normalize_residue_name(residue.get("residue_name") or residue.get("resname"))
            unit = _length_unit(name, residue.get("polymer_type"))
            if site in positions:
                previous, old_unit = positions[site]
                if name != previous:
                    name = None
                unit = unit or old_unit
            positions[site] = name, unit
        # PDB author numbers need not increase. Keep the first observed
        # order unless a reliable mmCIF sequence index supplies the order.
        for site in sorted(positions) if numbered else positions:
            yield positions[site]


def count_polymer_lengths(residue_names: Iterable[object]) -> tuple[int, int]:
    """Count observed amino-acid and nucleotide positions, independent of occupancy."""
    aa_count = nt_count = 0
    for _, unit in observed_positions(residue_names):
        if unit == "aa":
            aa_count += 1
        elif unit == "nt":
            nt_count += 1
    return aa_count, nt_count
