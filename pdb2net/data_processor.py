"""Lightweight structure processing using Gemmi.

This module extracts per-chain residue and atom information from a Gemmi
Structure object produced earlier in the pipeline. It keeps only non-hydrogen
atoms (excludes H and D) and retains supported protein/DNA/RNA polymers,
including chains without any canonical residue names. The historical residue
allow-list remains available for chains without usable polymer metadata.

Notes
-----
- No molecule typing or naming is inferred here; fields like `molecule_name`,
  `molecule_type`, and `sequence` are intentionally left as placeholders for
  later stages (e.g., UniProt matching).
- Gemmi's polymer role/type and original atom metadata are retained; contact
  selection is shared downstream without altering annotation residue data.
- The function preserves the original data flow and returns a dict with
  `file_path`, `pdb_id`, and `atom_data` (list of chain dicts).
"""

from __future__ import annotations

from dataclasses import dataclass

import gemmi
from typing import Any, Dict, List

from .config_loader import config
from .coordinates import auto_model_position, model_policy
from .atom_metadata import AtomMetadata, atom_key
from .input_contract import InputValidationError
from .residue_types import AMINO_ACIDS, DNA_RESIDUES, POLYMER_MOLECULE_TYPES, RNA_RESIDUES, normalize_residue_name
from .structure_identity import ChainIdentity, StructureIdentity

PARSER_SEMANTICS = (
    "validated-single-document-gemmi-merged-chains-heavy-atoms-no-hydrogen-or-deuterium-v9"
)

# Set of allowed residue names for proteins and nucleic acids.
# This is used to decide whether a chain is considered "valid".
ALLOWED_RESIDUES = AMINO_ACIDS | RNA_RESIDUES | DNA_RESIDUES


@dataclass(slots=True)
class _HeavyAtoms:
    """Keep Gemmi's native atoms in large inputs and materialize only the current record."""
    residue: gemmi.Residue
    model: int
    chain: str
    metadata: AtomMetadata
    count: int

    def __len__(self):
        return self.count

    def __iter__(self):
        for atom in self.residue:
            if atom.element.name not in ("H", "D"):
                yield _atom_record(atom, self.model, self.chain, self.residue, self.metadata)

    def __getitem__(self, index):
        return list(self)[index]


def _atom_record(atom, model, chain, residue, metadata):
    record = {
        "atom_name": atom.name,
        "coordinates": list(atom.pos),
        "altloc": getattr(atom, "altloc", "").replace("\x00", "").strip(),
        "occupancy": getattr(atom, "occ", None),
    }
    if metadata.occupancies or metadata.ca_overrides:
        key = atom_key(model, chain, residue, atom)
        if key in metadata.occupancies:
            record["occupancy"] = metadata.occupancies[key]
        if key in metadata.ca_overrides:
            record["is_ca"] = metadata.ca_overrides[key]
    return record


def process_structure(structure_data: Dict[str, Any]) -> Dict[str, Any]:
    """Extract atom and residue information from a parsed structure.

    Iterates over all models and chains in the Gemmi structure and collects:
    - residues with their residue name, author number/insertion code, and
      non-hydrogen atom coordinates
    - supported polymer chains, or chains with a recognized residue name

    Parameters
    ----------
    structure_data : dict
        Dictionary with keys:
        - 'file_path' (str): original input file path
        - 'pdb_id' (str): PDB identifier (lower/upper case as provided upstream)
        - 'structure' (gemmi.Structure): parsed structure object

    Returns
    -------
    dict
        {
          "file_path": str,
          "pdb_id": str,
          "atom_data": [
            {
              "chain_id": str,
              "unique_chain_id": "PDBID:Chain",
              "molecule_name": "UNKNOWN",
              "molecule_type": "UNKNOWN",
              "sequence": "",
              "is_hetatm": False,
              "residues": [
                {
                  "residue_name": str,
                  "residue_number": int,
                  "atoms": [
                    {"atom_name": str, "coordinates": [x, y, z]}, ...
                  ]
                }, ...
              ]
            }, ...
          ]
        }
    """
    file_path = structure_data["file_path"]
    pdb_id = structure_data["pdb_id"]
    structure: gemmi.Structure = structure_data["structure"]
    metadata = structure_data.get("atom_metadata") or AtomMetadata()
    compact = structure_data.get("compact_atoms", False)
    identity_raw = structure_data.get("structure_identity")
    if isinstance(identity_raw, dict):
        identity = StructureIdentity.from_mapping(identity_raw)
    else:
        identity = StructureIdentity("local", str(pdb_id))

    atom_data: List[Dict[str, Any]] = []
    polymer_types = {
        subchain: entity.polymer_type.name
        for entity in getattr(structure, "entities", []) for subchain in entity.subchains
    }

    policy = model_policy(config)
    models = list(enumerate(structure, 1))
    if policy != "all":
        if policy == "auto":
            position = auto_model_position(structure_data.get("coordinates", ({},))[0])
        else:
            position = 1 if policy == "first" else int(policy)
        if policy.isdigit() and position > len(models):
            raise InputValidationError("MODEL_UNAVAILABLE",
                                       f"Requested model {position} is unavailable. The input has {len(models)} models.")
        models = models[position - 1:position]

    for model_index, model in models:
        serial = getattr(model, "num", model_index)
        for chain in model:
            chain_id = chain.name.strip()
            if not chain_id:
                raise InputValidationError(
                    "MISSING_CHAIN_ID",
                    f"A chain in selected model {model_index} has no identifier. "
                    "Correct the chain identifiers or export the structure again.",
                )
            chain_identity = ChainIdentity(
                structure_key=identity.key,
                structure_display_id=str(pdb_id),
                chain_id=chain_id,
                model_index=model_index,
            )
            unique_chain_id = chain_identity.node_id(include_model=policy not in ("auto", "first"))
            residues: List[Dict[str, Any]] = []
            is_valid_chain = False

            # Collect residues and their heavy-atom coordinates.
            for res in chain:
                original_res_name = res.name.upper()
                res_name = normalize_residue_name(original_res_name)

                if compact:
                    count = sum(atom.element.name not in ("H", "D") for atom in res)
                    atoms = _HeavyAtoms(res, serial, chain.name, metadata, count)
                else:
                    atoms = [_atom_record(atom, serial, chain.name, res, metadata)
                             for atom in res if atom.element.name not in ("H", "D")]

                # Retain supported chains containing only H/D until the
                # eligibility pass can report why they were omitted.
                polymer = res.entity_type == gemmi.EntityType.Polymer
                polymer_type = polymer_types.get(getattr(res, "subchain", ""), "Unknown")
                if ((res_name in ALLOWED_RESIDUES and (atoms or polymer))
                        or (polymer and polymer_type in POLYMER_MOLECULE_TYPES)):
                    is_valid_chain = True
                if atoms:
                    residue_record = {
                        "residue_name": res_name,
                        "residue_number": res.seqid.num,
                        "is_polymer": polymer,
                        "polymer_type": polymer_type,
                        "atoms": atoms,
                    }
                    if getattr(res, "subchain", ""):
                        residue_record["subchain"] = res.subchain
                    if getattr(res, "label_seq", None) is not None:
                        residue_record["label_seq_id"] = res.label_seq
                    insertion_code = getattr(res.seqid, "icode", "").strip()
                    if insertion_code:
                        residue_record["insertion_code"] = insertion_code
                    if original_res_name != res_name:
                        residue_record["original_residue_name"] = original_res_name
                    residues.append(residue_record)

            # Contact selection subsequently excludes unsupported/empty chains.
            if is_valid_chain:
                atom_data.append(
                    {
                        "chain_id": chain_id,
                        "unique_chain_id": unique_chain_id,
                        "chain_identity": chain_identity.as_dict(),
                        "structure_key": identity.key,
                        "structure_display_id": str(pdb_id),
                        "model_index": model_index,
                        "molecule_name": "UNKNOWN",    # filled downstream
                        "molecule_type": "UNKNOWN",    # filled downstream
                        "sequence": "",                # filled downstream (e.g., from PDB FASTA)
                        "is_hetatm": False,            # reserved flag; not inferred here
                        "residues": residues,
                    }
                )

    return {
        "file_path": file_path,
        "pdb_id": pdb_id,
        "atom_data": atom_data,
    }
