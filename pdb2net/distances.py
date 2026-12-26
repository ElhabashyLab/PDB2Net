"""Distance-based interaction detection using cKDTree.

This module computes chain–chain interactions by counting nearby atom pairs
within configurable distance thresholds. It supports:
- Protein–Protein interactions: first filter by Cα proximity, then confirm with
  all-atom proximity.
- Nucleic-acid interactions (DNA/RNA/DNA-RNA/Nucleic Acid): use all-atom
  proximity directly.
- Fine-grained interaction labels (e.g., Protein-RNA, DNA-RNA, etc.).

Configuration
-------------
- Distance thresholds are read from `config["distance_thresholds"]`:
  * "ca_radius"         → Cα cutoff for protein–protein prefilter
  * "all_atoms_radius"  → all-atom cutoff for confirmation / NA interactions
- Minimum contact filters are read from `config["interaction_filters"]`.
"""

from __future__ import annotations

import itertools
import math
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
from scipy.spatial import cKDTree

from .config_loader import config
from .contact_atoms import contact_positions, contact_views, count_contacts, search_factor
from .input_contract import InputValidationError

INTERACTION_PIPELINE_VERSION = "pdb2net-distance-classification-v5"
ALLOWED_INTERACTION_TYPES = frozenset(
    {
        "Protein-Protein",
        "Protein-DNA",
        "Protein-RNA",
        "Protein-DNA/RNA",
        "Protein-Nucleic Acid",
        "DNA-DNA",
        "DNA-RNA",
        "DNA-DNA/RNA",
        "RNA-RNA",
        "RNA-DNA/RNA",
        "DNA/RNA-DNA/RNA",
        "Nucleic Acid-Nucleic Acid",
    }
)
DISTANCE_THRESHOLD_RULES = {
    "ca_radius": {"type": "number", "default": 12.0, "minimum": 2.0, "maximum": 30.0},
    "all_atoms_radius": {"type": "number", "default": 5.0, "minimum": 1.0, "maximum": 15.0},
}
INTERACTION_FILTER_RULES = {
    "protein_protein_min_ca_neighbors": {"type": "integer", "default": 10, "minimum": 1, "maximum": 100_000},
    "protein_protein_min_all_atom_contacts": {"type": "integer", "default": 1, "minimum": 1, "maximum": 100_000},
    "protein_nucleic_acid_min_all_atom_contacts": {"type": "integer", "default": 1, "minimum": 1, "maximum": 100_000},
    "nucleic_acid_min_all_atom_contacts": {"type": "integer", "default": 1, "minimum": 1, "maximum": 100_000},
}

def extract_coordinates(chain: Dict[str, Any], extraction_type: str) -> np.ndarray:
    """Extract a fresh coordinate array from a possibly mutable chain.

    Parameters
    ----------
    chain : dict
        Chain dictionary with a 'residues' list where each residue contains an
        'atoms' list of dicts: {"atom_name": str, "coordinates": [x, y, z]}.
    extraction_type : {"ca", "all_atoms"}
        - "ca":    only Cα atoms (chemical CA label where available)
        - "all_atoms": all heavy atoms (coordinates as provided upstream)

    Returns
    -------
    numpy.ndarray, shape (N, 3)
        Extracted coordinates (may be empty with shape (0, 3)).
    """
    if extraction_type not in {"ca", "all_atoms"}:
        return np.empty((0, 3))
    return np.array([p.coordinates for p in contact_positions(chain, extraction_type)]).reshape(-1, 3)


def get_or_create_tree(chain: Dict[str, Any], extraction_type: str) -> Optional[cKDTree]:
    """Build a tree from the current atom positions of a chain.

    Parameters
    ----------
    chain : dict
        Chain dictionary; see `extract_coordinates` for expected structure.
    extraction_type : {"ca", "all_atoms"}
        Coordinate set to build a KD-tree on.

    Returns
    -------
    scipy.spatial.cKDTree | None
        KD-tree instance if there are any coordinates, otherwise None.
    """
    points = extract_coordinates(chain, extraction_type)
    return cKDTree(points) if points.size else None


def count_nearby_atoms(tree_a: Optional[cKDTree], tree_b: Optional[cKDTree], radius: float) -> int:
    """Count nearby atom pairs within a distance threshold.

    Parameters
    ----------
    tree_a : cKDTree | None
        KD-tree for chain A (query target).
    tree_b : cKDTree | None
        KD-tree for chain B (query points).
    radius : float
        Distance cutoff for neighborhood queries.

    Returns
    -------
    int
        Total number of atom–atom pairs within `radius`.
    """
    if not tree_a or not tree_b:
        return 0
    # count_neighbors returns the same pair count without materializing every
    # matching atom index, which can otherwise require quadratic Python memory.
    return int(tree_a.count_neighbors(tree_b, radius))


def determine_interaction_type(mol_type_a: Optional[str], mol_type_b: Optional[str]) -> Optional[str]:
    """Return a fine-grained interaction label for a pair of molecule types.

    Rules
    -----
    - If either type is 'Unknown' → return None (skip).
    - Protein–Protein → "Protein-Protein"
    - Protein–(DNA|RNA|DNA/RNA|Nucleic Acid) → "Protein-<type>" or "Protein-Nucleic Acid"
    - Nucleic-acid pairs:
        DNA-DNA, RNA-RNA, DNA-RNA, DNA-DNA/RNA, RNA-DNA/RNA, DNA/RNA-DNA/RNA
      If either side is the generic 'Nucleic Acid', fall back to:
        "Nucleic Acid-Nucleic Acid"

    Parameters
    ----------
    mol_type_a, mol_type_b : str | None
        Molecule types as assigned upstream.

    Returns
    -------
    str | None
        Canonical label or None if no meaningful interaction type applies.
    """
    a = (mol_type_a or "Unknown").strip()
    b = (mol_type_b or "Unknown").strip()

    if "Unknown" in (a, b):
        return None

    specific_na = {"DNA", "RNA", "DNA/RNA"}
    generic_na = "Nucleic Acid"

    # Protein—Protein
    if a == "Protein" and b == "Protein":
        return "Protein-Protein"

    # Protein—Nucleic Acid variants
    if "Protein" in (a, b):
        other = b if a == "Protein" else a
        if other in specific_na:
            return f"Protein-{other}"
        if other == generic_na:
            return "Protein-Nucleic Acid"
        return None  # unsupported combination

    # Nucleic Acid—Nucleic Acid variants
    if a in specific_na and b in specific_na:
        # Sort for canonical labels independent of order
        order = {"DNA": 0, "RNA": 1, "DNA/RNA": 2}
        pair = "-".join(sorted([a, b], key=lambda x: order.get(x, 3)))
        return pair

    # If either side is only the generic NA, keep it generic
    if generic_na in (a, b) and (a in specific_na | {generic_na}) and (b in specific_na | {generic_na}):
        return "Nucleic Acid-Nucleic Acid"

    return None


def _interaction_filters() -> Dict[str, int]:
    """Return configured minimum contact filters with backward-compatible defaults."""
    filters = config.get("interaction_filters", {})
    if not isinstance(filters, dict):
        filters = {}
    return {
        "protein_protein_min_ca_neighbors": int(filters.get("protein_protein_min_ca_neighbors", 10)),
        "protein_protein_min_all_atom_contacts": int(filters.get("protein_protein_min_all_atom_contacts", 1)),
        "protein_nucleic_acid_min_all_atom_contacts": int(
            filters.get("protein_nucleic_acid_min_all_atom_contacts", 1)
        ),
        "nucleic_acid_min_all_atom_contacts": int(filters.get("nucleic_acid_min_all_atom_contacts", 1)),
    }


def _distance_thresholds() -> Tuple[float, float]:
    thresholds = config["distance_thresholds"]
    return float(thresholds["ca_radius"]), float(thresholds["all_atoms_radius"])


def _required_all_atom_contacts(interaction_type: str, filters: Dict[str, int]) -> int:
    if interaction_type == "Protein-Protein":
        return filters["protein_protein_min_all_atom_contacts"]
    if interaction_type.startswith("Protein-"):
        return filters["protein_nucleic_acid_min_all_atom_contacts"]
    return filters["nucleic_acid_min_all_atom_contacts"]


# Backward-compatible module constants for callers that imported them directly.
RADIUS_CA: float = float(config["distance_thresholds"]["ca_radius"])
RADIUS_ALL_ATOMS: float = float(config["distance_thresholds"]["all_atoms_radius"])


def _spatial_rows(model, views, radius, *, tight):
    """Report one row of possible partners at a time, in input order."""
    selected = [views[c["unique_chain_id"]] for c in model]
    # The largest scale gives a conservative guard for every pair in the group.
    scale = max(radius, max(v.coordinate_scale for v in selected))
    outer = radius + 8 * math.ulp(scale)
    outer += 2 * max(v.placement_error for v in selected)
    mins = np.array([v.mins if len(v.mins) else (math.inf,) * 3 for v in selected])
    maxes = np.array([v.maxes if len(v.maxes) else (-math.inf,) * 3 for v in selected])
    factor = search_factor(max(scale, outer))
    if factor != 1.:
        mins *= factor
        maxes *= factor
        outer *= factor
    for i in range(len(model) - 1):
        gap = np.maximum(mins[i] - maxes[i + 1:], mins[i + 1:] - maxes[i])
        if tight:
            # Minimum distance between the two boxes. Keep the guard strictly
            # outside the contact decision, including for diagonal neighbours.
            np.maximum(gap, 0., out=gap)
            keep = np.einsum("ij,ij->i", gap, gap) <= outer * outer
        else:
            keep = (gap <= outer).all(axis=1)
        yield i, keep


def _share_assembly(left, right):
    return "_memberships" not in left or not left["_memberships"].isdisjoint(right["_memberships"])


def chain_pairs(chains, views=None, radius=None, original_pair_budget=None, *, spatial_budget=None):
    """Yield each pair of distinct author chains within one model and assembly once."""
    unique = {}
    for chain in chains:
        previous = unique.setdefault(chain["unique_chain_id"], chain)
        if (previous.get("model_index", 1), previous["chain_id"]) != (chain.get("model_index", 1), chain["chain_id"]):
            raise InputValidationError("DUPLICATE_CHAIN_IDENTITY", "One chain identity describes different chains or models.")
    models = {}
    for chain in unique.values():
        models.setdefault((chain.get("assembly_id"), chain.get("model_index", 1)), []).append(chain)
    # Validate a shared budget before emitting any pair, even across models.
    tight = spatial_budget is not None
    for (assembly, _), model in models.items():
        limit = spatial_budget if tight else (original_pair_budget if assembly is None else None)
        if limit is None or views is None or (not tight and len(model) * (len(model) - 1) // 2 <= limit):
            continue
        for i, keep in _spatial_rows(model, views, radius, tight=tight):
            # Shared original chains can belong to disjoint selections. Charge
            # a pair only once and only when it can enter the measurement.
            if assembly is None and "_memberships" in model[i]:
                limit -= sum(_share_assembly(model[i], model[i + 1 + j]) for j in np.flatnonzero(keep))
            else:
                limit -= int(np.count_nonzero(keep))
            if limit < 0:
                raise InputValidationError("ASSEMBLY_LIMIT_EXCEEDED", "Too many spatially overlapping chain pairs.")
        if tight:
            spatial_budget = limit
    for (assembly, _), model in models.items():
        budget = original_pair_budget if assembly is None else None
        check = budget is not None and len(model) * (len(model) - 1) // 2 > budget
        if views is None or (len(model) < 64 and not check and spatial_budget is None):
            pairs = itertools.combinations(model, 2)
        else:
            pairs = ((model[i], model[i + 1 + j]) for i, keep in _spatial_rows(
                model, views, radius, tight=tight) for j in np.flatnonzero(keep))
        for left, right in pairs:
            if left["chain_id"] != right["chain_id"] and _share_assembly(left, right):
                yield left, right


def select_interaction(structure, left, right, all_atoms_count, ca_neighbors, *, filters=None):
    """Apply the same annotation-dependent rules to measured or prepared counts."""
    filters = _interaction_filters() if filters is None else filters
    kind = determine_interaction_type(left.get("molecule_type"), right.get("molecule_type"))
    if kind is None or all_atoms_count < _required_all_atom_contacts(kind, filters):
        return None
    if kind == "Protein-Protein" and ca_neighbors < filters["protein_protein_min_ca_neighbors"]:
        return None
    result = {
        "file_path": structure["file_path"],
        "structure_key": str(structure.get("structure_identity", {}).get("key") or left.get("structure_key") or ""),
        "model_index": int(left.get("model_index", 1)),
        "chain_a": left["unique_chain_id"], "chain_b": right["unique_chain_id"],
        "all_atoms_count": int(all_atoms_count), "interaction_type": kind,
    }
    if kind == "Protein-Protein":
        result["ca_neighbors"] = int(ca_neighbors)
    return result


def calculate_distances_with_ckdtree(combined_data: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    """Measure contacts, retaining the raw path's type and C-alpha prefilters."""
    results = []
    for structure in combined_data:
        edges, _views = measure_structure(structure)
        results.extend(edges)
        del _views
    return results


def measure_structure(structure):
    """Measure one input and return its all-atom trees for optional CSV output."""
    radius_ca, radius_all = _distance_thresholds()
    filters = _interaction_filters()
    chains = structure["atom_data"]
    # Construct every all-atom view once. This also validates isolated chains
    # and atoms outside the C-alpha prefilter, including non-finite coordinates.
    atoms, ca = contact_views(chains)
    results = []
    for left, right in chain_pairs(chains, atoms, radius_all, structure.get("_original_pair_budget"),
                                   spatial_budget=structure.get("_spatial_pair_budget")):
        kind = determine_interaction_type(left.get("molecule_type"), right.get("molecule_type"))
        if kind is None:
            continue
        a, b = left["unique_chain_id"], right["unique_chain_id"]
        ca_count = 0
        if kind == "Protein-Protein":
            ca_count = count_contacts(ca[a], ca[b], radius_ca)
            if ca_count < filters["protein_protein_min_ca_neighbors"]:
                continue
        all_count = count_contacts(atoms[a], atoms[b], radius_all)
        edge = select_interaction(structure, left, right, all_count, ca_count, filters=filters)
        if edge is not None:
            results.append(edge)
    return results, atoms
