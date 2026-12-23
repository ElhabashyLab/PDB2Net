"""One polymer/occupancy selection and logical-pair rule for counts and CSV."""

from __future__ import annotations

from collections import OrderedDict
from copy import copy
from dataclasses import dataclass
from fractions import Fraction
import math
from typing import Any, Iterator

import numpy as np
from scipy.spatial import cKDTree

from .input_contract import InputValidationError


CONTACT_POLYMER_TYPES = {"PeptideL", "PeptideD", "CyclicPseudoPeptide", "Dna", "Rna", "DnaRnaHybrid"}
SiteKey = tuple[str, str, str]


class OccupancyAudit:
    """Count input atom positions during the existing contact-eligibility pass."""

    def __init__(self):
        self.models: dict[int, list[int]] = {}  # considered, finite negative
        self.examples: list[str] = []

    def record_example(self, chain, residue, atom):
        if len(self.examples) >= 10:
            return

        def label(value):
            text = " ".join(str(value).split())
            return text if len(text) <= 32 else text[:29] + "..."

        self.examples.append(
            f"model {chain.get('model_index', 1)}, chain {label(chain.get('chain_id', '?'))}, "
            f"residue {label(residue.get('residue_number', '?'))}"
            f"{label(residue.get('insertion_code', ''))} {label(residue.get('residue_name', '?'))}, "
            f"atom {label(atom.get('atom_name', '?'))}"
            + (f" altloc {label(atom['altloc'])}" if atom.get('altloc') else "")
        )

    def finish(self, filename: str) -> list[dict[str, str]]:
        for model, (considered, negative) in self.models.items():
            # Exactly 2% is accepted; avoid rounded percentages at the boundary.
            if negative * 50 > considered:
                raise InputValidationError(
                    "INVALID_ATOM_OCCUPANCY",
                    f"{filename}: model {model} has {negative}/{considered} contact-relevant "
                    f"atom positions with negative occupancy ({100 * negative / considered:.4g}%), "
                    "exceeding the 2% limit.",
                )
        negative = sum(counts[1] for counts in self.models.values())
        if not negative:
            return []
        maximum = max(100 * bad / total for total, bad in self.models.values() if total)
        message = (
            f"{filename}: excluded {negative} atom positions with negative occupancy from contacts; "
            f"largest affected-model fraction {maximum:.4g}% (limit 2%). "
            "Contacts involving these positions are omitted. Examples: " + "; ".join(self.examples)
        )
        if negative > len(self.examples):
            message += f"; {negative - len(self.examples)} further excluded positions not listed."
        return [{"code": "NEGATIVE_OCCUPANCY_ATOMS_SKIPPED", "message": message}]


@dataclass(frozen=True, slots=True)
class Position:
    site: SiteKey
    residue: str
    atom_name: str
    altloc: str
    original_residue: str
    coordinates: tuple[float, float, float]

    @property
    def order(self):
        return self.residue, self.original_residue, self.atom_name, self.altloc, self.coordinates


def contact_positions(
    chain: dict[str, Any], extraction_type: str = "all_atoms", *, occupancy_audit: OccupancyAudit | None = None,
) -> Iterator[Position]:
    """Keep raw residue data intact; omit only positions outside contact scope."""
    seen: dict[tuple[SiteKey, str, str], tuple[float, float, float]] = {}
    counts = (occupancy_audit.models.setdefault(chain.get("model_index", 1), [0, 0])
              if occupancy_audit is not None else None)
    for index, residue in enumerate(chain.get("residues", [])):
        if not residue.get("is_polymer", True):
            continue
        kind = residue.get("polymer_type")
        if kind not in (None, "", "Unknown") and kind not in CONTACT_POLYMER_TYPES:
            continue
        number = residue.get("residue_number", f"internal-{index}")
        insertion = str(residue.get("insertion_code") or "")
        name = str(residue.get("residue_name") or "?")
        original = str(residue.get("original_residue_name") or name)
        for atom in residue.get("atoms", []):
            occupancy = atom.get("occupancy")
            if occupancy is not None:
                if not isinstance(occupancy, (int, float)) or not math.isfinite(occupancy):
                    raise InputValidationError(
                        "INVALID_ATOM_OCCUPANCY", "A polymer contact atom has invalid occupancy."
                    )
                if occupancy == 0:
                    continue
            if counts is not None:
                counts[0] += 1
            if occupancy is not None and occupancy < 0:
                if counts is not None:
                    counts[1] += 1
                    occupancy_audit.record_example(chain, residue, atom)
                elif not chain.get("_negative_occupancy_checked", False):
                    # Direct low-level callers cannot bypass the per-model gate.
                    raise InputValidationError(
                        "INVALID_ATOM_OCCUPANCY", "Negative occupancy requires structure-level validation."
                    )
                continue
            atom_name = str(atom.get("atom_name") or "")
            if extraction_type == "ca" and atom_name != "CA":
                continue
            if number is None or not atom_name:
                raise InputValidationError("AMBIGUOUS_ATOM_IDENTITY", "A contact atom has no usable residue/atom identity.")
            site = str(number), insertion, atom_name
            altloc = str(atom.get("altloc") or "")
            coordinates = tuple(float(value) for value in atom["coordinates"])
            identity = site, original, altloc
            previous = seen.get(identity)
            if previous is not None:
                if previous != coordinates:
                    raise InputValidationError(
                        "AMBIGUOUS_ATOM_IDENTITY", "Different contact positions share the same atom and alternative-location identity."
                    )
                continue
            seen[identity] = coordinates
            yield Position(site, f"{residue.get('residue_number', '?')}{insertion}:{name}",
                           atom_name, altloc, original, coordinates)


class _IndexedPositions:
    """One coordinate array per chain, with labels shared by identical site lists."""
    __slots__ = ("labels", "coordinates")

    def __init__(self, labels, coordinates):
        self.labels = labels
        self.coordinates = coordinates

    def __len__(self):
        return len(self.labels)

    def __getitem__(self, index):
        if isinstance(index, slice):
            return [self[i] for i in range(*index.indices(len(self)))]
        site, residue, altloc, original = self.labels[index]
        return Position(site, residue, site[2], altloc, original, tuple(self.coordinates[index].tolist()))


class ContactView:
    def __init__(self, chain, extraction_type="all_atoms", *, positions=None, templates=None):
        if positions is None:
            positions = list(contact_positions(chain, extraction_type))
        self._index(np.array([p.coordinates for p in positions], dtype=float).reshape(-1, 3))
        if templates is not None:
            labels = tuple((p.site, p.residue, p.altloc, p.original_residue) for p in positions)
            shared = templates.get(labels)
            if shared is None:
                shared = templates[labels] = (labels, self._groups(positions))
            self.positions = _IndexedPositions(shared[0], self.coordinates)
            self.groups = shared[1]
        else:
            self.positions = positions
            self.groups = self._groups(positions)
        self.has_alternatives = len(self.groups) != len(positions)

    def _index(self, coordinates):
        self.coordinates = coordinates
        self.tree = cKDTree(coordinates) if len(coordinates) else None
        self.mins = self.tree.mins if self.tree is not None else ()
        self.maxes = self.tree.maxes if self.tree is not None else ()
        self.coordinate_scale = max(abs(min(self.mins)), abs(max(self.maxes))) if len(coordinates) else 0.

    @staticmethod
    def _groups(positions):
        groups: dict[SiteKey, list[int]] = {}
        for index, position in enumerate(positions):
            groups.setdefault(position.site, []).append(index)
        return groups


def _transform(coordinates, operation):
    # Match Gemmi's order of operations without rounding intermediate points.
    rotation, translation = operation
    x, y, z = coordinates.T
    return np.column_stack([((x * row[0] + y * row[1]) + z * row[2]) + offset
                            for row, offset in zip(rotation, translation)])


class _PlacementCache:
    """One structure's search trees, bounded by both copy count and actual positions."""

    MAX_VIEWS = 48
    MAX_POSITIONS = 250_000

    def __init__(self):
        self.views = OrderedDict()
        self.size = 0

    def get(self, template, operation):
        key = template, operation
        if key in self.views:
            self.views.move_to_end(key)
            return self.views[key]
        # Share only the site labels and groups of the exact source selection.
        view = copy(template)
        view._index(_transform(template.coordinates, operation))
        view.positions = _IndexedPositions(template.positions.labels, view.coordinates)
        size = len(view.coordinates)
        if size <= self.MAX_POSITIONS:
            while len(self.views) >= self.MAX_VIEWS or self.size + size > self.MAX_POSITIONS:
                self.size -= len(self.views.popitem(last=False)[1].coordinates)
            self.views[key] = view
            self.size += size
        return view


class _PlacedView:
    """Keep the tight box for each copy until a pair needs its actual tree."""
    __slots__ = ("template", "operation", "cache", "mins", "maxes", "coordinate_scale")

    def __init__(self, template, residues, cache):
        self.template = template
        self.operation = residues.rotation, residues.translation
        self.cache = cache
        points = _transform(template.coordinates, self.operation)
        if not np.isfinite(points).all():
            raise InputValidationError("INVALID_ASSEMBLY", "Non-finite transformed atom coordinates.")
        self.mins = points.min(axis=0)
        self.maxes = points.max(axis=0)
        self.coordinate_scale = max(abs(min(self.mins)), abs(max(self.maxes)))


def _resolve(view):
    if isinstance(view, _PlacedView):
        return view.cache.get(view.template, view.operation)
    return view


def contact_views(chains, *, prepare=False):
    """Build both searches in one pass. Sharing is scoped to one structure."""
    from .coordinates import PlacedResidues

    atoms, ca = {}, {}
    sources = {}
    placed = None
    templates = {} if len(chains) >= 64 or any("assembly_id" in c for c in chains) else None
    for chain in chains:
        key = chain["unique_chain_id"]
        residues = chain.get("residues")
        if isinstance(residues, PlacedResidues):
            if placed is None:
                placed = _PlacementCache()
            # All selections are already live in this input. The dictionary
            # is local to this pass and keyed by the exact source list.
            source_id = id(residues.source)
            if source_id not in sources:
                positions = list(contact_positions(dict(chain, residues=residues.source)))
                sources[source_id] = (
                    ContactView(chain, positions=positions, templates=templates),
                    ContactView(chain, positions=[p for p in positions if p.atom_name == "CA"], templates=templates),
                )
            heavy, alpha = sources[source_id]
            atoms[key] = _PlacedView(heavy, residues, placed)
            if prepare or (chain.get("molecule_type") or "").strip() == "Protein":
                ca[key] = _PlacedView(alpha, residues, placed) if alpha.tree is not None else alpha
            if prepare:
                chain.pop("residues")
            continue
        positions = list(contact_positions(chain))
        atoms[key] = ContactView(chain, positions=positions, templates=templates)
        if prepare or (chain.get("molecule_type") or "").strip() == "Protein":
            ca[key] = ContactView(chain, positions=[p for p in positions if p.atom_name == "CA"], templates=templates)
        if prepare:
            # Sequence and residue counts have already been extracted.
            chain.pop("residues", None)
    return atoms, ca


def _radius_bounds(left: ContactView, right: ContactView, radius: float):
    # Enclose float conversion/subtraction and the three-dimensional tree
    # comparison. This guard selects candidates; it is NOT a contact tolerance.
    guard = 8 * math.ulp(max(left.coordinate_scale, right.coordinate_scale, radius))
    return max(0., radius - guard), radius + guard, guard


def _separated(left: ContactView, right: ContactView, outer: float) -> bool:
    # Only reject when an entire axis lies outside the guarded search radius.
    return any(left.mins[i] - right.maxes[i] > outer or right.mins[i] - left.maxes[i] > outer
               for i in range(3))


def _candidate_sites(left: ContactView, right: ContactView, outer: float):
    """Prune empty sites with one counts-only search, without building any pair lists."""
    if len(right.groups) == 1:
        return right.groups.keys()
    counts = left.tree.query_ball_point(right.coordinates, outer, return_length=True)
    if counts.all():
        return right.groups.keys()
    return {right.positions[i].site for i in np.flatnonzero(counts)}


def _contact_distance(a, b, radius: float, guard: float):
    distance = math.dist(a, b)
    if abs(distance - radius) <= guard:
        # Only the numerical boundary shell needs exact arithmetic. Interpret
        # parsed coordinates by their shortest round-trip decimal spelling,
        # preserving ordinary PDB/mmCIF decimals without widening the cutoff.
        squared = sum((Fraction(str(x)) - Fraction(str(y))) ** 2 for x, y in zip(a, b))
        if squared > Fraction(str(radius)) ** 2:
            return None
        return min(radius, math.sqrt(float(squared)))
    return distance if distance < radius else None


def count_contacts(left: ContactView | _PlacedView, right: ContactView | _PlacedView, radius: float) -> int:
    left, right = _resolve(left), _resolve(right)
    if left.tree is None or right.tree is None:
        return 0
    inner, outer, guard = _radius_bounds(left, right, radius)
    if _separated(left, right, outer):
        return 0
    if not left.has_alternatives and not right.has_alternatives:
        inside, candidates = map(int, left.tree.count_neighbors(right.tree, [inner, outer]))
        if inside == candidates:
            return inside
        # Enumerate only points with neighbours in the thin boundary shell,
        # never the full chain-pair contact set.
        inner_counts = left.tree.query_ball_point(right.coordinates, inner, return_length=True)
        outer_counts = left.tree.query_ball_point(right.coordinates, outer, return_length=True)
        # Use the same point-query traversal for both the baseline and shell;
        # its rounding at the artificial inner boundary can differ from the
        # dual-tree traversal above.
        inside = int(np.sum(inner_counts))
        for index in np.flatnonzero(outer_counts != inner_counts):
            point = right.coordinates[index]
            shell = set(left.tree.query_ball_point(point, outer)) - set(left.tree.query_ball_point(point, inner))
            inside += sum(_contact_distance(left.coordinates[i], point, radius, guard) is not None for i in shell)
        return inside
    total = 0
    for site in _candidate_sites(left, right, outer):
        neighbours: set[SiteKey] = set()
        for index in right.groups[site]:
            point = right.coordinates[index]
            neighbours.update(left.positions[i].site for i in left.tree.query_ball_point(point, outer)
                              if _contact_distance(left.coordinates[i], point, radius, guard) is not None)
        total += len(neighbours)
    return total


def unique_contacts(left: ContactView | _PlacedView, right: ContactView | _PlacedView, radius: float, *, budget=None):
    """Yield one minimum-distance witness per site pair, bounded by one right site."""
    left, right = _resolve(left), _resolve(right)
    if left.tree is None or right.tree is None:
        return
    inner, outer, guard = _radius_bounds(left, right, radius)
    if _separated(left, right, outer):
        return
    maximum_left_positions = max(map(len, left.groups.values())) if budget is not None else 1
    for site_b in sorted(_candidate_sites(left, right, outer)):
        minima: dict[SiteKey, tuple[float, Position, Position]] = {}
        indices_b = right.groups[site_b]
        for index_b in indices_b:
            if budget is not None:
                size = int(left.tree.query_ball_point(right.coordinates[index_b], inner, return_length=True))
                # A site has at most this many positions. This lower bound
                # uses only guaranteed interior contacts and never charges
                # duplicate positions as CSV rows. Check before allocation.
                budget.ensure_rows_available((size + maximum_left_positions - 1) // maximum_left_positions)
            atom_b = right.positions[index_b]
            for index_a in left.tree.query_ball_point(right.coordinates[index_b], outer):
                atom_a = left.positions[index_a]
                distance = _contact_distance(atom_a.coordinates, atom_b.coordinates, radius, guard)
                if distance is None:
                    continue
                previous = minima.get(atom_a.site)
                if previous is None:
                    if budget is not None:
                        budget.ensure_rows_available(len(minima) + 1)
                    minima[atom_a.site] = distance, atom_a, atom_b
                else:
                    old_distance, old_a, old_b = previous
                    if (distance, atom_a.order, atom_b.order) < (
                        old_distance, old_a.order, old_b.order
                    ):
                        minima[atom_a.site] = distance, atom_a, atom_b
        for site_a in sorted(minima):
            distance, atom_a, atom_b = minima[site_a]
            yield atom_a, atom_b, distance
