"""One polymer/occupancy selection and logical-pair rule for counts and CSV."""

from __future__ import annotations

from collections import OrderedDict
from copy import copy
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
import math
import sys
from typing import Any, Iterator

import numpy as np
from scipy.spatial import cKDTree

from .input_contract import InputValidationError


CONTACT_POLYMER_TYPES = {"PeptideL", "PeptideD", "CyclicPseudoPeptide", "Dna", "Rna", "DnaRnaHybrid"}
SiteKey = tuple[str, str, str]
PLACEMENT_CHECK_SCALE = sys.float_info.max / 8


class OccupancyAudit:
    """Count input atom positions during the existing contact-eligibility pass."""

    def __init__(self):
        self.models: dict[int, list[int]] = {}  # considered, finite negative
        self.examples: list[str] = []
        self.check_placements = False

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
    ca_positions: list[Position] | None = None,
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
            # Keep the author site for grouping and CSV. Both C-alpha paths
            # follow the chemical label when mmCIF names disagree.
            is_ca = atom.get("is_ca", atom_name == "CA")
            if extraction_type == "ca" and not is_ca:
                continue
            if number is None or not atom_name:
                raise InputValidationError("AMBIGUOUS_ATOM_IDENTITY", "A contact atom has no usable residue/atom identity.")
            site = str(number), insertion, atom_name
            altloc = str(atom.get("altloc") or "")
            coordinates = tuple(float(value) for value in atom["coordinates"])
            if len(coordinates) != 3 or not all(map(math.isfinite, coordinates)):
                raise InputValidationError(
                    "INVALID_ATOM_COORDINATES", "A polymer contact atom has missing or invalid X, Y or Z coordinates."
                )
            if occupancy_audit is not None and (abs(coordinates[0]) > PLACEMENT_CHECK_SCALE
                    or abs(coordinates[1]) > PLACEMENT_CHECK_SCALE or abs(coordinates[2]) > PLACEMENT_CHECK_SCALE):
                occupancy_audit.check_placements = True
            identity = site, original, altloc
            previous = seen.get(identity)
            if previous is not None:
                if previous != coordinates:
                    raise InputValidationError(
                        "AMBIGUOUS_ATOM_IDENTITY", "Different contact positions share the same atom and alternative-location identity."
                    )
                continue
            seen[identity] = coordinates
            position = Position(site, f"{residue.get('residue_number', '?')}{insertion}:{name}",
                                atom_name, altloc, original, coordinates)
            if ca_positions is not None and is_ca:
                ca_positions.append(position)
            yield position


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
    operation = None
    placement_error = 0.
    reuse = None

    def __init__(self, chain, extraction_type="all_atoms", *, positions=None, templates=None):
        if positions is None:
            from .coordinates import PlacedResidues

            residues = chain.get("residues")
            if isinstance(residues, PlacedResidues):
                source = ContactView(dict(chain, residues=residues.source), extraction_type, templates={})
                self._place(source, (residues.rotation, residues.translation))
                return
            positions = list(contact_positions(chain, extraction_type))
        self.token = object()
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

    def _place(self, template, operation):
        self.template = template
        self.operation = operation
        self.reuse = None
        self._index(_transform(template.coordinates, operation))
        self.placement_error = _placement_error(template, operation, self.coordinate_scale)
        self.positions = _IndexedPositions(template.positions.labels, self.coordinates)
        self.groups = template.groups
        self.has_alternatives = template.has_alternatives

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
    return np.column_stack([((x * float(row[0]) + y * float(row[1])) + z * float(row[2])) + float(offset)
                            for row, offset in zip(rotation, translation)])


def _placement_error(template, operation, scale):
    # A large offset may cancel almost the entire source coordinate. Bound the
    # rounding of three products and three additions on the input scale too.
    return 32 * math.ulp(max(scale, template.coordinate_scale, *(abs(float(x)) for x in operation[1])))


@lru_cache(maxsize=256)
def _is_rigid(rotation):
    # The parser also accepts rounded operators. Only an exact isometry
    # preserves every source distance, including one right at the cutoff.
    rows = [tuple(Fraction(str(x)) for x in row) for row in rotation]
    return all(sum(x * y for x, y in zip(row, rows[j])) == (i == j)
               for i, row in enumerate(rows) for j in range(i + 1))


class _PairCache:
    """Bounded reuse of ordered source pairs during one structure's measurement."""

    MAX_PAIRS = 4096
    MAX_ROWS = 16384

    def __init__(self):
        self.counts = {}
        self.rows = {}
        self.row_count = 0


class _PlacementCache:
    """One structure's search trees, bounded by both copy count and actual positions."""

    MAX_VIEWS = 48
    MAX_POSITIONS = 250_000

    def __init__(self):
        self.views = OrderedDict()
        self.size = 0

    def get(self, template, operation):
        # A cached view retains its operation. Its identity is stable for the
        # lifetime of the entry and avoids hashing twelve fractions per lookup.
        key = template, id(operation)
        if key in self.views:
            self.views.move_to_end(key)
            return self.views[key]
        # Share only the site labels and groups of the exact source selection.
        view = copy(template)
        view._place(template, operation)
        size = len(view.coordinates)
        if size <= self.MAX_POSITIONS:
            while len(self.views) >= self.MAX_VIEWS or self.size + size > self.MAX_POSITIONS:
                self.size -= len(self.views.popitem(last=False)[1].coordinates)
            self.views[key] = view
            self.size += size
        return view


class _PlacedView:
    """Keep the tight box for each copy until a pair needs its actual tree."""
    __slots__ = ("template", "operation", "cache", "mins", "maxes", "coordinate_scale", "placement_error")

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
        self.placement_error = _placement_error(template, self.operation, self.coordinate_scale)


def _resolve(view):
    if isinstance(view, _PlacedView):
        return view.cache.get(view.template, view.operation)
    return view


def contact_views(chains, *, prepare=False):
    """Build both searches in one pass. Sharing is scoped to one structure."""
    from .coordinates import PlacedResidues

    atoms, ca = {}, {}
    sources = {}
    copied = {id(r.source) for c in chains if isinstance(r := c.get("residues"), PlacedResidues)}
    if copied:
        placed = _PlacementCache()
        reuse = _PairCache()
    templates = {} if copied or len(chains) >= 64 or any("assembly_id" in c for c in chains) else None
    for chain in chains:
        key = chain["unique_chain_id"]
        residues = chain.get("residues")
        is_copy = isinstance(residues, PlacedResidues)
        source = residues.source if is_copy else residues
        needs_ca = prepare or (chain.get("molecule_type") or "").strip() == "Protein"
        # The source list is shared only for the exact selection in this pass.
        source_id = (id(source), chain.get("model_index", 1), chain.get("_negative_occupancy_checked", False))
        if source_id in sources:
            heavy, alpha = sources[source_id]
            heavy.reuse = alpha.reuse = reuse
        else:
            ca_positions = [] if needs_ca or id(source) in copied else None
            original = dict(chain, residues=source) if is_copy else chain
            positions = list(contact_positions(original, ca_positions=ca_positions))
            heavy = ContactView(chain, positions=positions, templates=templates)
            if ca_positions is not None:
                alpha = ContactView(chain, positions=ca_positions, templates=templates)
            if id(source) in copied:
                sources[source_id] = heavy, alpha
        if is_copy:
            if residues.streamed:
                heavy = _PlacedView(heavy, residues, placed)
                if needs_ca and alpha.tree is not None:
                    alpha = _PlacedView(alpha, residues, placed)
            else:
                operation = residues.rotation, residues.translation
                heavy = placed.get(heavy, operation)
                if needs_ca:
                    alpha = placed.get(alpha, operation)
        atoms[key] = heavy
        if needs_ca:
            ca[key] = alpha
        if prepare:
            # Sequence and residue counts have already been extracted.
            chain.pop("residues", None)
    return atoms, ca


def _radius_bounds(left: ContactView, right: ContactView, radius: float):
    # Enclose float conversion/subtraction and the three-dimensional tree
    # comparison. This guard selects candidates; it is NOT a contact tolerance.
    guard = 8 * math.ulp(max(left.coordinate_scale, right.coordinate_scale, radius))
    guard += left.placement_error + right.placement_error
    return max(0., radius - guard), radius + guard, guard


def _separated(left: ContactView, right: ContactView, outer: float) -> bool:
    # Only reject when an entire axis lies outside the guarded search radius.
    return any(float(left.mins[i]) - float(right.maxes[i]) > outer
               or float(right.mins[i]) - float(left.maxes[i]) > outer
               for i in range(3))


def _label(positions, index):
    if isinstance(positions, _IndexedPositions):
        site, residue, _, _ = positions.labels[index]
        return site, residue
    atom = positions[index]
    return atom.site, atom.residue


_SAFE_SQUARED_SCALE = math.sqrt(sys.float_info.max / 16)


def search_factor(scale):
    """Leave rounding headroom for the three squared differences of up to 2 * scale."""
    return math.ldexp(1., -math.frexp(scale)[1]) if scale > _SAFE_SQUARED_SCALE else 1.


def _candidate_search(left, right, outer):
    # Squaring a 3D separation of up to twice the scale per axis can
    # overflow the tree even for finite input. Scale only the index search.
    factor = search_factor(max(left.coordinate_scale, right.coordinate_scale, outer))
    if factor != 1.:
        return cKDTree(left.coordinates * factor), right.coordinates * factor, outer * factor
    return left.tree, right.coordinates, outer


def _candidate_sites(tree, points, right, outer):
    """Prune empty sites with one counts-only search, without building any pair lists."""
    if len(right.groups) == 1:
        return right.groups.keys()
    counts = tree.query_ball_point(points, outer, return_length=True)
    if counts.all():
        return right.groups.keys()
    return {_label(right.positions, i)[0] for i in np.flatnonzero(counts)}


def _exact_point(view, index):
    if view.operation is None:
        return tuple(Fraction(str(x)) for x in view.coordinates[index])
    coords = _exact_point(view.template, index)
    rotation, translation = view.operation
    return tuple(sum(Fraction(str(x)) * y for x, y in zip(row, coords)) + Fraction(str(offset))
                 for row, offset in zip(rotation, translation))


def _contact_distance(left, i, right, j, radius, guard):
    distance = math.dist(left.coordinates[i].tolist(), right.coordinates[j].tolist())
    if abs(distance - radius) <= guard:
        # Reconstruct only boundary candidates, before placement rounding.
        squared = sum((x - y) ** 2 for x, y in zip(_exact_point(left, i), _exact_point(right, j)))
        if squared > Fraction(str(radius)) ** 2:
            return None
        return min(radius, math.sqrt(float(squared)))
    return distance if distance < radius else None


def _measurement_pair(left, right, radius):
    if left.operation is not None and left.operation == right.operation and _is_rigid(left.operation[0]):
        left, right = left.template, right.template
    else:
        left, right = _resolve(left), _resolve(right)
    if left.reuse is not None and left.reuse is right.reuse:
        # Tokens distinguish independent models, selections and atom views.
        # They do not keep the coordinate arrays alive.
        return left, right, left.reuse, (left.token, right.token, radius)
    return left, right, None, None


def count_contacts(left: ContactView | _PlacedView, right: ContactView | _PlacedView, radius: float) -> int:
    left, right, cache, key = _measurement_pair(left, right, radius)
    if cache is not None and key in cache.counts:
        return cache.counts[key]
    count = _count_contacts(left, right, radius)
    if cache is not None and len(cache.counts) < cache.MAX_PAIRS:
        cache.counts[key] = count
    return count


def _count_contacts(left, right, radius):
    if left.tree is None or right.tree is None:
        return 0
    inner, outer, guard = _radius_bounds(left, right, radius)
    if _separated(left, right, outer):
        return 0
    if inner > 0 and not left.has_alternatives and not right.has_alternatives:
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
            inside += sum(_contact_distance(left, i, right, index, radius, guard) is not None for i in shell)
        return inside
    total = 0
    tree, points, search_radius = _candidate_search(left, right, outer)
    for site in _candidate_sites(tree, points, right, search_radius):
        neighbours: set[SiteKey] = set()
        for index in right.groups[site]:
            neighbours.update(_label(left.positions, i)[0] for i in tree.query_ball_point(points[index], search_radius)
                              if _contact_distance(left, i, right, index, radius, guard) is not None)
        total += len(neighbours)
    return total


def unique_contacts(left: ContactView | _PlacedView, right: ContactView | _PlacedView, radius: float, *, budget=None):
    """Keep placed labels and coordinates, even when reusing source pair indices."""
    left, right = _resolve(left), _resolve(right)
    for i, j, distance in _contact_indices(left, right, radius, budget):
        yield left.positions[i], right.positions[j], distance


def iter_contact_rows(views, a, b, radius, *, budget=None):
    """Emit the same ordered witnesses for preparation and CSV, without rebuilding placed atoms."""
    left, right = views[a], views[b]
    positions_a = (left.template if isinstance(left, _PlacedView) else left).positions
    positions_b = (right.template if isinstance(right, _PlacedView) else right).positions
    for i, j, distance in _contact_indices(left, right, radius, budget):
        sa, ra = _label(positions_a, i)
        sb, rb = _label(positions_b, j)
        yield [a, b, sa[0], sa[1], ra, sa[2], sb[0], sb[1], rb, sb[2], distance]


def _contact_indices(left, right, radius, budget):
    a, b, cache, key = _measurement_pair(left, right, radius)
    if cache is None:
        yield from _witnesses(a, b, radius, budget)
        return
    if key in cache.rows:
        if budget is not None:
            budget.ensure_rows_available(len(cache.rows[key]))
        yield from cache.rows[key]
        return
    remaining = cache.MAX_ROWS - cache.row_count
    if len(cache.rows) >= cache.MAX_PAIRS or cache.counts.get(key, 0) > remaining:
        yield from _witnesses(a, b, radius, budget)
        return
    saved = []
    for row in _witnesses(a, b, radius, budget):
        if saved is not None:
            if len(saved) < remaining:
                saved.append(row)
            else:
                saved = None
        yield row
    # Never publish an interrupted stream. Each caller still pays its own row budget.
    if (saved is not None and key not in cache.rows and len(cache.rows) < cache.MAX_PAIRS
            and cache.row_count + len(saved) <= cache.MAX_ROWS):
        cache.rows[key] = saved
        cache.row_count += len(saved)


def _witnesses(left, right, radius, budget):
    """Yield one minimum-distance witness per site pair, bounded by one right site."""
    if left.tree is None or right.tree is None:
        return
    inner, outer, guard = _radius_bounds(left, right, radius)
    if _separated(left, right, outer):
        return
    maximum_left_positions = max(map(len, left.groups.values())) if budget is not None else 1
    tree, points, search_radius = _candidate_search(left, right, outer)
    for site_b in sorted(_candidate_sites(tree, points, right, search_radius)):
        minima: dict[SiteKey, tuple[float, int, int]] = {}
        indices_b = right.groups[site_b]
        for index_b in indices_b:
            if budget is not None and inner > 0:
                size = int(left.tree.query_ball_point(right.coordinates[index_b], inner, return_length=True))
                # A site has at most this many positions. This lower bound
                # uses only guaranteed interior contacts and never charges
                # duplicate positions as CSV rows. Check before allocation.
                budget.ensure_rows_available((size + maximum_left_positions - 1) // maximum_left_positions)
            for index_a in tree.query_ball_point(points[index_b], search_radius):
                distance = _contact_distance(left, index_a, right, index_b, radius, guard)
                if distance is None:
                    continue
                site = _label(left.positions, index_a)[0]
                previous = minima.get(site)
                if previous is None:
                    if budget is not None:
                        budget.ensure_rows_available(len(minima) + 1)
                    minima[site] = distance, index_a, index_b
                else:
                    old_distance, old_a, old_b = previous
                    if distance < old_distance or (distance == old_distance and
                            (left.positions[index_a].order, right.positions[index_b].order) <
                            (left.positions[old_a].order, right.positions[old_b].order)):
                        minima[site] = distance, index_a, index_b
        for site_a in sorted(minima):
            distance, i, j = minima[site_a]
            yield i, j, distance
