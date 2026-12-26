"""Resolve model positions and deposited biological assemblies before measuring contacts."""
from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass
from fractions import Fraction
import itertools
import math
import re

import gemmi

from .atom_metadata import cif_category
from .contact_atoms import contact_positions
from .input_contract import InputValidationError
from .structure_identity import ChainIdentity

# Bound products before enumerating operators or allocating transformed atoms.
MAX_ASSEMBLIES = 256
MAX_COPIES = 50_000
# Keep the existing resident geometry budget. Large copies may revisit the same
# source positions, but total placement work (including discarded atoms) is bounded.
MAX_EAGER_ATOMS = 2_000_000
MAX_EXPANDED_ATOMS = 50_000_000
MAX_CANDIDATES = 2_000_000
ID = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,63}")
ORIGINAL = "asymmetric_unit"


def model_policy(config):
    value = config.get("structure_model_policy", "auto")
    value = value.strip().lower() if isinstance(value, str) else ""
    if value not in ("auto", "first", "all") and not re.fullmatch(r"[1-9][0-9]{0,8}", value):
        raise InputValidationError("INVALID_STRUCTURE_MODEL_POLICY",
                                   "Choose auto, first, all or a positive model position as a string.")
    return value


def auto_model_position(info):
    """The declared serial has already been resolved to a unique file position."""
    return (info.get("representative") if info.get("nmr") else None) or 1


def matches_prepared_model(config, info):
    policy = model_policy(config)
    return policy == "auto" or (policy == "first" and auto_model_position(info) == 1)


def assembly_policy(config):
    value = config.get("structure_assembly_policy", "auto")
    if not isinstance(value, str) or not ID.fullmatch(value):
        raise InputValidationError("INVALID_ASSEMBLY_POLICY",
                                   "Choose auto, asymmetric_unit, all or a deposited assembly ID.")
    return value


def _invalid(message):
    raise InputValidationError("INVALID_ASSEMBLY", message + " Select original coordinates to inspect the file.")


def _limit():
    raise InputValidationError("ASSEMBLY_LIMIT_EXCEEDED",
                               "Assembly expansion exceeds the processing limit. Select a smaller assembly or original coordinates.")


_IDENTITY = ((1, 0, 0), (0, 1, 0), (0, 0, 1)), (0, 0, 0)


class _Product(gemmi.Transform):
    """Keep the factors alongside the ordinary Gemmi transform used for validation."""

    __slots__ = ("factors",)

    def __init__(self, factors):
        self.factors = factors
        combined = factors[0]
        for factor in factors[1:]:
            combined = combined.combine(factor)
        super().__init__(combined.mat, combined.vec)


def _coefficients(transform):
    """Compose only selected operations, before rounding or comparing copies."""
    if not isinstance(transform, _Product):
        rotation = tuple(tuple(Fraction(str(x)) for x in row) for row in transform.mat.tolist())
        return rotation, tuple(Fraction(str(x)) for x in transform.vec)
    rotation, offset = _coefficients(transform.factors[0])
    for factor in transform.factors[1:]:
        matrix, translation = _coefficients(factor)
        columns = tuple(zip(*matrix))
        offset = tuple(t + sum(x * y for x, y in zip(row, translation))
                       for row, t in zip(rotation, offset))
        rotation = tuple(tuple(sum(x * y for x, y in zip(row, col)) for col in columns)
                         for row in rotation)
    return rotation, offset


def _operations(expression, operators):
    """Expand mmCIF operator lists, ranges and right-to-left Cartesian products."""
    expr = re.sub(r"\s+", "", expression)
    if "(" not in expr:
        expr = f"({expr})"
    groups = re.findall(r"\(([^()]+)\)", expr)
    if not groups or "".join(f"({g})" for g in groups) != expr or len(groups) > 8:
        _invalid("Malformed assembly operator expression.")
    product = 1
    choices = []
    for group in groups:
        keys = []
        for token in group.split(","):
            interval = re.fullmatch(r"([0-9]{1,9})-([0-9]{1,9})", token)
            if interval:
                lo, hi = map(int, interval.groups())
                if hi < lo or hi - lo + 1 > len(operators):
                    _invalid("Invalid assembly operator range.")
                keys.extend(map(str, range(lo, hi + 1)))
            else:
                keys.append(token)
            if len(keys) > MAX_COPIES:
                _limit()
        if any(key not in operators for key in keys):
            _invalid("Assembly references an unknown operator.")
        choices.append(list(dict.fromkeys(keys)))
        product *= len(choices[-1])
        if product > MAX_COPIES:
            _limit()
    for keys in itertools.product(*choices):
        transform = operators[keys[0]] if len(keys) == 1 else _Product(tuple(operators[k] for k in keys))
        yield "*".join(keys), transform


def _cif_definitions(block):
    # Gemmi's Structure.assemblies omits some deposited definitions, including
    # alternate views in icosahedral entries. Keep the deposited order and IDs.
    headers = cif_category(block, "_pdbx_struct_assembly.")
    generators = cif_category(block, "_pdbx_struct_assembly_gen.")
    if not headers and not generators:
        return []
    ids = headers.get("id", [])
    if not ids or len(ids) != len(set(ids)) or not generators:
        _invalid("Incomplete or duplicate assembly definitions.")
    if len(ids) > MAX_ASSEMBLIES:
        _limit()
    table = cif_category(block, "_pdbx_struct_oper_list.")
    operators = {}
    def number(field, index):
        value = table[field][index]
        if not isinstance(value, str):
            _invalid("Missing matrix element.")
        return float(value)

    for i, key in enumerate(table.get("id", [])):
        if not key or key in operators or not ID.fullmatch(key):
            _invalid("Invalid assembly operator ID.")
        transform = gemmi.Transform()
        transform.mat.fromlist([[number(f"matrix[{r}][{c}]", i) for c in (1, 2, 3)] for r in (1, 2, 3)])
        transform.vec.fromlist([number(f"vector[{r}]", i) for r in (1, 2, 3)])
        operators[key] = transform
    by_id = {key: [] for key in ids}
    work = 0
    for i, key in enumerate(generators["assembly_id"]):
        labels = frozenset(s.strip() for s in generators["asym_id_list"][i].split(","))
        if "" in labels:
            _invalid("Assembly contains an empty chain identifier.")
        for name, transform in _operations(generators["oper_expression"][i], operators):
            work += len(labels)
            if work > MAX_COPIES * 10:
                _limit()
            by_id[key].append((labels, name, transform))
    return [(key, headers.get("details", [None] * len(ids))[i] or "deposited", by_id[key]) for i, key in enumerate(ids)]


def _pdb_definitions(structure, text):
    definitions = []
    for assembly in structure.assemblies:
        origin = "author" if assembly.author_determined else "deposited"
        if assembly.software_determined:
            origin = "author and software" if assembly.author_determined else "software"
        definitions.append((assembly.name, origin, [
            (frozenset(gen.chains), op.name, op.transform)
            for gen in assembly.generators for op in gen.operators
        ]))
    if "REMARK 350" in text:
        ids = re.findall(r"^REMARK 350 BIOMOLECULE:\s*([^\r\n]+)", text, re.M)
        rows = [line.split()[2:] for line in text.splitlines() if line.startswith("REMARK 350") and line[10:].lstrip().startswith("BIOMT")]
        if ([i.strip() for i in ids] != [d[0] for d in definitions]
                or len(rows) != 3 * sum(len(d[2]) for d in definitions)):
            _invalid("Incomplete REMARK 350 assembly.")
        for i, row in enumerate(rows):
            if (len(row) != 6 or row[0] != f"BIOMT{i % 3 + 1}" or row[1] != rows[i - i % 3][1]
                    or not row[1].isdigit() or not all(math.isfinite(float(x)) for x in row[2:])):
                _invalid("Malformed REMARK 350 transformation.")
    return definitions


def read_coordinates(structure, block, text, *, original_only=False):
    numbers = [model.num for model in structure]
    methods = ([gemmi.cif.as_string(v) for v in block.find_values("_exptl.method")] if block is not None
               else [dict(structure.info).get("_exptl.method", "")])
    nmr = any(re.search(r"\bNMR\b", method, re.I) for method in methods)
    representative = None
    supplied = block is not None and bool(block.find_mmcif_category("_pdbx_chain_remapping."))
    if nmr:
        if block is not None:
            reported = [gemmi.cif.as_string(v).strip() for v in block.find_values("_pdbx_nmr_representative.conformer_id")]
        else:
            reported = [v.strip() for v in re.findall(
                r"^REMARK 210 +BEST REPRESENTATIVE CONFORMER IN THIS ENSEMBLE[ \t]*:(.*)$", text, re.M
            )]
        if len(reported) == 1 and re.fullmatch(r"\+?[0-9]{1,9}", reported[0]):
            serial = int(reported[0])
            if serial > 0 and numbers.count(serial) == 1:
                representative = numbers.index(serial) + 1
    info = {"model_numbers": numbers, "nmr": nmr, "representative": representative,
            "supplied_assembly": supplied, "default": None, "assemblies": []}
    if original_only or supplied:
        return info, []
    try:
        definitions = _cif_definitions(block) if block is not None else _pdb_definitions(structure, text)
    except InputValidationError:
        raise
    except (ValueError, KeyError, TypeError, IndexError, AttributeError, RuntimeError, OverflowError) as exc:
        raise InputValidationError("INVALID_ASSEMBLY", "Cannot read assembly definitions. Select original coordinates.") from exc
    if len(definitions) > MAX_ASSEMBLIES:
        _limit()
    # A missing coordinate is possible for a declared asym ID. Never treat a
    # completely unknown ID as an instruction to publish a partial assembly.
    available = set()
    if definitions:
        if block is None:
            available = {chain.name for model in structure for chain in model}
        else:
            available = {res.subchain for model in structure for chain in model for res in chain}
            available.update(gemmi.cif.as_string(v) for v in block.find_values("_struct_asym.id"))
    ids = []
    for key, origin, generators in definitions:
        if (not key or not ID.fullmatch(key) or key in ids or key in ("auto", ORIGINAL, "all")
                or not generators or len(origin) > 160):
            _invalid("Invalid or incomplete assembly.")
        ids.append(key)
        for labels, name, transform in generators:
            if not labels <= available:
                _invalid("Assembly references an unknown chain.")
            values = [x for row in transform.mat.tolist() for x in row] + transform.vec.tolist()
            if (not labels or not name or not all(math.isfinite(x) for x in values)
                    or not (transform.mat.transpose() @ transform.mat).approx(gemmi.Mat33(), 0.001)):
                _invalid("Invalid assembly transformation.")
    if ids and not nmr:
        info["default"] = "1" if "1" in ids else ids[0]
    return info, definitions


def selected_ids(info, policy, ids):
    if policy == ORIGINAL:
        return [None]
    if policy == "auto":
        return [info["default"]]
    if policy == "all" and ids:
        return ids
    if policy not in ids:
        raise InputValidationError("ASSEMBLY_UNAVAILABLE", "Requested assembly unavailable. Select original coordinates or a listed assembly.")
    return [policy]


@dataclass(slots=True)
class _TransformedAtoms:
    """Share source records across copies, with a picklable rigid operation."""
    source: object
    rotation: list | tuple
    translation: list | tuple

    def __len__(self):
        return len(self.source)

    def __iter__(self):
        transform = gemmi.Transform(gemmi.Mat33(self.rotation), gemmi.Vec3(*self.translation))
        for atom in self.source:
            yield dict(atom, coordinates=list(transform.apply(gemmi.Position(*atom["coordinates"]))))

    def __getitem__(self, index):
        return list(self)[index]


@dataclass(slots=True)
class PlacedResidues:
    """One exact residue selection and its rigid operation, safe to send to a parser client."""
    source: list
    rotation: tuple
    translation: tuple
    streamed: bool = True

    def __len__(self):
        return len(self.source)

    def __getitem__(self, index):
        if isinstance(index, slice):
            return [self[i] for i in range(*index.indices(len(self)))]
        res = self.source[index]
        return dict(res, atoms=_TransformedAtoms(res["atoms"], self.rotation, self.translation))


def _copy_chain(chain, residues, key, label, name, operation, *, streamed):
    original = ChainIdentity.from_mapping(chain["chain_identity"])
    identity = ChainIdentity(original.structure_key, f"{original.structure_display_id}:assembly{key}", label, original.model_index)
    residues = PlacedResidues(residues, *operation, streamed)
    return dict(chain, chain_id=label, chain_identity=identity.as_dict(), assembly_id=key, operator=name,
                source_chain_id=chain["chain_id"], residues=residues,
                unique_chain_id=identity.node_id(include_model=chain["unique_chain_id"] == original.node_id(include_model=True)))


def _chain_operations(chain, by_label, use_labels):
    # A transform may include several noncontiguous label asym IDs of one
    # author chain. Preserve both the source residue order and operator order.
    blocks = defaultdict(list)
    for index, residue in enumerate(chain["residues"]):
        label = residue.get("subchain") if use_labels else chain["chain_id"]
        blocks[label].append((index, residue))
    parts = defaultdict(list)
    sizes = {k: sum(len(r["atoms"]) for _, r in block) for k, block in blocks.items()}
    for label in blocks:
        for signature in by_label.get(label, ()):
            parts[signature].append(label)
    for i, (signature, labels) in enumerate(parts.items(), 1):
        # The last included residue supplies the operator name.
        last = max(labels, key=lambda k: blocks[k][-1][0])
        name = by_label[last][signature]
        size = sum(sizes[k] for k in labels)
        selection = None if len(labels) == len(blocks) else tuple(labels)
        yield i, name, signature, size, selection, blocks


def build_assemblies(structure, parsed, policy, *, prepare=False):
    """Reuse unchanged whole chains. Keep every other geometry in its own group."""
    info, definitions = parsed["coordinates"]
    structure["coordinates"] = info
    chains = structure["atom_data"]
    use_labels = parsed["input_format"] == "mmcif"
    selected = None if prepare else selected_ids(info, policy, [d[0] for d in definitions])
    if not definitions or selected == [None]:
        return
    models = defaultdict(list)
    for chain in chains:
        models[chain["model_index"]].append(chain)
    extra = []
    atoms = candidates = copies = 0
    subsets = {}
    subset_atoms = 0
    reuse_original = False
    for key, origin, generators in definitions:
        if selected is not None and key not in selected:
            continue
        by_label = defaultdict(dict)
        for labels, name, transform in generators:
            signature = _coefficients(transform)
            for label in labels:
                by_label[label].setdefault(signature, name)
        # A complete identity operation adds no positions or candidate pairs.
        # The existing original group is measured just once, with spatial pruning.
        if (len(models) == 1 and all(len(ops) == 1 and _IDENTITY in ops for ops in by_label.values())
                and all((res.get("subchain") if use_labels else chain["chain_id"]) in by_label
                        for chain in chains for res in chain["residues"])):
            reuse_original = True
            copies += len(chains)
            if copies > MAX_COPIES:
                _limit()
            info["assemblies"].append({"id": key, "origin": origin, "independent": False,
                                       "chains": [c["chain_id"] for c in chains]})
            continue
        plans = []
        positions = 0
        independent = False
        for model in models.values():
            # Equal author IDs can refer to different label_asym_ids across models.
            reserved = {c["chain_id"] for c in model}
            count = 0
            for chain in model:
                for i, name, operation, size, selection, blocks in _chain_operations(chain, by_label, use_labels):
                    positions += size
                    if positions > MAX_EXPANDED_ATOMS:
                        _limit()
                    residues = chain["residues"]
                    if selection is not None:
                        # The same exact selection can recur across definitions.
                        part = id(chain), selection
                        if part not in subsets:
                            if subset_atoms + size > MAX_EAGER_ATOMS:
                                _limit()
                            chosen = [r for _, r in sorted(item for k in selection for item in blocks[k])]
                            if next(contact_positions(dict(chain, residues=chosen)), None) is None:
                                chosen = []
                            else:
                                subset_atoms += size
                            subsets[part] = chosen
                        residues = subsets[part]
                        if not residues:
                            continue
                    label = chain["chain_id"]
                    if i > 1:
                        label = f"{label}.{i}"
                        while label in reserved:
                            label += "."
                        reserved.add(label)
                    independent |= len(models) > 1 or operation != _IDENTITY or len(residues) != len(chain["residues"])
                    plans.append((chain, residues, key, label, name, operation))
                    copies += 1
                    count += 1
                    if copies > MAX_COPIES:
                        _limit()
            candidates += count * (count - 1) // 2
        if not plans:
            _invalid("Assembly has no usable chains in the selected models.")
        if independent:
            atoms += positions
            if atoms > MAX_EXPANDED_ATOMS:
                _limit()
            extra.extend(plans)
        info["assemblies"].append({"id": key, "origin": origin, "independent": independent,
                                   "chains": list(dict.fromkeys(p[3] for p in plans))})
    streamed = atoms > MAX_EAGER_ATOMS or candidates > MAX_CANDIDATES
    if streamed:
        # Count each actual source selection once, never infer equality from a sequence.
        sources = {id(plan[1]): plan[1] for plan in extra}
        source_atoms = sum(len(r["atoms"]) for residues in sources.values() for r in residues)
        if source_atoms > MAX_EAGER_ATOMS:
            _limit()
    # Whole-chain subsets share the original measurement. If separate copies
    # are present, check both groups together instead of reserving pairs twice.
    if streamed or (reuse_original and extra):
        structure["_spatial_pair_budget"] = MAX_CANDIDATES
    elif reuse_original:
        structure["_original_pair_budget"] = MAX_CANDIDATES
    chains.extend(_copy_chain(*plan, streamed=streamed) for plan in extra)


def select_coordinates(structure, config, *, include_alternatives=False):
    """Use the same geometry selection for raw and coordinate-free inputs."""
    info = structure.get("coordinates")
    if not info:
        return
    policy = assembly_policy(config)
    definitions = {d["id"]: d for d in info["assemblies"]}
    ids = selected_ids(info, policy, list(definitions))
    if include_alternatives:
        if policy != "auto" or any(config["networks"][k] for k in ("combined_chain_network", "combined_protein_network")):
            raise InputValidationError("INVALID_ASSEMBLY_POLICY", "Alternative views require auto and per-structure networks.")
        ids = list(dict.fromkeys([*ids, None, *definitions]))
    selected = set()
    variants = []
    equivalent = {}
    model = model_policy(config)
    for key in ids:
        definition = definitions.get(key)
        group = key if definition and definition["independent"] else None
        members = set(definition["chains"]) if definition else None
        chains = [c for c in structure["atom_data"] if c.get("assembly_id") == group
                  and (members is None or c["chain_id"] in members)]
        if include_alternatives:
            # Offline catalogs may point multiple choices at one identical graph.
            geometry = tuple(c["unique_chain_id"] for c in chains)
            if geometry in equivalent:
                equivalent[geometry].setdefault("equivalent", []).append(key)
                continue
        for chain in chains:
            if len(ids) > 1:
                chain.setdefault("_memberships", set()).add(key)
            selected.add(chain["unique_chain_id"])
        label = structure["pdb_id"]
        if policy not in ("auto", ORIGINAL) or key != ids[0]:
            label += "_assembly" + key if key is not None else "_original"
        if model.isdigit():
            label += "_model" + model
        counts = Counter(c["model_index"] for c in chains)
        positions = sorted(counts)
        variants.append({"id": key, "label": label, "models": positions})
        single = [p for p in positions if counts[p] == 1]
        if single:
            variants[-1]["single_chain_models"] = single
        if model == "all":
            membership = defaultdict(set)
            for chain in chains:
                membership[chain["model_index"]].add(chain["chain_id"])
            if len(positions) != len(info["model_numbers"]) or len(set(map(frozenset, membership.values()))) > 1:
                structure.setdefault("input_warnings", []).append({
                    "code": "INCOMPLETE_MODEL_CHAINS",
                    "message": f"{label} has different usable chains across models. Check model positions in the summary.",
                })
        if include_alternatives:
            equivalent[geometry] = variants[-1]
    structure["atom_data"] = [c for c in structure["atom_data"] if c["unique_chain_id"] in selected]
    structure["variants"] = variants
    structure["output_id"] = variants[0]["label"]
    if "embedded_annotation_counts" in structure:
        from .network_annotations import embedded_annotation_counts
        structure["embedded_annotation_counts"] = embedded_annotation_counts(structure["atom_data"])


def split_variants(structure, edges):
    """Project shared chains and accepted edges separately for each requested assembly."""
    variants = structure.get("variants", [])
    if len(variants) < 2:
        yield structure, edges
        return
    for variant in variants:
        chains = [c for c in structure["atom_data"] if variant["id"] in c["_memberships"]]
        uids = {c["unique_chain_id"] for c in chains}
        yield dict(structure, atom_data=chains, variants=[variant], output_id=variant["label"]), [
            e for e in edges if e["chain_a"] in uids and e["chain_b"] in uids
        ]
