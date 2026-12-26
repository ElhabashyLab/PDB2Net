"""Parse and render compact annotations embedded in enriched mmCIF files."""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass, field as dataclass_field
from itertools import zip_longest
import json
import math
from typing import Any, Iterable, Mapping, Sequence

import gemmi

from .atom_metadata import cif_category
from .config_loader import config
from .input_contract import InputValidationError
from .reference_data import is_uniprot_accession, uniprot_key
from .residue_types import NUCLEIC_ACID_TYPES

ANNOTATION_DATABASES = ("uniprot", "pfam", "cath", "scop2")
ANNOTATION_PIPELINE_VERSION = "pdb2net-sifts-fasta-search-annotations-v8"
NETWORK_ANNOTATION_RULES = {
    "use_embedded_sifts": {"type": "boolean", "default": True},
    "tooltip_fields": {
        "type": "array",
        "default": ["uniprot"],
        "items": {"type": "string", "choices": list(ANNOTATION_DATABASES)},
        "unique_items": True,
    },
    "max_tooltip_segments_per_database": {
        "type": "integer",
        "default": 20,
        "minimum": 1,
        "maximum": 1_000,
    },
}


MAX_EMBEDDED_SEGMENT_ROWS = 200_000
# Chain mapping traverses structural rows, not annotation segments. Keep the
# existing 20-million-row atom mapping ceiling independent of the segment cap.
MAX_CHAIN_MAPPING_ROWS = 20_000_000
MAX_EMBEDDED_FIELD_LENGTH = 2_000
MAX_ANNOTATION_BYTES_PER_DATABASE = 65_536
MAX_ANNOTATION_BYTES_PER_NODE = 262_144
MAX_INVALID_SEGMENT_WARNINGS = 20


def network_annotation_config(values: Mapping[str, Any] | None = None) -> dict[str, Any]:
    """Return a validated annotation/output configuration."""
    raw = values if values is not None else config.get("network_annotations", {})
    if not isinstance(raw, Mapping):
        raise InputValidationError(
            "INVALID_NETWORK_ANNOTATIONS_CONFIG",
            "network_annotations must be a JSON object.",
        )
    use_embedded = raw.get(
        "use_embedded_sifts",
        NETWORK_ANNOTATION_RULES["use_embedded_sifts"]["default"],
    )
    if not isinstance(use_embedded, bool):
        raise InputValidationError(
            "INVALID_NETWORK_ANNOTATIONS_CONFIG",
            "network_annotations.use_embedded_sifts must be true or false.",
        )
    fields = raw.get(
        "tooltip_fields",
        NETWORK_ANNOTATION_RULES["tooltip_fields"]["default"],
    )
    if not isinstance(fields, list) or any(not isinstance(value, str) for value in fields):
        raise InputValidationError(
            "INVALID_NETWORK_ANNOTATIONS_CONFIG",
            "network_annotations.tooltip_fields must be a JSON array of strings.",
        )
    normalized_fields: list[str] = []
    for field in fields:
        normalized = field.strip().lower()
        if normalized not in ANNOTATION_DATABASES:
            raise InputValidationError(
                "INVALID_NETWORK_ANNOTATIONS_CONFIG",
                "Unknown network annotation tooltip field "
                f"{field!r}; allowed values are {', '.join(ANNOTATION_DATABASES)}.",
            )
        if normalized not in normalized_fields:
            normalized_fields.append(normalized)
    maximum_rule = NETWORK_ANNOTATION_RULES["max_tooltip_segments_per_database"]
    maximum = raw.get("max_tooltip_segments_per_database", maximum_rule["default"])
    if (
        isinstance(maximum, bool)
        or not isinstance(maximum, int)
        or maximum < maximum_rule["minimum"]
        or maximum > maximum_rule["maximum"]
    ):
        raise InputValidationError(
            "INVALID_NETWORK_ANNOTATIONS_CONFIG",
            "network_annotations.max_tooltip_segments_per_database must be an integer "
            f"from {maximum_rule['minimum']} to {maximum_rule['maximum']}.",
        )
    return {
        "use_embedded_sifts": use_embedded,
        "tooltip_fields": normalized_fields,
        "max_tooltip_segments_per_database": maximum,
    }


def _clean(value: Any) -> str | None:
    # Gemmi category dictionaries decode unquoted '.' as False and '?' as None.
    if value is None or value is False:
        return None
    cleaned = str(value).strip()
    if not cleaned or cleaned in {".", "?"}:
        return None
    if len(cleaned) > MAX_EMBEDDED_FIELD_LENGTH:
        raise InputValidationError(
            "EMBEDDED_ANNOTATION_FIELD_TOO_LONG",
            "An embedded mmCIF annotation field exceeds the supported length.",
        )
    return cleaned


def _integer(value: Any) -> int | None:
    cleaned = _clean(value)
    if cleaned is None:
        return None
    try:
        return int(cleaned)
    except ValueError:
        return None


def _number(value: Any) -> float | None:
    cleaned = _clean(value)
    if cleaned is None:
        return None
    try:
        parsed = float(cleaned)
    except ValueError:
        return None
    return parsed if math.isfinite(parsed) else None


def _truthy(value: Any) -> bool:
    return str(value or "").strip().lower() in {"1", "true", "yes", "y"}


def _category_rows(category: Mapping[str, Sequence[Any]]) -> Iterable[dict[str, Any]]:
    row_count = max((len(values) for values in category.values()), default=0)
    if row_count > MAX_EMBEDDED_SEGMENT_ROWS:
        raise InputValidationError(
            "EMBEDDED_ANNOTATION_LIMIT_EXCEEDED",
            f"An embedded mmCIF annotation category contains {row_count} rows; "
            f"the supported maximum is {MAX_EMBEDDED_SEGMENT_ROWS}.",
        )
    keys = tuple(category)
    for index in range(row_count):
        yield {
            key: category[key][index] if index < len(category[key]) else None
            for key in keys
        }


@dataclass(slots=True)
class _LabelMapping:
    authors: set[str] = dataclass_field(default_factory=set)
    entities: set[str] = dataclass_field(default_factory=set)


def _add_chain_rows(mapped, labels, authors, entities):
    # Work on column views. Consecutive atoms usually repeat the same mapping.
    previous = None
    for row in zip_longest(labels, authors, entities):
        if row == previous:
            continue
        previous = row
        label, author, entity = (_clean(gemmi.cif.as_string(v)) if v is not None else None for v in row)
        if label:
            mapping = mapped.setdefault(label, _LabelMapping())
            if author:
                mapping.authors.add(author)
            if entity:
                mapping.entities.add(entity)


def add_atom_chain_mappings(block, mapped, previous_rows=0):
    """Check the limit across the entire table, including when it is read in parts."""
    labels = block.find_values("_atom_site.label_asym_id")
    authors = block.find_values("_atom_site.auth_asym_id")
    entities = block.find_values("_atom_site.label_entity_id")
    count = previous_rows + max(len(labels), len(authors), len(entities))
    if count > MAX_CHAIN_MAPPING_ROWS:
        raise InputValidationError(
            "STRUCTURE_ATOM_LIMIT_EXCEEDED",
            "The mmCIF atom table exceeds the supported annotation-mapping limit.",
        )
    _add_chain_rows(mapped, labels, authors, entities)
    return count


def _mapping_columns(block, prefix, *fields):
    columns = tuple(block.find_values(prefix + field) for field in fields)
    if any(len(column) > MAX_CHAIN_MAPPING_ROWS for column in columns):
        raise InputValidationError(
            "EMBEDDED_ANNOTATION_LIMIT_EXCEEDED",
            f"The mmCIF {prefix} table exceeds the supported chain-mapping limit "
            f"of {MAX_CHAIN_MAPPING_ROWS} rows.",
        )
    return columns


def _chain_mappings(block: Any, atom_mapped=None) -> dict[str, _LabelMapping]:
    if atom_mapped is None:
        atom_mapped = {}
        add_atom_chain_mappings(block, atom_mapped)
    # Missing scheme fields allow atom-site fallback. Conflicting declarations
    # must stay visible even when one table repeats a mapping many times.
    scheme = _mapping_columns(block, "_pdbx_poly_seq_scheme.", "asym_id", "pdb_strand_id", "entity_id")
    _add_chain_rows(atom_mapped, *scheme)
    labels, entities = _mapping_columns(block, "_struct_asym.", "id", "entity_id")
    _add_chain_rows(atom_mapped, labels, (), entities)
    return atom_mapped


def _xref_database(value: Any) -> str | None:
    cleaned = (_clean(value) or "").lower()
    if cleaned == "pfam":
        return "pfam"
    if cleaned == "cath":
        return "cath"
    if cleaned.startswith("scop2"):
        return "scop2"
    return None


def _deduplicate_segments(segments: Iterable[Mapping[str, Any]]) -> list[dict[str, Any]]:
    unique: dict[str, dict[str, Any]] = {}
    for segment in segments:
        cleaned = {key: value for key, value in segment.items() if value is not None}
        encoded = json.dumps(cleaned, ensure_ascii=False, sort_keys=True, separators=(",", ":"))
        unique[encoded] = cleaned
    return [unique[key] for key in sorted(unique)]


def extract_embedded_annotations(block: Any, atom_mapped=None) -> dict[str, Any]:
    """Extract compact SIFTS segment categories from one Gemmi CIF block."""
    by_label: dict[str, list[dict[str, Any]]] = {}
    label_map = _chain_mappings(block, atom_mapped)
    invalid: Counter[str] = Counter()
    examples: dict[str, str] = {}

    def reject(reason: str, label: str | None, count: int = 1) -> None:
        invalid[reason] += count
        if reason not in examples:
            examples[reason] = f"label_asym_id={label!r}" if label else "missing label_asym_id"

    def positive_range(start: int | None, end: int | None) -> bool:
        return start is not None and end is not None and start > 0 and end >= start

    uniprot_category = cif_category(block, "_pdbx_sifts_unp_segments.")
    for row in _category_rows(uniprot_category):
        label_chain = _clean(row.get("asym_id"))
        accession = _clean(row.get("unp_acc"))
        required_text = (
            _clean(row.get("entity_id")),
            label_chain,
            accession,
            _clean(row.get("segment_id")),
            _clean(row.get("instance_id")),
        )
        if any(value is None for value in required_text):
            reject("missing_required_field", label_chain)
            continue
        if not is_uniprot_accession(accession):
            reject("invalid_uniprot_accession", label_chain)
            continue
        best_raw = (_clean(row.get("best_mapping")) or "").upper()
        if best_raw not in {"Y", "N"}:
            reject("invalid_best_mapping", label_chain)
            continue
        identity = _number(row.get("identity"))
        if identity is None or not 0.0 <= identity <= 1.0:
            reject("invalid_identity", label_chain)
            continue
        pdb_start = _integer(row.get("seq_id_start"))
        pdb_end = _integer(row.get("seq_id_end"))
        database_start = _integer(row.get("unp_start"))
        database_end = _integer(row.get("unp_end"))
        if not positive_range(pdb_start, pdb_end) or not positive_range(database_start, database_end):
            reject("invalid_range", label_chain)
            continue
        segment = {
            "database": "uniprot",
            "accession": accession,
            "label_asym_id": label_chain,
            "entity_id": required_text[0],
            "segment_id": required_text[3],
            "instance_id": required_text[4],
            "pdb_start": pdb_start,
            "pdb_end": pdb_end,
            "database_start": database_start,
            "database_end": database_end,
            "best_mapping": best_raw == "Y",
            "identity": identity,
        }
        by_label.setdefault(label_chain, []).append(segment)

    xref_category = cif_category(block, "_pdbx_sifts_xref_db_segments.")
    for row in _category_rows(xref_category):
        database = _xref_database(row.get("xref_db"))
        label_chain = _clean(row.get("asym_id"))
        accession = _clean(row.get("xref_db_acc"))
        required_text = (
            _clean(row.get("entity_id")),
            label_chain,
            _clean(row.get("xref_db")),
            accession,
            _clean(row.get("segment_id")),
            _clean(row.get("instance_id")),
        )
        if not database or any(value is None for value in required_text):
            reject("missing_or_unknown_xref_field", label_chain)
            continue
        pdb_start = _integer(row.get("seq_id_start"))
        pdb_end = _integer(row.get("seq_id_end"))
        if not positive_range(pdb_start, pdb_end):
            reject("invalid_range", label_chain)
            continue
        segment = {
            "database": database,
            "source_database": required_text[2],
            "accession": accession,
            "domain_name": _clean(row.get("domain_name")),
            "label_asym_id": label_chain,
            "entity_id": required_text[0],
            "segment_id": required_text[4],
            "instance_id": required_text[5],
            "pdb_start": pdb_start,
            "pdb_end": pdb_end,
        }
        by_label.setdefault(label_chain, []).append(segment)

    by_chain: dict[str, dict[str, list[dict[str, Any]]]] = {}
    polymer_ids, = _mapping_columns(block, "_entity_poly.", "entity_id")
    polymer_entities = {entity for token in polymer_ids
                        if (entity := _clean(gemmi.cif.as_string(token)))}
    for label, segments in by_label.items():
        mapping = label_map.get(label)
        if not mapping or len(mapping.authors) != 1:
            reject("unresolvable_label_asym_id", label, len(segments))
            continue
        author, = mapping.authors
        # A minimal CIF may lack structural entity declarations. In that case
        # all segments for this label must agree, independent of their order.
        entities = mapping.entities or {segment["entity_id"] for segment in segments}
        for segment in segments:
            entity = segment["entity_id"]
            if entities != {entity} or (polymer_entities and entity not in polymer_entities):
                reject("inconsistent_entity_id", label)
                continue
            segment["chain_id"] = author
            by_chain.setdefault(author, {}).setdefault(segment["database"], []).append(segment)

    counts: Counter[str] = Counter()
    for databases in by_chain.values():
        for database, segments in list(databases.items()):
            databases[database] = _deduplicate_segments(segments)
            counts[database] += len(databases[database])
    warnings = [
        {
            "code": "INVALID_EMBEDDED_SIFTS_SEGMENT",
            "message": (
                f"Discarded {count} embedded SIFTS segment row(s): {reason} "
                f"({examples.get(reason, 'no example')})."
            ),
            "count": count,
            "reason": reason,
        }
        for reason, count in sorted(invalid.items())[:MAX_INVALID_SEGMENT_WARNINGS]
    ]
    return {
        "is_enriched": bool(sum(counts.values())),
        "by_chain": by_chain,
        "counts": {database: counts.get(database, 0) for database in ANNOTATION_DATABASES},
        "warnings": warnings,
        "invalid_segment_count": sum(invalid.values()),
    }


def apply_embedded_annotations(
    chains: list[dict[str, Any]],
    extracted: Mapping[str, Any],
    *,
    use_embedded_sifts: bool,
) -> None:
    """Attach segments and, when unambiguous, apply embedded UniProt identity."""
    by_chain = extracted.get("by_chain", {})
    if not isinstance(by_chain, Mapping):
        return
    for chain in chains:
        chain_id = str(chain.get("source_chain_id") or chain.get("chain_id") or "")
        databases = chain.get("embedded_annotations", by_chain.get(chain_id, {}))
        if not isinstance(databases, Mapping) or not databases:
            continue
        if "residues" in chain:
            # Different models can use the same author ID for different labels.
            labels = {res.get("subchain") for res in chain["residues"]}
            databases = {db: [s for s in segments if s.get("label_asym_id") in labels]
                         for db, segments in databases.items()}
        annotations = {
            database: _deduplicate_segments(segments)
            for database, segments in databases.items()
            if database in ANNOTATION_DATABASES and isinstance(segments, list) and segments
        }
        if not annotations:
            continue
        chain["embedded_annotations"] = annotations
        chain["embedded_annotation_source"] = "wwpdb_nextgen"

        best_accessions = sorted({
            uniprot_key(str(segment.get("accession")))
            for segment in annotations.get("uniprot", [])
            if segment.get("best_mapping") and segment.get("accession")
        })
        if not best_accessions:
            if annotations.get("uniprot"):
                chain["embedded_uniprot_status"] = "no_best_mapping"
            continue
        if len(best_accessions) == 1:
            chain["embedded_uniprot_status"] = "unique_best_mapping"
            if use_embedded_sifts:
                accession = best_accessions[0]
                chain["uniprot_id"] = accession
                chain["molecule_type"] = "Protein"
                chain["annotation_source"] = "embedded_sifts"
                chain["matched_database"] = "UniProtKB"
                chain["matched_id"] = accession
                chain["representative_accession"] = accession
                chain["annotation_confidence"] = "high"
        else:
            chain["embedded_uniprot_status"] = "ambiguous_multi_mapping"
            chain["embedded_uniprot_accessions"] = best_accessions
            if use_embedded_sifts:
                chain["uniprot_id"] = None
                chain["molecule_type"] = "Protein"
                chain["annotation_source"] = "embedded_sifts"
                chain["matched_database"] = "UniProtKB"
                chain["matched_id"] = ",".join(best_accessions)
                chain["annotation_confidence"] = "ambiguous"


def _range(start: Any, end: Any) -> str | None:
    if start is None and end is None:
        return None
    if start == end or end is None:
        return str(start)
    if start is None:
        return str(end)
    return f"{start}–{end}"


def _segment_tooltip(database: str, segment: Mapping[str, Any]) -> str:
    labels = {"uniprot": "UniProt mapping", "pfam": "Pfam", "cath": "CATH", "scop2": "SCOP2"}
    accession = str(segment.get("accession") or "Unknown")
    domain = str(segment.get("domain_name") or "").strip()
    if domain and domain != accession:
        accession = f"{accession} ({domain})"
    details: list[str] = []
    pdb_range = _range(segment.get("pdb_start"), segment.get("pdb_end"))
    database_range = _range(segment.get("database_start"), segment.get("database_end"))
    if pdb_range:
        details.append(f"PDB seq. {pdb_range}")
    if database == "uniprot" and database_range:
        details.append(f"UniProt {database_range}")
    identity = segment.get("identity")
    if database == "uniprot" and isinstance(identity, (int, float)):
        details.append(f"identity {identity * 100:.1f}%")
    if database == "uniprot" and segment.get("best_mapping"):
        details.append("best mapping")
    suffix = f"; {'; '.join(details)}" if details else ""
    return f"{labels[database]}: {accession}{suffix}"


def unassigned_reason(chain):
    """Explain a missing UniProt assignment without inferring an extra match."""
    if chain.get("uniprot_id") not in (None, "", "Unknown"):
        return None
    if chain.get("molecule_type") in NUCLEIC_ACID_TYPES:
        return "nucleic_acid"
    if chain.get("annotation_confidence") == "ambiguous":
        return "multiple_sifts_accessions"
    if chain.get("annotation_source") == "blastp_swissprot" and chain.get("matched_id"):
        return "invalid_uniprot_accession"
    return chain.get("search_skipped") or chain.get("swissprot_decision") or "unassigned"


def annotation_node_metadata(
    chains: Sequence[Mapping[str, Any]],
    *,
    uniprot_accession: str | None = None,
    annotation_config: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    """Build tooltip lines and deterministic node attributes for selected DBs."""
    selected = network_annotation_config(annotation_config)
    maximum = selected["max_tooltip_segments_per_database"]
    if uniprot_accession:
        uniprot_accession = uniprot_key(uniprot_accession)
    metadata: dict[str, Any] = {"tooltip_lines": [], "annotation_truncated": False}
    node_annotation_bytes = 0
    for database in selected["tooltip_fields"]:
        segments: list[Mapping[str, Any]] = []
        for chain in chains:
            annotations = chain.get("embedded_annotations", {})
            if not isinstance(annotations, Mapping):
                continue
            values = annotations.get(database, [])
            if not isinstance(values, list):
                continue
            for segment in values:
                if not isinstance(segment, Mapping):
                    continue
                if database == "uniprot" and uniprot_accession:
                    if uniprot_key(str(segment.get("accession") or "")) != uniprot_accession:
                        continue
                segments.append(segment)
        unique = _deduplicate_segments(segments)
        if not unique:
            continue
        tooltip_visible = unique[:maximum]
        metadata["tooltip_lines"].extend(
            _segment_tooltip(database, segment) for segment in tooltip_visible
        )
        tooltip_hidden = len(unique) - len(tooltip_visible)
        if tooltip_hidden:
            metadata["tooltip_lines"].append(
                f"{database.upper()}: +{tooltip_hidden} weitere Segmente"
            )
            metadata["annotation_truncated"] = True

        included: list[str] = []
        encoded_bytes = 2  # Array brackets, then commas between entries.
        for segment in unique:
            item = json.dumps(segment, ensure_ascii=False, sort_keys=True, separators=(",", ":"), allow_nan=False)
            size = encoded_bytes + len(item.encode("utf-8")) + bool(included)
            if size > MAX_ANNOTATION_BYTES_PER_DATABASE or node_annotation_bytes + size > MAX_ANNOTATION_BYTES_PER_NODE:
                break
            included.append(item)
            encoded_bytes = size
        encoded = "[" + ",".join(included) + "]"
        raw_truncated = len(included) < len(unique)
        if raw_truncated:
            metadata["annotation_truncated"] = True
        if node_annotation_bytes + encoded_bytes <= MAX_ANNOTATION_BYTES_PER_NODE:
            metadata[f"annotation_{database}"] = encoded
            node_annotation_bytes += encoded_bytes
        metadata[f"annotation_{database}_total"] = len(unique)
        metadata[f"annotation_{database}_included"] = len(included)
        metadata[f"annotation_{database}_truncated"] = raw_truncated
    return metadata


def embedded_annotation_counts(chains: Sequence[Mapping[str, Any]]) -> dict[str, int]:
    counts: Counter[str] = Counter()
    for chain in chains:
        annotations = chain.get("embedded_annotations", {})
        if not isinstance(annotations, Mapping):
            continue
        for database in ANNOTATION_DATABASES:
            values = annotations.get(database, [])
            if isinstance(values, list):
                counts[database] += len(values)
    return {database: counts.get(database, 0) for database in ANNOTATION_DATABASES}


__all__ = [
    "ANNOTATION_DATABASES",
    "annotation_node_metadata",
    "apply_embedded_annotations",
    "embedded_annotation_counts",
    "extract_embedded_annotations",
    "network_annotation_config",
]


MAX_EMBEDDED_SEGMENTS_PER_CHAIN = 100_000

EMBEDDED_SEGMENT_FIELDS = {
    "database",
    "source_database",
    "accession",
    "domain_name",
    "chain_id",
    "label_asym_id",
    "entity_id",
    "segment_id",
    "instance_id",
    "pdb_start",
    "pdb_end",
    "database_start",
    "database_end",
    "best_mapping",
    "identity",
}


def validate_embedded_annotations(
    chain: Mapping[str, Any], chain_id: str, *, error_code: str = "INVALID_STRUCTURE_FACTS"
) -> None:
    embedded = chain.get("embedded_annotations", {})
    if not isinstance(embedded, dict) or any(
        key not in ANNOTATION_DATABASES for key in embedded
    ):
        raise InputValidationError(
            error_code, "Embedded annotations are invalid."
        )
    entities: dict[str, str] = {}
    for database, segments in embedded.items():
        if not isinstance(segments, list) or len(segments) > MAX_EMBEDDED_SEGMENTS_PER_CHAIN:
            raise InputValidationError(
                error_code, "Embedded annotation segments are invalid."
            )
        for segment in segments:
            if not isinstance(segment, dict) or not set(segment).issubset(
                EMBEDDED_SEGMENT_FIELDS
            ):
                raise InputValidationError(
                    error_code, "Embedded annotation segment is invalid."
                )
            for value in segment.values():
                if (
                    not isinstance(value, (str, int, float, bool))
                    or isinstance(value, str)
                    and len(value) > MAX_EMBEDDED_FIELD_LENGTH
                    or isinstance(value, float)
                    and not math.isfinite(value)
                ):
                    raise InputValidationError(
                        error_code, "Embedded annotation value is invalid."
                    )
            for key in ("accession", "chain_id", "label_asym_id", "entity_id", "segment_id", "instance_id"):
                value = segment.get(key)
                if not isinstance(value, str) or _clean(value) != value:
                    raise InputValidationError(
                        error_code, "Embedded annotation identifier is invalid."
                    )
            label, entity = segment["label_asym_id"], segment["entity_id"]
            if (
                segment.get("database") != database
                or segment["chain_id"] != chain_id
                or entities.setdefault(label, entity) != entity
            ):
                raise InputValidationError(
                    error_code, "Embedded annotation chain is invalid."
                )
            if database != "uniprot" and _xref_database(segment.get("source_database")) != database:
                raise InputValidationError(
                    error_code, "Embedded annotation source database is invalid."
                )
            pdb_start, pdb_end = segment.get("pdb_start"), segment.get("pdb_end")
            if (
                isinstance(pdb_start, bool)
                or not isinstance(pdb_start, int)
                or isinstance(pdb_end, bool)
                or not isinstance(pdb_end, int)
                or pdb_start < 1
                or pdb_end < pdb_start
            ):
                raise InputValidationError(
                    error_code, "Embedded annotation range is invalid."
                )
            if database == "uniprot":
                database_start = segment.get("database_start")
                database_end = segment.get("database_end")
                identity_value = segment.get("identity")
                if (
                    not is_uniprot_accession(segment.get("accession"))
                    or not isinstance(segment.get("best_mapping"), bool)
                    or isinstance(identity_value, bool)
                    or not isinstance(identity_value, (int, float))
                    or not 0 <= identity_value <= 1
                    or isinstance(database_start, bool)
                    or not isinstance(database_start, int)
                    or isinstance(database_end, bool)
                    or not isinstance(database_end, int)
                    or database_start < 1
                    or database_end < database_start
                ):
                    raise InputValidationError(
                        error_code,
                        "Embedded UniProt segment is invalid.",
                    )
