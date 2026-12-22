"""Reference-independent native organism evidence keyed by author chain."""
from __future__ import annotations

from collections import defaultdict
import hashlib
import re

import gemmi

from .input_contract import InputValidationError


def _unique_chains(entities, taxa):
    result = {}
    for chain, ids in entities.items():
        values = {value for entity in ids for value in taxa[entity]}
        if chain and all(taxa[entity] for entity in ids) and len(values) == 1 and None not in values:
            result[chain] = values.pop()
    return result


def _taxid(value):
    text = str(value).strip()
    if re.fullmatch(r"[0-9]{1,10}", text) and int(text) > 0:
        return int(text)
    return None


def mmcif_native_taxids(block):
    # Gemmi preserves field spelling. CIF tag names are case-insensitive,
    # while the entity and author-chain values must retain their exact case.
    def fields(category):
        return {name.lower(): values for name, values in block.get_mmcif_category(category).items()}

    taxa = defaultdict(set)
    for category, key in (
        ("_entity_src_gen.", "pdbx_gene_src_ncbi_taxonomy_id"),
        ("_entity_src_nat.", "pdbx_ncbi_taxonomy_id"),
        ("_pdbx_entity_src_syn.", "ncbi_taxonomy_id"),
    ):
        source = fields(category)
        values = source.get(key)
        for index, entity in enumerate(source.get("entity_id", ())):
            if entity:
                # One missing or ambiguous segment makes a composite source unknown.
                taxa[entity].add(_taxid(values[index]) if values else None)
    poly = fields("_entity_poly.")
    entities = defaultdict(set)
    for entity, strands in zip(poly.get("entity_id", ()), poly.get("pdbx_strand_id", ())):
        for chain in str(strands or "").split(","):
            entities[chain.strip()].add(entity)
    return _unique_chains(entities, taxa)


def pdb_native_taxids(text):
    """Join legacy continuation records by MOL_ID, never by order or host."""
    records = {"COMPND": [], "SOURCE": []}
    for match in re.finditer(r"^(?:COMPND|SOURCE|ATOM  |HETATM|MODEL ).*$", text, re.MULTILINE):
        line = match.group()
        if line[:6] in {"ATOM  ", "HETATM", "MODEL "}:
            break
        if line[:6] in records:
            records[line[:6]].append(line[10:80].strip())
    entities, taxa = defaultdict(set), defaultdict(set)
    for name, parts in records.items():
        entity = None
        for field in " ".join(parts).split(";"):
            key, _, value = field.partition(":")
            key, value = key.strip().upper(), value.strip()
            if key == "MOL_ID":
                entity = value if value.isdecimal() else None
            elif name == "COMPND" and key == "CHAIN":
                for chain in value.split(","):
                    entities[chain.strip()].add(entity)
            elif name == "SOURCE" and entity:
                if key == "ORGANISM_TAXID":
                    taxa[entity].update(_taxid(part) for part in value.split(","))
                elif key == "SYNTHETIC" and value.upper() == "YES":
                    taxa[entity].add(None)
    return _unique_chains(entities, taxa)


def native_source_record(facts, taxids):
    return {
        "version": 1,
        "pdb_id": facts["structure_identity"]["canonical_id"],
        "source_sha256": facts["source_sha256"],
        "taxids": {c["chain_id"]: taxids[c["chain_id"]] for c in facts["chains"] if "assembly_id" not in c and c["chain_id"] in taxids},
    }


def prepare_native_sources(payload: bytes, facts: dict) -> dict:
    """Backfill metadata from the exact expanded source without computing geometry."""
    from .structure_facts import validate_facts

    validate_facts(facts)
    if len(payload) != facts["source_expanded_bytes"] or hashlib.sha256(payload).hexdigest() != facts["source_sha256"]:
        raise InputValidationError("INVALID_NATIVE_SOURCES", "Native source bytes do not match prepared facts.")
    return _native_sources_from_verified_bytes(payload, facts)


def atom_site_bounds(payload: bytes) -> tuple[int, int, int] | None:
    """Locate a conventional wwPDB atom loop without splitting a CIF text field."""
    header = re.search(
        rb"\nloop_[ \t]*\r?\n(?:_atom_site\.\w+[ \t]*\r?\n)+(?=(?:ATOM|HETATM)[ \t])",
        payload, re.IGNORECASE,
    )
    if not header:
        return None
    # A loop printed inside a semicolon-delimited text field is not a table.
    if sum(payload.count(marker, 0, header.start()) for marker in (b"\n;", b"\r;")) % 2:
        return None
    end = payload.find(b"\n#", header.end())
    # A comment can occur inside a loop. Require an unambiguous next item or EOF.
    boundary = re.compile(rb"\n#[ \t]*(?:\Z|\r?\n(?:\Z|_|loop_[ \t]*\r?\n))", re.IGNORECASE)
    if end == -1 or not boundary.match(payload, end):
        return None
    # Never skip a possible tag, CIF control word, text delimiter or UTF-8 error.
    chunk_size = 1024 * 1024
    for start in range(header.end(), end, chunk_size):
        chunk = payload[start:min(start + chunk_size, end)]
        if not chunk.isascii() or b"_" in chunk or b";" in chunk:
            return None
    return header.start(), header.end(), end


def _without_atom_site_loop(payload: bytes) -> bytes:
    """Omit coordinates for native metadata from a previously verified source."""
    bounds = atom_site_bounds(payload)
    return payload[:bounds[0]] + payload[bounds[2]:] if bounds else payload


def _native_sources_from_verified_bytes(payload: bytes, facts: dict) -> dict:
    if facts["input_format"] == "mmcif":
        text = _without_atom_site_loop(payload).decode("utf-8-sig")
        taxids = mmcif_native_taxids(gemmi.cif.read_string(text).sole_block())
    else:
        taxids = pdb_native_taxids(payload.decode("utf-8-sig"))
    return native_source_record(facts, taxids)


def validated_taxids(facts, record):
    if record is None:
        return {}
    if (not isinstance(record, dict) or type(record.get("version")) is not int
            or not isinstance(record.get("taxids"), dict)
            or any(type(v) is not int or not 0 < v < 10**10 for v in record["taxids"].values())
            or record != native_source_record(facts, record["taxids"])):
        raise InputValidationError("INVALID_NATIVE_SOURCES", "Native sources differ from the prepared structure or chains.")
    return record["taxids"]
