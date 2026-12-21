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
        "taxids": {c["chain_id"]: taxids[c["chain_id"]] for c in facts["chains"] if c["chain_id"] in taxids},
    }


def prepare_native_sources(payload: bytes, facts: dict) -> dict:
    """Backfill metadata from the exact expanded source without computing geometry."""
    from .structure_facts import validate_facts

    validate_facts(facts)
    if len(payload) != facts["source_expanded_bytes"] or hashlib.sha256(payload).hexdigest() != facts["source_sha256"]:
        raise InputValidationError("INVALID_NATIVE_SOURCES", "Native source bytes do not match prepared facts.")
    return _native_sources_from_verified_bytes(payload, facts)


def _native_sources_from_verified_bytes(payload: bytes, facts: dict) -> dict:
    text = payload.decode("utf-8-sig")
    if facts["input_format"] == "mmcif":
        taxids = mmcif_native_taxids(gemmi.cif.read_string(text).sole_block())
    else:
        taxids = pdb_native_taxids(text)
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
