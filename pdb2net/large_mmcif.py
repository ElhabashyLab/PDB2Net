"""Read large conventional mmCIF atom tables in chain-aligned Gemmi fragments."""
from __future__ import annotations

import gemmi

from .atom_metadata import AtomMetadata, _cif_records, add_occupancy_records, read_mmcif_atoms
from .network_annotations import add_atom_chain_mappings

LARGE_CIF_BYTES = 64 * 1024**2
CHUNK_BYTES = 4 * 1024**2


def _chain_boundary(payload, offset, end, headers):
    """Only split between complete author chains, never in the middle of a residue."""
    chain = headers.index(b"_atom_site.auth_asym_id")
    model = headers.index(b"_atom_site.pdbx_pdb_model_num")
    start = payload.find(b"\n", offset, end) + 1
    previous = None
    while start and start < end:
        stop = payload.find(b"\n", start, end + 1)
        if stop < 0:
            break
        fields = payload[start:stop].split()
        if len(fields) == len(headers) and fields[0] in (b"ATOM", b"HETATM"):
            # Quoting, missing IDs and leading zeros can change token spelling
            # without changing the chain or model that Gemmi constructs.
            serial = fields[model]
            author = gemmi.cif.as_string(fields[chain].decode("ascii"))
            if serial.isdigit() and author:
                current = serial.lstrip(b"0"), author
                if previous is not None and current != previous:
                    return start
                previous = current
            else:
                previous = None
        else:
            previous = None
        start = stop + 1
    return end


def read_atom_blocks(payload, bounds, block, file_path):
    """Let Gemmi parse every token. Retain one native structure, not the full CIF loop."""
    start, rows, end = bounds
    header = payload[start:rows]
    headers = header.lower().split()[1:]
    structure = gemmi.make_structure_from_block(block)
    mapping, metadata = {}, AtomMetadata()
    total = 0
    # Residue assignment in each fragment needs the source's entity declarations.
    entities = []
    for item in block:
        tag = item.loop.tags[0] if item.loop else item.pair[0] if item.pair else ""
        if tag.lower().startswith(("_entity.", "_entity_poly.", "_struct_asym.")):
            entities.append(item)
    while rows < end:
        stop = end
        if rows + CHUNK_BYTES < end:
            stop = _chain_boundary(payload, rows + CHUNK_BYTES, end, headers)
        fragment = gemmi.cif.read_string(b"data_atoms" + header + payload[rows:stop] + b"\n").sole_block()
        for item in entities:
            fragment.add_item(item)
        total = add_atom_chain_mappings(fragment, mapping, total)
        add_occupancy_records(metadata.occupancies, _cif_records(fragment, metadata), file_path)
        part = read_mmcif_atoms(fragment, payload, rows, stop)
        for model in part:
            target = structure.find_or_add_model(model.num)
            for chain in model:
                target.add_chain(chain)
        rows = stop
    return structure, mapping, metadata
