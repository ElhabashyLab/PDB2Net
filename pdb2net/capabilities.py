"""Configuration-free description of PDB2Net's server-facing interfaces."""

from __future__ import annotations

from typing import Any

from . import __version__
from .contracts import (
    CAPABILITIES_SCHEMA_VERSION,
    CLI_CONTRACT_VERSION,
    OUTPUT_CONTRACT_VERSION,
    STRUCTURE_FACTS_SCHEMA_VERSION,
)


def capability_document() -> dict[str, Any]:
    """Return stable capabilities without loading machine-local configuration."""
    return {
        "capabilities_schema_version": CAPABILITIES_SCHEMA_VERSION,
        "pdb2net_version": __version__,
        "cli_contract_version": CLI_CONTRACT_VERSION,
        "output_contract_version": OUTPUT_CONTRACT_VERSION,
        "structure_facts_schema_version": STRUCTURE_FACTS_SCHEMA_VERSION,
        "commands": ["run", "capabilities"],
        "input_formats": [
            ".pdb",
            ".cif",
            ".mmcif",
            ".pdb.gz",
            ".cif.gz",
            ".mmcif.gz",
        ],
        "network_outputs": [
            "chain_per_pdb",
            "protein_per_pdb",
            "combined_chain_network",
            "combined_protein_network",
        ],
        "structure_model_policies": ["auto", "first", "all"],
        "features": [
            "headless_cx2",
            "detailed_interactions",
            "embedded_sifts",
            "diamond_uniref90",
            "prepared_structure_analysis",
            "mixed_structure_analysis",
            "biological_assemblies",
            "model_position",
        ],
    }


__all__ = ["capability_document"]
