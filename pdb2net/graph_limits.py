"""Helpers for optional size limits on combined network exports."""

from __future__ import annotations

from typing import Any, Mapping


LIMIT_KEYS = ("max_nodes", "max_edges")


def normalize_combined_graph_limits(raw: Mapping[str, Any] | None) -> dict[str, int | None]:
    """Return validated per-network combined graph limits.

    ``None`` means unlimited. Positive integer values are hard caps. The core
    defaults remain unlimited so existing local runs keep their prior behavior.
    """
    if raw is not None and not isinstance(raw, Mapping):
        raise ValueError("combined_graph_limits must be a JSON object.")
    values = raw or {}
    normalized: dict[str, int | None] = {}
    for key in LIMIT_KEYS:
        value = values.get(key)
        if value is not None and (type(value) is not int or value < 1):
            raise ValueError(f"combined_graph_limits.{key} must be a positive integer or null.")
        normalized[key] = value
    return normalized


def combined_graph_skip(
    *,
    network_kind: str,
    name: str,
    node_count: int,
    edge_count: int,
    limits: Mapping[str, int | None],
) -> dict[str, Any] | None:
    """Describe a skipped combined graph, or return ``None`` when within caps."""
    max_nodes = limits.get("max_nodes")
    max_edges = limits.get("max_edges")
    exceeded = []
    if max_nodes is not None and node_count > max_nodes:
        exceeded.append("max_nodes")
    if max_edges is not None and edge_count > max_edges:
        exceeded.append("max_edges")
    if not exceeded:
        return None

    return {
        "output_type": "network",
        "network_kind": network_kind,
        "name": name,
        "reason": "combined_graph_limit_exceeded",
        "exceeded_limits": exceeded,
        "counts": {"nodes": int(node_count), "edges": int(edge_count)},
        "limits": {"max_nodes": max_nodes, "max_edges": max_edges},
    }
