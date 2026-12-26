"""Configuration loader for PDB2Net.

This module assembles configuration values in ordered layers:
1) base file, 2) OS-specific file, 3) local overrides,
4) an explicit file via environment variable, and 5) environment overrides.

It also performs light post-processing (path expansion, defaults) and
detects headless/container environments to disable GUI-dependent features
(e.g., opening Cytoscape) unless explicitly enabled.
"""
from __future__ import annotations

import copy
import json
import math
import os
import platform
from pathlib import Path
from typing import TYPE_CHECKING, Any, Callable, Dict, Mapping, Tuple

from .graph_limits import normalize_combined_graph_limits

if TYPE_CHECKING:
    config: Dict[str, Any]

SERVER_ENVIRONMENT = {
    "PDB2NET_PDB_FASTA": "pdb_fasta_path",
    "PDB2NET_SIFTS_TSV": "sifts_tsv_path",
    "PDB2NET_UNIPROT_FASTA": "uniprot_fasta_path",
    "PDB2NET_BLAST_DB": "blast_db_path",
    "PDB2NET_TAXONOMY": "taxonomy_path",
    "PDB2NET_BLASTP": "blastp_executable",
    "PDB2NET_BLAST_CACHE_PATH": "blast_cache_path",
}

RESOURCE_LIMIT_FIELDS = (
    "max_input_files",
    "max_total_input_bytes",
    "max_single_input_bytes",
    "max_processing_batch_bytes",
    "max_total_input_expanded_bytes",
    "max_single_input_expanded_bytes",
    "max_detailed_interaction_rows",
    "max_detailed_interaction_bytes",
    "min_output_free_bytes",
)


class ConfigError(ValueError):
    """Raised when a requested configuration cannot be loaded or normalized."""


def validate_sequence_search_timeout(value: Any) -> int | None:
    """A runtime bound, deliberately absent from scientific/search profiles."""
    if value is None:
        return None
    if type(value) is int and value > 0:
        try:
            if math.isfinite(value):
                return value
        except OverflowError:
            pass
    raise ConfigError("sequence_search_timeout_seconds must be null or positive whole seconds.")


def _search_timeout_from_env(value: str) -> int | None:
    return None if value.strip().lower() == "null" else int(value)


def _verbose_enabled() -> bool:
    return os.environ.get("PDB2NET_VERBOSE", "").strip().lower() in {
        "1",
        "true",
        "yes",
        "on",
    }


def _log(msg: str) -> None:
    if _verbose_enabled():
        print(f"[config] {msg}")


def _read_json(p: Path, required: bool = False) -> Dict[str, Any]:
    """Only a genuinely absent optional layer may be skipped."""
    try:
        with p.open("r", encoding="utf-8") as f:
            value = json.load(f)
        if not isinstance(value, dict):
            raise ConfigError(f"Configuration file must contain a JSON object: {p}")
        return value
    except FileNotFoundError as exc:
        if required or p.is_symlink():
            raise ConfigError(f"Configuration file does not exist: {p}") from exc
        _log(f"Info: {p} nicht gefunden.")
        return {}
    except ConfigError:
        raise
    except (OSError, ValueError, RecursionError) as exc:
        raise ConfigError(f"Cannot read JSON configuration {p}: {exc}") from exc


def _deep_merge(base: Dict[str, Any], override: Dict[str, Any]) -> Dict[str, Any]:
    """Recursive deep-merge strategy: values from `override` win; nested dicts are merged in place."""
    for k, v in override.items():
        if isinstance(v, dict) and isinstance(base.get(k), dict):
            _deep_merge(base[k], v)  # type: ignore[index]
        else:
            base[k] = v
    return base


def _section(cfg: Dict[str, Any], name: str) -> Dict[str, Any]:
    value = cfg.setdefault(name, {})
    if not isinstance(value, dict):
        raise ConfigError(f"{name} must be a JSON object.")
    return value


def _bool_from_env(value: str) -> bool:
    normalized = value.strip().lower()
    if normalized in {"1", "true", "yes", "on", "y"}:
        return True
    if normalized in {"0", "false", "no", "off", "n"}:
        return False
    raise ConfigError("expected a Boolean value")


def _worker_from_env(value: str) -> int | str:
    normalized = value.strip().lower()
    if normalized == "auto":
        return "auto"
    parsed = int(normalized)
    if parsed < 1:
        raise ValueError("worker count must be positive")
    return parsed


def normalize_resource_limits(raw: Mapping[str, Any]) -> dict[str, int | None]:
    """Only null or an omitted cap means unlimited."""
    if not isinstance(raw, Mapping):
        raise ConfigError("resource_limits must be a JSON object.")
    limits = {}
    for key in RESOURCE_LIMIT_FIELDS:
        value = raw.get(key)
        if value is not None and (type(value) is not int or value < 1):
            raise ConfigError(f"resource_limits.{key} must be a positive integer or null.")
        limits[key] = value
    return limits


def validate_runtime_options(cfg: Mapping[str, Any]) -> None:
    """Check effective runtime values from files, environment or a direct API call."""
    validate_sequence_search_timeout(cfg.get("sequence_search_timeout_seconds"))
    live = cfg.get("open_in_cytoscape")
    if live is not None and not isinstance(live, bool):
        raise ConfigError("open_in_cytoscape must be true or false.")
    keep = cfg.get("keep_last_n_networks")
    if keep is not None and (type(keep) is not int or keep < 1):
        raise ConfigError("keep_last_n_networks must be null or a positive integer.")

    workers = cfg.get("workers", {})
    if not isinstance(workers, Mapping):
        raise ConfigError("workers must be a JSON object.")
    for key in ("parsing", "blast_threads"):
        value = workers.get(key, "auto")
        if value != "auto" and (type(value) is not int or value < 1):
            raise ConfigError(f"workers.{key} must be 'auto' or a positive integer.")

    blast = cfg.get("blast", {})
    if not isinstance(blast, dict):
        raise ConfigError("blast must be a JSON object.")
    if "use_blastp_short" in blast and not isinstance(blast["use_blastp_short"], bool):
        raise ConfigError("blast.use_blastp_short must be true or false.")
    for key in ("max_target_seqs_default", "max_target_seqs_short", "batch_max_sequences", "batch_max_fasta_bytes"):
        if key in blast and (type(blast[key]) is not int or blast[key] < 1):
            raise ConfigError(f"blast.{key} must be a positive integer.")
    for key in ("short_query_length", "very_short_query_length", "max_hsps"):
        if key in blast and (type(blast[key]) is not int or blast[key] < 0):
            raise ConfigError(f"blast.{key} must be a non-negative integer.")
    fraction = blast.get("max_x_fraction", 0.2)
    if type(fraction) not in (int, float) or not 0 <= fraction <= 1:
        raise ConfigError("blast.max_x_fraction must be a number from 0 to 1.")


def _normalize_path(value: Any) -> Any:
    if isinstance(value, str):
        # Expand ~ and $VARS; no OS-specific path conversion required
        return os.path.expanduser(os.path.expandvars(value))
    return value


def _is_headless_linux() -> bool:
    return platform.system() == "Linux" and not os.environ.get("DISPLAY")


def _is_container() -> bool:
    # simple heuristic for Docker/K8s
    if Path("/.dockerenv").exists():
        return True
    try:
        cgroup = Path("/proc/1/cgroup")
        if cgroup.exists():
            txt = cgroup.read_text(errors="ignore")
            return ("docker" in txt) or ("kubepods" in txt)
    except Exception:
        pass
    return False


def _apply_env_overrides(cfg: Dict[str, Any]) -> None:
    """Apply environment variable overrides to the in-memory config (flat and nested keys)."""
    flat: Dict[str, Tuple[str, Any]] = {
        "PDB2NET_INPUT": ("input_folder_path", str),
        "PDB2NET_OUTPUT": ("output_path", str),
        **{
            name: (config_path, str)
            for name, config_path in SERVER_ENVIRONMENT.items()
        },
        "PDB2NET_CYTO_PATH": ("cytoscape_path", str),
        "PDB2NET_OPEN_IN_CYTOSCAPE": ("open_in_cytoscape", _bool_from_env),
        "PDB2NET_EXPORT_DETAILED_INTERACTIONS": ("export_detailed_interactions", _bool_from_env),
        "PDB2NET_STRUCTURE_ASSEMBLY_POLICY": ("structure_assembly_policy", str),
        "PDB2NET_STRUCTURE_MODEL_POLICY": ("structure_model_policy", str),
        "PDB2NET_REFERENCE_MANIFEST_ID": ("reference_manifest_id", str),
        "PDB2NET_SEQUENCE_SEARCH_TIMEOUT_SECONDS": ("sequence_search_timeout_seconds", _search_timeout_from_env),
        "PDB2NET_USE_EMBEDDED_SIFTS": ("network_annotations.use_embedded_sifts", _bool_from_env),
        "PDB2NET_ANNOTATION_TOOLTIP_FIELDS": (
            "network_annotations.tooltip_fields",
            lambda value: [field.strip() for field in value.split(",") if field.strip()],
        ),
        "PDB2NET_MAX_TOOLTIP_SEGMENTS_PER_DATABASE": (
            "network_annotations.max_tooltip_segments_per_database",
            int,
        ),
    }
    nested: Dict[str, Tuple[str, str, Callable[[str], Any]]] = {
        "PDB2NET_WORKERS_PARSING": ("workers", "parsing", _worker_from_env),
        "PDB2NET_WORKERS_BLAST": ("workers", "blast_threads", _worker_from_env),
        "PDB2NET_CA_RADIUS": ("distance_thresholds", "ca_radius", float),
        "PDB2NET_ALL_ATOMS_RADIUS": ("distance_thresholds", "all_atoms_radius", float),
        "PDB2NET_PP_MIN_CA_NEIGHBORS": (
            "interaction_filters",
            "protein_protein_min_ca_neighbors",
            int,
        ),
        "PDB2NET_PP_MIN_ALL_ATOM_CONTACTS": (
            "interaction_filters",
            "protein_protein_min_all_atom_contacts",
            int,
        ),
        "PDB2NET_PNA_MIN_ALL_ATOM_CONTACTS": (
            "interaction_filters",
            "protein_nucleic_acid_min_all_atom_contacts",
            int,
        ),
        "PDB2NET_NA_MIN_ALL_ATOM_CONTACTS": (
            "interaction_filters",
            "nucleic_acid_min_all_atom_contacts",
            int,
        ),
        "PDB2NET_MAX_INPUT_FILES": ("resource_limits", "max_input_files", int),
        "PDB2NET_MAX_TOTAL_INPUT_BYTES": ("resource_limits", "max_total_input_bytes", int),
        "PDB2NET_MAX_SINGLE_INPUT_BYTES": ("resource_limits", "max_single_input_bytes", int),
        "PDB2NET_MAX_PROCESSING_BATCH_BYTES": (
            "resource_limits",
            "max_processing_batch_bytes",
            int,
        ),
        "PDB2NET_MAX_TOTAL_INPUT_EXPANDED_BYTES": (
            "resource_limits",
            "max_total_input_expanded_bytes",
            int,
        ),
        "PDB2NET_MAX_SINGLE_INPUT_EXPANDED_BYTES": (
            "resource_limits",
            "max_single_input_expanded_bytes",
            int,
        ),
        "PDB2NET_MAX_DETAILED_INTERACTION_ROWS": (
            "resource_limits",
            "max_detailed_interaction_rows",
            int,
        ),
        "PDB2NET_MAX_DETAILED_INTERACTION_BYTES": (
            "resource_limits",
            "max_detailed_interaction_bytes",
            int,
        ),
        "PDB2NET_MIN_OUTPUT_FREE_BYTES": (
            "resource_limits",
            "min_output_free_bytes",
            int,
        ),
        "PDB2NET_COMBINED_MAX_NODES": ("combined_graph_limits", "max_nodes", int),
        "PDB2NET_COMBINED_MAX_EDGES": ("combined_graph_limits", "max_edges", int),
    }

    for env, (key, caster) in flat.items():
        raw = os.environ.get(env)
        if raw:
            try:
                value = caster(raw) if callable(caster) else raw
            except (ConfigError, TypeError, ValueError) as exc:
                raise ConfigError(f"Invalid value for {env}: {exc}") from exc
            if "." in key:
                first, second = key.split(".", 1)
                _section(cfg, first)[second] = value
            else:
                cfg[key] = value

    for env, (k1, k2, caster) in nested.items():
        raw = os.environ.get(env)
        if not raw:
            continue
        try:
            _section(cfg, k1)[k2] = caster(raw)
        except (ConfigError, TypeError, ValueError) as exc:
            raise ConfigError(f"Invalid value for {env}: {exc}") from exc


def _postprocess(cfg: Dict[str, Any], os_key: str) -> None:
    """Normalize paths, set headless/container defaults, and provide fallbacks."""
    for key in [
        "input_folder_path",
        "pdb_fasta_path",
        "uniprot_fasta_path",
        "sifts_tsv_path",
        "output_path",
        "cytoscape_path",
        "blast_db_path",
        "taxonomy_path",
        "blast_cache_path",
        "blastp_executable",
    ]:
        if cfg.get(key):
            cfg[key] = _normalize_path(cfg[key])

    _section(cfg, "networks")
    _section(cfg, "distance_thresholds")

    # Headless/Container => disable Cytoscape by default (unless explicitly set)
    if "open_in_cytoscape" not in cfg or cfg["open_in_cytoscape"] is None:
        if _is_headless_linux() or _is_container():
            cfg["open_in_cytoscape"] = False

    # BLAST fallback: Windows path vs. plain 'blastp' on Unix
    if not cfg.get("blastp_executable"):
        cfg["blastp_executable"] = (
            r"C:\Program Files\NCBI\blast-2.17.0+\bin\blastp.exe"
            if os_key == "windows"
            else "blastp"
        )

    # Keep worker defaults; "auto" is resolved later in the code
    workers = _section(cfg, "workers")
    workers.setdefault("parsing", "auto")
    workers.setdefault("blast_threads", "auto")
    resource_limits = _section(cfg, "resource_limits")
    resource_limits.update(normalize_resource_limits(resource_limits))
    annotations = _section(cfg, "network_annotations")
    annotations.setdefault("use_embedded_sifts", True)
    annotations.setdefault("tooltip_fields", ["uniprot"])
    annotations.setdefault("max_tooltip_segments_per_database", 20)
    combined_limits = _section(cfg, "combined_graph_limits")
    try:
        combined_limits.update(normalize_combined_graph_limits(combined_limits))
    except ValueError as exc:
        raise ConfigError(str(exc)) from exc
    cfg.setdefault("reference_manifest_id", "")
    cfg.setdefault("sequence_search_timeout_seconds", None)
    cfg.setdefault("layout_mode", "python_fast")
    layout_mode = str(cfg["layout_mode"]).strip().lower()
    if layout_mode != "python_fast":
        raise ConfigError("layout_mode must be 'python_fast'.")
    cfg["layout_mode"] = layout_mode
    cfg.setdefault("structure_model_policy", "auto")
    cfg.setdefault("structure_assembly_policy", "auto")
    interaction_filters = _section(cfg, "interaction_filters")
    interaction_filters.setdefault("protein_protein_min_ca_neighbors", 10)
    interaction_filters.setdefault("protein_protein_min_all_atom_contacts", 1)
    interaction_filters.setdefault("protein_nucleic_acid_min_all_atom_contacts", 1)
    interaction_filters.setdefault("nucleic_acid_min_all_atom_contacts", 1)


def _load_config_layers(*, explicit_file: str | os.PathLike[str] | None = None) -> Dict[str, Any]:
    """Merge files and environment before any final command-line choices."""
    root = Path(__file__).resolve().parent
    os_key = {"Windows": "windows", "Linux": "linux", "Darwin": "darwin"}.get(
        platform.system(), platform.system().lower()
    )

    # Configuration directory (default: ./configs)
    cfg_dir = Path(
        _normalize_path(os.environ.get("PDB2NET_CONFIG_DIR") or (root / "configs"))
    )

    candidates: list[Tuple[Path, bool]] = [
        (cfg_dir / "config.base.json", False),
        (cfg_dir / f"config.{os_key}.json", False),
        (cfg_dir / "config.local.json", False),  # git-ignored, highest file-priority within configs/
    ]

    # Legacy fallback (backward compatibility) if nothing in configs/ applies
    legacy = root / "config.json"
    if legacy.exists() and not any(path.exists() for path, _ in candidates):
        candidates.append((legacy, False))

    # Explicit file override via ENV
    env_cfg = explicit_file or os.environ.get("PDB2NET_CONFIG_FILE")
    if env_cfg:
        candidates.append((Path(_normalize_path(os.fspath(env_cfg))), True))

    # Merge in order
    cfg: Dict[str, Any] = {}
    explicit_networks = set()
    for path, required in candidates:
        part = _read_json(path, required=required)
        if path != candidates[0][0] and isinstance(part.get("networks"), dict):
            explicit_networks.update(part["networks"])
        _deep_merge(cfg, part)

    # Environment values have the highest file-independent priority. Normalize
    # paths and derived defaults only after every layer has been applied.
    _apply_env_overrides(cfg)
    if cfg.get("structure_assembly_policy") == "all" and isinstance(cfg.get("networks"), dict):
        for field in ("combined_chain_network", "combined_protein_network"):
            if field not in explicit_networks:
                cfg["networks"][field] = False
    _postprocess(cfg, os_key)

    if _verbose_enabled():
        _log(f"OS={os_key} | headless={_is_headless_linux()} | container={_is_container()}")
        safe = dict(cfg)
        if "cytoscape_path" in safe and isinstance(safe["cytoscape_path"], str) and safe["cytoscape_path"]:
            safe["cytoscape_path"] = "<set>"
        _log("Aktive Schlüssel: " + ", ".join(sorted(safe.keys())))

    return cfg


def load_config(*, explicit_file: str | os.PathLike[str] | None = None) -> Dict[str, Any]:
    """Load and validate base, OS-specific, local, explicit and environment settings in order."""
    cfg = _load_config_layers(explicit_file=explicit_file)
    validate_runtime_options(cfg)
    return cfg


_active_config: Dict[str, Any] = {}
_config_revision = 0


def activate_config(values: Dict[str, Any]) -> Dict[str, Any]:
    """Replace the active process config without changing the shared mapping object."""
    global _config_revision
    snapshot = copy.deepcopy(values)
    _active_config.clear()
    _active_config.update(snapshot)
    _config_revision += 1
    return _active_config


def get_config() -> Dict[str, Any]:
    """Return the active config, loading the default layers on first use."""
    if not _active_config:
        activate_config(load_config())
    return _active_config


def config_revision() -> int:
    """Return the active-config revision for config-dependent runtime caches."""
    return _config_revision


def __getattr__(name: str) -> Any:
    if name == "config":
        return get_config()
    raise AttributeError(name)


__all__ = [
    "ConfigError",
    "SERVER_ENVIRONMENT",
    "activate_config",
    "config",
    "config_revision",
    "get_config",
    "load_config",
]
