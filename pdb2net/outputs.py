"""Helpers for per-run output directories and runtime logs."""

from __future__ import annotations

import csv
import hashlib
import json
import math
import os
import re
import shutil
from contextlib import contextmanager
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from typing import Any, Mapping

from . import __version__
from .contracts import OUTPUT_CONTRACT_VERSION
from .input_contract import InputValidationError
from .structure_identity import StructureIdentity

MAX_WEB_SUMMARY_BYTES = 1_000_000
MAX_WEB_ARTIFACTS = 1_000
MAX_WEB_ARTIFACT_BYTES = 512 * 1024 * 1024
MAX_WEB_CSV_BYTES = 3 * 1024 * 1024 * 1024
MAX_WEB_ARTIFACT_TOTAL_BYTES = 7 * 512 * 1024 * 1024
_FORBIDDEN_CX1_ASPECTS = {"nodeAttributes", "edgeAttributes", "cartesianLayout"}
_CX2_ASPECT_ORDER = (
    "metaData",
    "attributeDeclarations",
    "networkAttributes",
    "nodes",
    "edges",
    "visualProperties",
    "status",
)


@dataclass(frozen=True)
class RunOutputPaths:
    """Filesystem locations created for a single pipeline run."""

    run_output_path: str
    combined_dir: str
    protein_dir: str
    chain_dir: str
    distances_dir: str
    log_file: str
    manifest_file: str
    summary_file: str


def validate_output_roots(internal: str, web_output_dir: str | None) -> None:
    """Keep local manifests and artifacts outside the public directory tree."""
    if not web_output_dir:
        return
    local = Path(internal).resolve()
    public = Path(web_output_dir).resolve()
    if local.is_relative_to(public) or public.is_relative_to(local):
        raise InputValidationError(
            "OVERLAPPING_OUTPUT_PATHS", "Internal and web output directories must be separate."
        )


def reserve_run_output_paths(paths: RunOutputPaths) -> None:
    """Claim an unused run directory before consuming any prepared input."""
    root = Path(paths.run_output_path)
    directories = (Path(paths.combined_dir), Path(paths.protein_dir), Path(paths.chain_dir), Path(paths.distances_dir))
    targets = (*directories, Path(paths.log_file), Path(paths.manifest_file), Path(paths.summary_file))
    if (
        root.is_symlink() or not root.is_dir()
        or len(set(targets)) != len(targets)
        or any(p.parent != root or p.name == ".." for p in targets)
        or any(p.is_symlink() or not p.is_dir() for p in directories)
    ):
        raise InputValidationError(
            "INVALID_RUN_OUTPUT_PATHS", "Run outputs must use distinct paths in a single regular run directory."
        )
    if any(entry not in directories for entry in root.iterdir()) or any(any(p.iterdir()) for p in directories):
        raise InputValidationError(
            "RUN_OUTPUT_DIR_NOT_EMPTY", "Prepared analysis requires a fresh, empty run directory."
        )
    # Two callers may both have seen the empty layout. The single winner
    # fills this same file with its eventual success or failure manifest.
    try:
        Path(paths.manifest_file).touch(exist_ok=False)
    except FileExistsError as exc:
        raise InputValidationError("RUN_OUTPUT_DIR_NOT_EMPTY", "Another run claimed this directory.") from exc


def create_run_output_paths(base_output_path: str, timestamp: str | None = None) -> RunOutputPaths:
    """Create and return the standard output folders for one run."""
    run_timestamp = timestamp or datetime.now().strftime("%Y-%m-%d_%H-%M-%S")
    os.makedirs(base_output_path, exist_ok=True)
    collision_index = 1
    while True:
        directory_name = run_timestamp if collision_index == 1 else f"{run_timestamp}_{collision_index}"
        run_output_path = os.path.join(base_output_path, directory_name)
        try:
            os.mkdir(run_output_path)
            break
        except FileExistsError:
            collision_index += 1

    combined_dir = os.path.join(run_output_path, "combined")
    protein_dir = os.path.join(run_output_path, "protein")
    chain_dir = os.path.join(run_output_path, "chain")
    distances_dir = os.path.join(run_output_path, "distances")

    for directory in (combined_dir, protein_dir, chain_dir, distances_dir):
        os.mkdir(directory)

    return RunOutputPaths(
        run_output_path=run_output_path,
        combined_dir=combined_dir,
        protein_dir=protein_dir,
        chain_dir=chain_dir,
        distances_dir=distances_dir,
        log_file=os.path.join(run_output_path, "runtime_analysis.txt"),
        manifest_file=os.path.join(run_output_path, "manifest.json"),
        summary_file=os.path.join(run_output_path, "run_summary.json"),
    )


def _sorted_files(directory: str, suffix: str | tuple[str, ...]) -> list[str]:
    """Return generated files with stable ordering for manifests."""
    root = Path(directory)
    if not root.exists():
        return []
    return [str(path) for path in sorted(root.iterdir()) if path.name.endswith(suffix) and path.is_file()]


def collect_generated_outputs(output_paths: RunOutputPaths) -> dict[str, Any]:
    """Collect generated run artifacts without changing the internal layout."""
    network_files = [
        path
        for directory in (output_paths.combined_dir, output_paths.protein_dir, output_paths.chain_dir)
        for path in _sorted_files(directory, (".cx2", ".graphml", "_nodes.csv", "_edges.csv"))
    ]
    interaction_csv_files = _sorted_files(output_paths.distances_dir, ".csv")
    runtime_analysis = output_paths.log_file if Path(output_paths.log_file).exists() else None

    return {
        "network_files": network_files,
        "interaction_csv_files": interaction_csv_files,
        "runtime_analysis": runtime_analysis,
        "counts": {
            "network_files": len(network_files),
            "interaction_csv_files": len(interaction_csv_files),
        },
    }


def write_runtime_analysis(
    log_file: str,
    sum_times: Mapping[str, float],
    total_time: float,
) -> None:
    """Write the existing runtime summary file for a run."""
    with open(log_file, "w", encoding="utf-8") as handle:
        handle.write("===== PDB2Net Batch Log =====\n\n")
        handle.write("Timing (total):\n")
        handle.write(f"- Parsing:                 {sum_times['parsing']:.1f} sec\n")
        handle.write(f"- Classification (SIFTS):  {sum_times['sifts']:.1f} sec\n")
        handle.write(f"- Classification (BLAST):  {sum_times['blast']:.1f} sec\n")
        handle.write(f"- Interaction:             {sum_times['interaction']:.1f} sec\n")
        handle.write(f"- Network export:          {sum_times['networks']:.1f} sec\n")
        handle.write(f"- Total:                   {total_time:.1f} sec\n")
        handle.write("\n===============================\n")


def _variant_files(inputs, generated, config):
    """Bind the actual portable filenames to coordinate selections, including shortened IDs."""
    from .artifact_names import portable_artifact_stem

    networks = {Path(p).name for p in generated.get("network_files", [])}
    tables = {Path(p).name for p in generated.get("interaction_csv_files", [])}
    multi = str(config.get("structure_model_policy", "auto")).strip().lower() == "all"
    for entry in inputs:
        for variant in entry.get("variants", []):
            label = variant["label"]
            table = portable_artifact_stem(label + "_detailed_interactions") + ".csv"
            files = {}
            if table in tables:
                files[table] = "contacts"
            for kind, prefix in (("chain", "Chain_Interaction_Network_"), ("protein", "Protein_Network_")):
                for number in variant["models"] if multi and kind == "chain" else [None]:
                    stem = portable_artifact_stem(prefix + label + (f"_model{number}" if number else ""))
                    for suffix in (".cx2", ".graphml", "_nodes.csv", "_edges.csv"):
                        if stem + suffix in networks:
                            files[stem + suffix] = number or kind
            variant["files"] = files


def write_run_manifest(
    manifest_file: str,
    *,
    input_files: list[str],
    output_paths: RunOutputPaths,
    config_snapshot: Mapping[str, Any],
    status: str,
    started_at: str,
    finished_at: str,
    total_time: float,
    errors: list[Any] | None = None,
    warnings: list[Any] | None = None,
    input_path: str | None = None,
    generated_outputs: Mapping[str, Any] | None = None,
    extra_counts: Mapping[str, Any] | None = None,
    annotations: Mapping[str, Any] | None = None,
    references: Mapping[str, Any] | None = None,
    resources: Mapping[str, Any] | None = None,
    skipped_outputs: list[Mapping[str, Any]] | None = None,
    identities: list[Mapping[str, Any]] | None = None,
    structure_inputs: list[Mapping[str, Any]] | None = None,
    prepared_inputs: Mapping[str, Any] | None = None,
) -> None:
    """Write an additive per-run manifest for webserver/job tracking."""
    generated = dict(generated_outputs or collect_generated_outputs(output_paths))
    _variant_files(structure_inputs or [], generated, config_snapshot)
    counts = {
        "input_files": len(input_files),
        **dict(generated.get("counts", {})),
        **dict(extra_counts or {}),
    }
    manifest = {
        "output_contract_version": OUTPUT_CONTRACT_VERSION,
        "pdb2net_version": __version__,
        "status": status,
        "started_at": started_at,
        "finished_at": finished_at,
        "total_seconds": round(float(total_time), 3),
        "input_files": list(input_files),
        "input_path": input_path,
        "identities": [dict(entry) for entry in (identities or [])],
        "structure_inputs": [dict(entry) for entry in (structure_inputs or [])],
        "prepared_inputs": dict(prepared_inputs) if prepared_inputs is not None else None,
        "outputs": {
            "run_output_path": output_paths.run_output_path,
            "combined_dir": output_paths.combined_dir,
            "protein_dir": output_paths.protein_dir,
            "chain_dir": output_paths.chain_dir,
            "distances_dir": output_paths.distances_dir,
            "runtime_analysis": output_paths.log_file,
            "network_files": list(generated.get("network_files", [])),
            "interaction_csv_files": list(generated.get("interaction_csv_files", [])),
        },
        "counts": counts,
        "annotations": dict(annotations or {}),
        "references": dict(references or {}),
        "resources": dict(resources or {}),
        "skipped_outputs": [dict(entry) for entry in (skipped_outputs or [])],
        "config": dict(config_snapshot),
        "errors": list(errors or []),
        "warnings": list(warnings or []),
    }

    with open(manifest_file, "w", encoding="utf-8") as handle:
        json.dump(manifest, handle, ensure_ascii=False, indent=2)


def write_run_summary(output_paths: RunOutputPaths, manifest_file: str | None = None) -> None:
    """Mirror the run manifest to the stable run_summary.json filename."""
    source = Path(manifest_file or output_paths.manifest_file)
    if source.exists():
        shutil.copy2(source, output_paths.summary_file)


def _rollback_publication(created: dict[Path, os.stat_result], error: BaseException) -> None:
    """Keep the original error and leave files replaced by another writer alone."""
    for path, identity in reversed(created.items()):
        try:
            if os.path.samestat(path.lstat(), identity):
                path.unlink()
        except FileNotFoundError:
            pass
        except OSError as cleanup_error:
            error.add_note(f"Could not remove {path.name} during rollback: {cleanup_error}")


@contextmanager
def _new_public_file(path: Path, created: dict[Path, os.stat_result]):
    """Register an exclusive creation even if the first stat is interrupted."""
    with path.open("xb") as handle:
        try:
            created[path] = os.fstat(handle.fileno())
        except BaseException as error:
            # The descriptor still identifies our file even if another writer
            # has replaced its name. Recover its identity before closing it.
            try:
                created[path] = os.stat(handle.fileno())
            except OSError as cleanup_error:
                error.add_note(f"Could not identify {path.name} for rollback: {cleanup_error}")
            raise
        yield handle


def _copy_unique(source: Path, destination_dir: Path, created: dict[Path, os.stat_result]) -> Path:
    """Copy a file into a flat directory, preserving names unless a collision occurs."""
    if source.is_symlink() or not source.is_file():
        raise InputValidationError(
            "UNSAFE_WEB_ARTIFACT",
            f"Generated artifact is missing or is a symlink: {source.name}",
        )
    candidate = destination_dir / source.name
    index = 1
    while True:
        try:
            with _new_public_file(candidate, created):
                break
        except FileExistsError:
            index += 1
            candidate = destination_dir / f"{source.stem}_{index}{source.suffix}"
    shutil.copy2(source, candidate)
    return candidate


def _create_web_output_directories(web_root: Path) -> tuple[Path, Path]:
    """Reserve an absent or explicitly empty web-output directory for one run."""
    if web_root.is_symlink():
        raise InputValidationError(
            "INVALID_WEB_OUTPUT_DIR",
            "Web output must be a regular directory, not a symbolic link.",
        )
    if web_root.exists():
        if not web_root.is_dir():
            raise InputValidationError(
                "INVALID_WEB_OUTPUT_DIR",
                "Web output must be a directory.",
            )
        if any(web_root.iterdir()):
            raise InputValidationError(
                "WEB_OUTPUT_DIR_NOT_EMPTY",
                "Web output must be absent or empty before a run starts.",
            )
    else:
        try:
            web_root.mkdir(parents=True)
        except FileExistsError as exc:
            raise InputValidationError(
                "WEB_OUTPUT_DIR_NOT_EMPTY",
                "Web output was claimed by another run.",
            ) from exc

    networks_dir = web_root / "networks"
    interactions_dir = web_root / "interactions"
    try:
        networks_dir.mkdir()
        interactions_dir.mkdir()
    except FileExistsError as exc:
        raise InputValidationError(
            "WEB_OUTPUT_DIR_NOT_EMPTY",
            "Web output was claimed by another run.",
        ) from exc
    return networks_dir, interactions_dir


def reserve_web_output_directory(web_output_dir: str) -> None:
    """Reserve a fresh web-output directory before processing starts."""
    _create_web_output_directories(Path(web_output_dir))


def _reserved_web_output_directories(web_root: Path) -> tuple[Path, Path]:
    """Return the safe artifact directories reserved earlier by this run."""
    if web_root.is_symlink() or not web_root.is_dir():
        raise InputValidationError(
            "INVALID_WEB_OUTPUT_DIR",
            "Reserved web output is no longer a regular directory.",
        )
    networks_dir = web_root / "networks"
    interactions_dir = web_root / "interactions"
    if any(
        directory.is_symlink() or not directory.is_dir()
        for directory in (networks_dir, interactions_dir)
    ):
        raise InputValidationError(
            "INVALID_WEB_OUTPUT_DIR",
            "Reserved web output directories are missing or unsafe.",
        )
    return networks_dir, interactions_dir


def _safe_input_label(value: object, *, fallback: str = "input") -> str:
    """Return a portable public label without exposing a server-side path."""
    raw = str(value or "").replace("\x00", "").strip()
    if raw.startswith("pdb:") and "/" not in raw and "\\" not in raw:
        label = raw
    else:
        label = raw.replace("\\", "/").rsplit("/", 1)[-1]
    label = "".join(character for character in label if character >= " " and character != "\x7f")
    encoded = label.encode("utf-8")
    if not label:
        return fallback
    if len(encoded) > 512:
        encoded = encoded[:512]
        label = encoded.decode("utf-8", errors="ignore") or fallback
    return label


def _redact_text(value: object, *, maximum: int = 1_000) -> str:
    """Remove path-shaped substrings from a public diagnostic string."""
    text = str(value or "").replace("\x00", "")
    text = re.sub(r"(?<![A-Za-z0-9_])/(?:[^\s,;:]+/)+([^\s,;:]+)", r"\1", text)
    text = re.sub(r"(?i)(?<![A-Za-z0-9_])[A-Z]:\\(?:[^\s,;:]+\\)+([^\s,;:]+)", r"\1", text)
    return text[:maximum]


def _public_error_message(code: str, message: str) -> str:
    # Free-form exceptions can include a private filename with no separators.
    # Keep the original text in the internal run manifest.
    if code == "ConfigError" and (field := re.match(r"^([a-z_]+(?:\.[a-z_]+)?) must be ", message)):
        return f"Invalid setting: {field[1]}."
    return {
        "RUN_INTERRUPTED": "RUN_INTERRUPTED: Run interrupted by user.",
        "REFERENCE_FILE_MISSING": "A required reference file is unavailable.",
        "INPUT_PATH_NOT_FOUND": "The input location is unavailable.",
        "NO_VALID_INPUT_FILES": "No supported structure files were found.",
        "NO_VALID_CHAINS": "No usable chains remained. Check the file diagnostics.",
        "NO_PARSEABLE_STRUCTURES": "No usable structures remained. Check the file diagnostics.",
        "DUPLICATE_STRUCTURE_IDENTITY": "Two inputs identify the same structure.",
        "MODEL_UNAVAILABLE": "The requested model is unavailable.",
        "ASSEMBLY_UNAVAILABLE": "The requested assembly is unavailable.",
    }.get(code, "Analysis stopped. See the error code for details.")


def _public_diagnostics(entries: object, *, errors: bool = False) -> list[dict[str, Any]]:
    if not isinstance(entries, list):
        return []
    public: list[dict[str, Any]] = []
    ordinary_count = 0
    for entry in entries:
        if not isinstance(entry, Mapping):
            continue
        # Never silently truncate the per-file report. Keep the existing cap
        # for unrelated diagnostics; Web admission already bounds input count.
        if entry.get("code") not in (
            "INPUT_FILE_SKIPPED", "NEGATIVE_OCCUPANCY_ATOMS_SKIPPED",
            "DETAILED_INTERACTION_ROW_LIMIT_EXCEEDED", "DETAILED_INTERACTION_BYTE_LIMIT_EXCEEDED",
        ):
            ordinary_count += 1
            if ordinary_count > 100:
                continue
        code = str(entry.get("code") or "UNKNOWN")[:100]
        message = str(entry.get("message") or "")
        item: dict[str, Any] = {
            "code": code, "message": _public_error_message(code, message) if errors else _redact_text(message),
        }
        if isinstance(entry.get("output"), str):
            item["output"] = _safe_input_label(entry["output"], fallback="output")
        public.append(item)
    return public


def _public_config(value: object) -> dict[str, Any]:
    """Expose public analysis choices and the effective operator search limit."""
    raw = value if isinstance(value, Mapping) else {}
    allowed = (
        "networks",
        "network_annotations",
        "distance_thresholds",
        "interaction_filters",
        "structure_model_policy",
        "structure_assembly_policy",
        "export_detailed_interactions",
        "sequence_search_timeout_seconds",
    )
    result: dict[str, Any] = {}
    for key in allowed:
        item = raw.get(key)
        if isinstance(item, Mapping):
            result[key] = dict(item)
        elif key in raw:
            result[key] = item
    return result


def _public_references(value: object) -> dict[str, Any]:
    raw = value if isinstance(value, Mapping) else {}
    result: dict[str, Any] = {"manifest_id": raw.get("manifest_id")}
    if raw.get("sifts_release"):
        result["sifts_release"] = raw["sifts_release"]
    return result


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(1024 * 1024):
            digest.update(chunk)
    return digest.hexdigest()


def _json_without_nonfinite(path: Path) -> Any:
    def reject_constant(value: str) -> None:
        raise ValueError(f"Non-finite JSON number {value} is not allowed.")

    with path.open("r", encoding="utf-8") as handle:
        return json.load(handle, parse_constant=reject_constant)


def _cx2_counts(path: Path) -> tuple[int, int]:
    """Validate the native CX2 aspects written by Core and return node/edge counts."""
    try:
        document = _json_without_nonfinite(path)
    except (OSError, UnicodeError, json.JSONDecodeError, ValueError) as exc:
        raise InputValidationError("INVALID_CX2_ARTIFACT", f"Invalid CX2 artifact {path.name}.") from exc
    if not isinstance(document, list) or len(document) < 5:
        raise InputValidationError("INVALID_CX2_ARTIFACT", f"Invalid CX2 document {path.name}.")
    header = document[0]
    if header != {"CXVersion": "2.0", "hasFragments": False}:
        raise InputValidationError("INVALID_CX2_ARTIFACT", f"CX2 version is invalid in {path.name}.")
    aspects: dict[str, Any] = {}
    aspect_order: list[str] = []
    for block in document[1:]:
        if not isinstance(block, dict) or len(block) != 1:
            raise InputValidationError(
                "INVALID_CX2_ARTIFACT", f"CX2 aspect blocks must have one field in {path.name}."
            )
        name, values = next(iter(block.items()))
        if name in aspects:
            raise InputValidationError("INVALID_CX2_ARTIFACT", f"Duplicate CX2 aspect {name} in {path.name}.")
        aspects[name] = values
        aspect_order.append(name)
    if tuple(aspect_order) != _CX2_ASPECT_ORDER:
        raise InputValidationError(
            "INVALID_CX2_ARTIFACT", f"CX2 native aspects are missing or out of order in {path.name}."
        )
    forbidden = _FORBIDDEN_CX1_ASPECTS.intersection(aspects)
    if forbidden:
        raise InputValidationError("INVALID_CX2_ARTIFACT", f"CX1-style aspects are forbidden in {path.name}.")
    nodes = aspects.get("nodes")
    edges = aspects.get("edges")
    if not isinstance(nodes, list) or not isinstance(edges, list):
        raise InputValidationError("INVALID_CX2_ARTIFACT", f"CX2 nodes/edges are missing in {path.name}.")
    node_ids: set[int] = set()
    declarations = aspects.get("attributeDeclarations")
    if (
        not isinstance(declarations, list)
        or len(declarations) != 1
        or not isinstance(declarations[0], dict)
        or set(declarations[0]) != {"networkAttributes", "nodes", "edges"}
        or any(not isinstance(declarations[0][scope], dict) for scope in declarations[0])
    ):
        raise InputValidationError(
            "INVALID_CX2_ARTIFACT", f"CX2 attribute declarations are invalid in {path.name}."
        )
    declared = declarations[0]
    supported_types = {"string", "long", "integer", "double", "boolean"}
    for scope in declared.values():
        if any(
            not isinstance(specification, dict)
            or set(specification) != {"d"}
            or specification.get("d") not in supported_types
            for specification in scope.values()
        ):
            raise InputValidationError(
                "INVALID_CX2_ARTIFACT", f"CX2 attribute declarations are invalid in {path.name}."
            )

    def declared_value(scope: str, key: str, value: object) -> bool:
        specification = declared[scope].get(key)
        if not isinstance(specification, dict):
            return False
        data_type = specification.get("d")
        if data_type == "string":
            return isinstance(value, str)
        if data_type == "boolean":
            return isinstance(value, bool)
        if data_type in {"integer", "long"}:
            limit = 2**31 if data_type == "integer" else 2**63
            return type(value) is int and -limit <= value < limit
        if data_type == "double":
            return (
                isinstance(value, (int, float))
                and not isinstance(value, bool)
                and math.isfinite(float(value))
            )
        return False

    network_attributes = aspects.get("networkAttributes")
    visual_properties = aspects.get("visualProperties")
    if (
        not isinstance(network_attributes, list)
        or len(network_attributes) != 1
        or not isinstance(network_attributes[0], dict)
        or not set(network_attributes[0]).issubset(declared["networkAttributes"])
        or any(
            not declared_value("networkAttributes", key, value)
            for key, value in network_attributes[0].items()
        )
        or not isinstance(visual_properties, list)
        or len(visual_properties) != 1
        or not isinstance(visual_properties[0], dict)
    ):
        raise InputValidationError("INVALID_CX2_ARTIFACT", f"CX2 core aspects are invalid in {path.name}.")

    for expected_id, node in enumerate(nodes):
        if not isinstance(node, dict) or set(node) != {"id", "x", "y", "v"}:
            raise InputValidationError("INVALID_CX2_ARTIFACT", f"CX2 node fields are invalid in {path.name}.")
        node_id = node.get("id")
        if isinstance(node_id, bool) or not isinstance(node_id, int) or node_id != expected_id:
            raise InputValidationError("INVALID_CX2_ARTIFACT", f"CX2 node IDs are invalid in {path.name}.")
        if (
            not isinstance(node.get("v"), dict)
            or "id" in node["v"]
            or not set(node["v"]).issubset(declared["nodes"])
            or any(
                not declared_value("nodes", key, value)
                for key, value in node["v"].items()
            )
        ):
            raise InputValidationError("INVALID_CX2_ARTIFACT", f"CX2 node attributes are invalid in {path.name}.")
        if any(
            isinstance(node.get(axis), bool)
            or not isinstance(node.get(axis), (int, float))
            or not math.isfinite(float(node[axis]))
            for axis in ("x", "y")
        ):
            raise InputValidationError("INVALID_CX2_ARTIFACT", f"CX2 coordinates are invalid in {path.name}.")
        node_ids.add(node_id)
    edge_ids: set[int] = set()
    for expected_id, edge in enumerate(edges):
        if not isinstance(edge, dict) or set(edge) != {"id", "s", "t", "v"}:
            raise InputValidationError("INVALID_CX2_ARTIFACT", f"CX2 edge fields are invalid in {path.name}.")
        edge_id = edge.get("id")
        if isinstance(edge_id, bool) or not isinstance(edge_id, int) or edge_id != expected_id:
            raise InputValidationError("INVALID_CX2_ARTIFACT", f"CX2 edge IDs are invalid in {path.name}.")
        if (
            type(edge["s"]) is not int
            or type(edge["t"]) is not int
            or edge["s"] not in node_ids
            or edge["t"] not in node_ids
            or edge.get("s") == edge.get("t")
            or not isinstance(edge.get("v"), dict)
            or "id" in edge["v"]
            or not set(edge["v"]).issubset(declared["edges"])
            or any(
                not declared_value("edges", key, value)
                for key, value in edge["v"].items()
            )
        ):
            raise InputValidationError("INVALID_CX2_ARTIFACT", f"CX2 edge endpoints are invalid in {path.name}.")
        edge_ids.add(edge_id)
    metadata = aspects.get("metaData")
    if not isinstance(metadata, list):
        raise InputValidationError("INVALID_CX2_ARTIFACT", f"CX2 metadata is missing in {path.name}.")
    metadata_counts = {
        entry.get("name"): entry.get("elementCount")
        for entry in metadata
        if isinstance(entry, dict)
    }
    expected_metadata = {
        "attributeDeclarations": len(declarations),
        "networkAttributes": len(network_attributes),
        "nodes": len(nodes),
        "edges": len(edges),
        "visualProperties": len(visual_properties),
    }
    if metadata_counts != expected_metadata:
        raise InputValidationError("INVALID_CX2_ARTIFACT", f"CX2 metadata counts are invalid in {path.name}.")
    if document[-1] != {"status": [{"error": "", "success": True}]}:
        raise InputValidationError("INVALID_CX2_ARTIFACT", f"CX2 success status is invalid in {path.name}.")
    return len(nodes), len(edges)


def _csv_counts(path: Path) -> tuple[int, list[str]]:
    try:
        with path.open("r", encoding="utf-8", newline="") as handle:
            reader = csv.reader(handle)
            header = next(reader)
            if not header or any(not column for column in header) or len(set(header)) != len(header):
                raise ValueError("invalid header")
            rows = 0
            for row in reader:
                if len(row) != len(header):
                    raise ValueError("invalid row width")
                rows += 1
    except (OSError, UnicodeError, csv.Error, StopIteration, ValueError) as exc:
        raise InputValidationError("INVALID_CSV_ARTIFACT", f"Invalid CSV artifact {path.name}.") from exc
    return rows, header


def _artifact_metadata(path: Path, *, kind: str) -> dict[str, Any]:
    size = path.stat().st_size
    if size > (MAX_WEB_CSV_BYTES if kind == "interaction" else MAX_WEB_ARTIFACT_BYTES):
        raise InputValidationError("WEB_ARTIFACT_TOO_LARGE", f"Artifact {path.name} exceeds the size limit.")
    record: dict[str, Any] = {
        "size_bytes": size,
        "sha256": _sha256_file(path),
    }
    if kind == "network":
        record["nodes"], record["edges"] = _cx2_counts(path)
    else:
        record["rows"], record["columns"] = _csv_counts(path)
    return record


def _public_input_metadata(internal_summary: Mapping[str, Any], *, success: bool) -> tuple[list[str], list[dict[str, Any]], list[dict[str, Any]]]:
    raw_files = internal_summary.get("input_files")
    raw_identities = internal_summary.get("identities")
    raw_structures = internal_summary.get("structure_inputs")
    if not isinstance(raw_files, list) or not isinstance(raw_identities, list) or not isinstance(raw_structures, list):
        raise InputValidationError("INVALID_WEB_OUTPUT_CONTRACT", "Input metadata arrays are invalid.")
    files = [_safe_input_label(value, fallback=f"input-{index + 1}") for index, value in enumerate(raw_files)]
    identities: list[dict[str, Any]] = []
    for value in raw_identities:
        if not isinstance(value, Mapping):
            continue
        try:
            identity = StructureIdentity.from_mapping(value)
        except (TypeError, ValueError) as exc:
            raise InputValidationError(
                "INVALID_WEB_OUTPUT_CONTRACT", "Input identity metadata is invalid."
            ) from exc
        normalized = identity.as_dict()
        if dict(value) != normalized:
            raise InputValidationError(
                "INVALID_WEB_OUTPUT_CONTRACT", "Input identity fields are not canonical."
            )
        identities.append(normalized)
    structures: list[dict[str, Any]] = []
    for index, value in enumerate(raw_structures):
        if not isinstance(value, Mapping):
            continue
        fields = {"file", "identity", "format", "kind", "embedded_annotation_counts"}
        if "source_sha256" in value:
            if not isinstance(value["source_sha256"], str) or not re.fullmatch(r"[a-f0-9]{64}", value["source_sha256"]):
                raise InputValidationError("INVALID_WEB_OUTPUT_CONTRACT", "Invalid structure content digest.")
            fields.add("source_sha256")
        if "alphafold" in value:
            model = StructureIdentity.from_mapping(identities[index]).alphafold_model if index < len(identities) else None
            if model is None or value["alphafold"] != model:
                raise InputValidationError("INVALID_WEB_OUTPUT_CONTRACT", "Inconsistent AlphaFold model metadata.")
            fields.add("alphafold")
        if set(value) not in (fields, fields | {"coordinates", "variants"}):
            raise InputValidationError(
                "INVALID_WEB_OUTPUT_CONTRACT", "Structure input descriptor fields are invalid."
            )
        counts = value.get("embedded_annotation_counts")
        if (
            not isinstance(counts, Mapping)
            or set(counts) != {"uniprot", "pfam", "cath", "scop2"}
            or any(
                isinstance(count, bool) or not isinstance(count, int) or count < 0
                for count in counts.values()
            )
        ):
            raise InputValidationError(
                "INVALID_WEB_OUTPUT_CONTRACT", "Embedded annotation counts are invalid."
            )
        input_format = value.get("format")
        input_kind = value.get("kind")
        if input_format not in {"pdb", "mmcif"} or input_kind not in {
            "pdb",
            "mmcif",
            "nextgen_enriched_mmcif",
        }:
            raise InputValidationError(
                "INVALID_WEB_OUTPUT_CONTRACT", "Structure input format metadata is invalid."
            )
        public = {
            "file": _safe_input_label(value.get("file"), fallback=f"input-{index + 1}"),
            "identity": dict(value.get("identity")) if isinstance(value.get("identity"), Mapping) else {},
            "format": input_format,
            "kind": input_kind,
            "embedded_annotation_counts": dict(counts),
        }
        if "coordinates" in value:
            public.update(coordinates=value["coordinates"], variants=value["variants"])
        for key in ("alphafold", "source_sha256"):
            if key in value:
                public[key] = value[key]
        structures.append(public)
    if success:
        if not files or len(files) != len(identities) or len(files) != len(structures):
            raise InputValidationError(
                "INVALID_WEB_OUTPUT_CONTRACT",
                "Successful web summaries require one ordered identity and structure descriptor per input.",
            )
        keys: list[str] = []
        for index, (identity, structure) in enumerate(zip(identities, structures)):
            key = identity.get("key")
            if (
                not isinstance(key, str)
                or not key
                or structure.get("identity") != identity
                or structure.get("file") != files[index]
            ):
                raise InputValidationError("INVALID_WEB_OUTPUT_CONTRACT", "Input identities are inconsistent.")
            keys.append(key)
        if len(set(keys)) != len(keys):
            raise InputValidationError("INVALID_WEB_OUTPUT_CONTRACT", "Input identities are not unique.")
    return files, identities, structures


def _write_public_summary(
    path: Path, summary: Mapping[str, Any], *, created: dict[Path, os.stat_result] | None = None,
) -> None:
    serialized = json.dumps(summary, ensure_ascii=False, indent=2, allow_nan=False).encode("utf-8") + b"\n"
    if len(serialized) > MAX_WEB_SUMMARY_BYTES:
        raise InputValidationError("WEB_SUMMARY_TOO_LARGE", "Public summary exceeds the 1 MiB contract limit.")
    temporary = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    temporary_files: dict[Path, os.stat_result] = {}
    try:
        with _new_public_file(temporary, temporary_files) as handle:
            handle.write(serialized)
            handle.flush()
            os.fsync(handle.fileno())
        if path.exists() or path.is_symlink():
            raise InputValidationError("WEB_OUTPUT_DIR_NOT_EMPTY", "A public summary already exists.")
        if created is not None:
            created[path] = temporary_files[temporary]
        os.replace(temporary, path)
        # Windows cannot open directories this way; the file itself is fsynced
        # above. Preserve directory durability and error propagation on POSIX.
        if os.name != "nt":
            descriptor = os.open(path.parent, os.O_RDONLY)
            try:
                os.fsync(descriptor)
            finally:
                os.close(descriptor)
    except BaseException as error:
        _rollback_publication(temporary_files, error)
        raise


def collect_web_outputs(
    output_paths: RunOutputPaths,
    web_output_dir: str,
    *,
    web_output_prepared: bool = False,
) -> dict[str, Any]:
    """Copy run artifacts into the stable filesystem contract for web workers."""
    validate_output_roots(output_paths.run_output_path, web_output_dir)
    web_root = Path(web_output_dir)

    source_summary = Path(output_paths.summary_file)
    if not source_summary.exists():
        source_summary = Path(output_paths.manifest_file)
    internal_summary = {}
    if source_summary.exists():
        internal_summary = json.loads(source_summary.read_text(encoding="utf-8"))

    status = internal_summary.get("status", "failed")
    success = status == "success"
    input_files, identities, structure_inputs = _public_input_metadata(internal_summary, success=success)
    if success and internal_summary.get("errors"):
        raise InputValidationError("INVALID_WEB_OUTPUT_CONTRACT", "Successful runs must not contain errors.")
    references = _public_references(internal_summary.get("references"))
    if success and (
        not isinstance(references.get("manifest_id"), str)
        or not str(references["manifest_id"]).strip()
    ):
        raise InputValidationError("INVALID_WEB_OUTPUT_CONTRACT", "Successful runs require a reference manifest ID.")

    # Failed/partial manifests are diagnostic-only.  Decide that before any
    # generated file is copied so a failed run cannot leave unlisted public
    # artifacts behind.
    generated = collect_generated_outputs(output_paths) if success else {
        "network_files": [],
        "interaction_csv_files": [],
        "runtime_analysis": None,
    }
    # The web contract carries original CX2 only. Other formats stay in the local run.
    network_sources = [Path(path) for path in generated["network_files"] if path.endswith(".cx2")]
    interaction_sources = [Path(path) for path in generated["interaction_csv_files"]]
    artifact_sources = network_sources + interaction_sources
    if len(artifact_sources) > MAX_WEB_ARTIFACTS:
        raise InputValidationError("TOO_MANY_WEB_ARTIFACTS", "Web output exceeds the 1,000-artifact limit.")
    artifact_source_bytes = 0
    for source in artifact_sources:
        if source.is_symlink() or not source.is_file():
            raise InputValidationError(
                "UNSAFE_WEB_ARTIFACT",
                f"Generated artifact is missing or is a symlink: {source.name}",
            )
        size = source.stat().st_size
        maximum = MAX_WEB_CSV_BYTES if source in interaction_sources else MAX_WEB_ARTIFACT_BYTES
        if size > maximum:
            raise InputValidationError(
                "WEB_ARTIFACT_TOO_LARGE", f"Artifact {source.name} exceeds the size limit."
            )
        artifact_source_bytes += size
    if artifact_source_bytes > MAX_WEB_ARTIFACT_TOTAL_BYTES:
        raise InputValidationError("WEB_ARTIFACT_TOTAL_TOO_LARGE", "Web artifacts exceed the aggregate size limit.")
    network_metadata = [_artifact_metadata(path, kind="network") for path in network_sources]
    interaction_metadata = [
        _artifact_metadata(path, kind="interaction") for path in interaction_sources
    ]
    if web_output_prepared:
        networks_dir, interactions_dir = _reserved_web_output_directories(web_root)
    else:
        networks_dir, interactions_dir = _create_web_output_directories(web_root)
    created: dict[Path, os.stat_result] = {}
    summary_path = web_root / "summary.json"

    try:
        copied_network_paths = [_copy_unique(path, networks_dir, created) for path in network_sources]
        copied_interaction_paths = [_copy_unique(path, interactions_dir, created) for path in interaction_sources]
        runtime_analysis = None
        if generated.get("runtime_analysis"):
            runtime = _copy_unique(Path(generated["runtime_analysis"]), web_root, created)
            runtime_analysis = runtime.relative_to(web_root).as_posix()
        network_artifacts = [
            {"path": path.relative_to(web_root).as_posix(), **metadata}
            for path, metadata in zip(copied_network_paths, network_metadata)
        ]
        interaction_artifacts = [
            {"path": path.relative_to(web_root).as_posix(), **metadata}
            for path, metadata in zip(copied_interaction_paths, interaction_metadata)
        ]
        artifact_bytes = sum(
            entry["size_bytes"] for entry in network_artifacts + interaction_artifacts
        )
        if artifact_bytes > MAX_WEB_ARTIFACT_TOTAL_BYTES:
            raise InputValidationError("WEB_ARTIFACT_TOTAL_TOO_LARGE", "Web artifacts exceed the aggregate size limit.")
        copied_networks = [entry["path"] for entry in network_artifacts]
        copied_interactions = [entry["path"] for entry in interaction_artifacts]
        published = {p.name for p in (*copied_network_paths, *copied_interaction_paths)}
        for entry in structure_inputs:
            for variant in entry.get("variants", []):
                variant["files"] = {name: kind for name, kind in variant["files"].items() if name in published}
        internal_counts = internal_summary.get("counts") if isinstance(internal_summary.get("counts"), Mapping) else {}
        from .structure_facts import validate_prepared_provenance
        provenance = validate_prepared_provenance(internal_summary.get("prepared_inputs")) if success else None
        if provenance is not None:
            reused = [entry["pdb_id"] for entry in provenance["entries"]]
            if reused != [identity["canonical_id"] for identity in identities if identity["canonical_id"] in reused]:
                raise InputValidationError("INVALID_WEB_OUTPUT_CONTRACT", "Prepared provenance does not match exported inputs.")
        summary = {
            "prepared_inputs": provenance,
            "output_contract_version": internal_summary.get("output_contract_version", OUTPUT_CONTRACT_VERSION),
            "pdb2net_version": internal_summary.get("pdb2net_version", __version__),
            "status": status,
            "started_at": internal_summary.get("started_at"),
            "finished_at": internal_summary.get("finished_at"),
            "input_files": input_files,
            "identities": identities if success else [],
            "structure_inputs": structure_inputs if success else [],
            "networks": copied_networks,
            "interactions": copied_interactions,
            "artifacts": {
                "networks": network_artifacts,
                "interactions": interaction_artifacts,
            },
            "runtime_analysis": runtime_analysis,
            "counts": {
                "networks": len(copied_networks),
                "interactions": len(copied_interactions),
                "structures": int(internal_counts.get("structures", len(identities) if success else 0)),
                "chains": int(internal_counts.get("chains", 0)),
                "skipped_outputs": len(internal_summary.get("skipped_outputs", [])),
            },
            "annotations": internal_summary.get("annotations", {}),
            "references": references,
            "resources": internal_summary.get("resources", {}),
            "skipped_outputs": internal_summary.get("skipped_outputs", []),
            "config": _public_config(internal_summary.get("config")),
            "errors": [] if success else _public_diagnostics(internal_summary.get("errors"), errors=True),
            "warnings": _public_diagnostics(internal_summary.get("warnings")),
        }

        _write_public_summary(summary_path, summary, created=created)
        return summary
    except BaseException as error:
        _rollback_publication(created, error)
        raise


def write_failed_run_manifest(
    base_output_path: str,
    *,
    input_path: str,
    config_snapshot: Mapping[str, Any],
    error: Exception,
    started_at: str | None = None,
    output_paths: RunOutputPaths | None = None,
    warnings: list[Mapping[str, Any]] | None = None,
    resources: Mapping[str, Any] | None = None,
) -> RunOutputPaths:
    """Create a failed run folder and write a machine-readable manifest."""
    output_paths = output_paths or create_run_output_paths(base_output_path)
    finished_at = datetime.now().isoformat(timespec="seconds")
    started = started_at or finished_at

    if isinstance(error, InputValidationError):
        error_entry: dict[str, Any] = {"code": error.code, "message": str(error)}
    else:
        error_entry = {"code": error.__class__.__name__, "message": str(error)}

    write_run_manifest(
        output_paths.manifest_file,
        input_files=[],
        output_paths=output_paths,
        config_snapshot=config_snapshot,
        status="failed",
        started_at=started,
        finished_at=finished_at,
        total_time=0.0,
        errors=[error_entry],
        warnings=warnings,
        resources=resources,
        input_path=input_path,
    )
    write_run_summary(output_paths)
    return output_paths
