"""Scientific preparation and analysis APIs, independent of store ownership."""
from __future__ import annotations

from datetime import datetime
import hashlib
import time

from . import __version__, pipeline
from .config_loader import activate_config, config as active_config
from .coordinates import PlacedResidues, matches_prepared_model, model_policy, select_coordinates
from .contact_atoms import contact_views, count_contacts, iter_contact_rows
from .detailed_results_exporter import export_detailed_interactions
from .distances import chain_pairs, select_interaction
from .file_parser import input_file_signature, read_validated_structure_bytes
from .input_contract import InputValidationError
from .native_sources import native_source_record, _native_sources_from_verified_bytes
from .outputs import (
    collect_generated_outputs, collect_web_outputs, create_run_output_paths,
    reserve_web_output_directory, write_failed_run_manifest, write_run_manifest,
    write_run_summary, write_runtime_analysis,
)
from .residue_types import count_polymer_lengths
from .structure_facts import (
    CHAIN_FIELDS, MAX_CHAINS, MAX_PAIRS, MAX_REQUEST_CHAINS, MAX_REQUEST_PAIRS,
    STRUCTURE_FACTS_SCHEMA_VERSION, geometry_profile, _materialize_validated_facts,
    profile_id, prepared_provenance, validate_contacts, validate_facts,
)
from .uniprot_matcher import classify_molecule_type, extract_sequence_from_parsed_data


def reusable_upload(source, facts, config, *, expected_signature=None, expected_sha256=None, native_sources=None):
    """Conservatively match a raw upload without changing filename semantics.

    A content match alone is insufficient: filenames can supply identity and
    diagnostics. Only an unambiguous matching official filename, source format,
    warning-free facts and the stored geometry profile permit replacement.
    Other uploads simply retain the ordinary raw analysis path.
    """
    return _reusable_validated_upload(
        source, validate_facts(facts), config, expected_signature=expected_signature,
        expected_sha256=expected_sha256, native_sources=native_sources,
    )


def _reusable_validated_upload(source, facts, config, *, expected_signature, expected_sha256, native_sources):
    from .file_parser import extract_structure_identity_from_filename, structure_format

    profile = geometry_profile()
    if (not matches_prepared_model(config, facts["coordinates"])
            or any(config["distance_thresholds"][key] != profile[key]
                   for key in ("ca_radius", "all_atoms_radius")) or facts["warnings"]):
        return False
    source = str(source)
    identity = extract_structure_identity_from_filename(source)
    if identity is None or identity.as_dict() != facts["structure_identity"]:
        return False
    if structure_format(source) != facts["input_format"]:
        return False
    signature = input_file_signature(source)
    if expected_signature is not None and signature != expected_signature:
        raise InputValidationError("INPUT_CHANGED_DURING_PROCESSING", "Upload changed after inspection.")
    limits = config.get("resource_limits", {})
    maximum = limits.get("max_single_input_bytes")
    if maximum is not None and signature[2] > maximum:
        raise InputValidationError("INPUT_FILE_BYTES_LIMIT_EXCEEDED", "Upload exceeds its byte limit.")
    payload, expanded, digest = read_validated_structure_bytes(
        source, expected_signature=expected_signature or signature, expected_sha256=expected_sha256,
        maximum_expanded_bytes=limits.get("max_single_input_expanded_bytes"), include_sha256=True,
    )
    if source.lower().endswith(".gz"):
        digest = hashlib.sha256(payload).hexdigest()
    if expanded != facts["source_expanded_bytes"] or digest != facts["source_sha256"]:
        return False
    if native_sources is not None:
        native_sources[identity.canonical_id] = _native_sources_from_verified_bytes(payload, facts)
    return True


def analyze_mixed(input_directory, structures, config, contact_sources=None,
                  provenance=None, *, upload_sources=None, native_sources=None, web_output_dir=None):
    """Analyze raw uploads and supplied prepared facts in one ordinary run.

    ``upload_sources`` maps prepared canonical IDs to files in input_directory.
    Those files are replaced only after exact content/profile/identity checks.
    Facts without an upload source are explicit additional PDB inputs. Neither
    path downloads, prepares or writes missing store entries.
    """
    activate_config(config)
    return pipeline.run_pipeline(
        str(input_directory), web_output_dir,
        prepared_structures=structures, prepared_contact_sources=contact_sources,
        prepared_provenance=provenance, prepared_uploads=upload_sources, native_sources=native_sources,
    )


def _validated_rows(payload, factory):
    # Open a potentially large stream only after the output row preflight.
    yield from validate_contacts(payload, factory())


def _analyze_prepared_batch(payloads, materialized, output_paths, contact_sources, budget, timings, *, run_queries=None):
    before = time.monotonic()
    pipeline.process_molecule_info(materialized)
    timings.sifts += time.monotonic() - before
    before = time.monotonic()
    pipeline._run_blast_annotation(materialized, run_queries=run_queries)
    timings.blast += time.monotonic() - before
    interactions = []
    for payload, structure in zip(payloads, materialized):
        lookup = {chain["unique_chain_id"]: chain for chain in structure["atom_data"]}
        edges = []
        for pair in payload["pairs"]:
            if pair["chain_a"] not in lookup or pair["chain_b"] not in lookup:
                continue
            left, right = lookup[pair["chain_a"]], lookup[pair["chain_b"]]
            if "_memberships" in left and left["_memberships"].isdisjoint(right["_memberships"]):
                continue
            edge = select_interaction(structure, left, right,
                                      pair["all_atoms_count"], pair["ca_neighbors"])
            if edge is not None:
                edges.append(edge)
        interactions.extend(edges)
        if active_config.get("export_detailed_interactions"):
            factory = (contact_sources or {}).get(payload["structure_identity"]["canonical_id"])
            if not callable(factory):
                raise InputValidationError("STRUCTURE_CONTACTS_MISSING", "Detailed analysis requires a contact stream for every structure.")
            export_detailed_interactions(structure, edges, output_paths.distances_dir, budget=budget,
                                         contact_rows=_validated_rows(payload, factory))
    return interactions


def prepare_structure(source, profile=None, contact_sink=None, *, native_source_sink=None):
    """Parse one official PDB structure and optionally stream every atom contact.

    The caller owns file I/O and bounds on streamed contact bytes/rows. An error
    from its sink aborts preparation; no partial facts are returned. Reference
    files and sequence-search databases are never needed by this operation.
    """
    profile = geometry_profile() if profile is None else profile
    if profile != geometry_profile() or model_policy(active_config) not in ("auto", "first"):
        raise InputValidationError("STRUCTURE_PROFILE_UNSUPPORTED", "Preparation requires the automatic model profile.")
    source = str(source)
    signature = input_file_signature(source)
    limits = pipeline._resource_limits()
    maximum = limits["max_single_input_bytes"]
    if maximum is not None and signature[2] > maximum:
        raise InputValidationError("INPUT_FILE_BYTES_LIMIT_EXCEEDED", "Structure source exceeds its byte limit.")
    structure = pipeline.process_single_file(source, prepare=True, expected_signature=signature,
                                             maximum_expanded_bytes=limits["max_single_input_expanded_bytes"])
    if structure["structure_identity"]["source"] != "pdb":
        raise InputValidationError("INVALID_STRUCTURE_FACTS", "Preparation requires an official PDB identity.")
    if not structure["atom_data"]:
        raise InputValidationError("NO_VALID_CHAINS", "No supported contact chains were found.")
    if not matches_prepared_model(active_config, structure["coordinates"]):
        raise InputValidationError("STRUCTURE_PROFILE_UNSUPPORTED", "Preparation requires the automatic NMR model.")
    if len(structure["atom_data"]) > MAX_CHAINS:
        raise InputValidationError("STRUCTURE_FACTS_LIMIT_EXCEEDED", "Too many chains to prepare.")
    chains = []
    by_selection = {}
    for raw in structure["atom_data"]:
        # Placement changes coordinates only. The source already contains
        # exactly the selected residues, including partial chains.
        if isinstance(raw["residues"], PlacedResidues):
            raw = dict(raw, residues=raw["residues"].source)
        chain = {key: raw[key] for key in CHAIN_FIELDS if key in raw}
        if "assembly_id" in raw:
            chain.update(assembly_id=raw["assembly_id"], source_chain_id=raw["source_chain_id"], operator=raw["operator"])
        # All selected lists stay alive until contact_views releases them.
        # Only copies of the very same list share these structural properties.
        selection = id(raw["residues"])
        if selection not in by_selection:
            aa, nt = count_polymer_lengths(raw["residues"])
            by_selection[selection] = dict(structure_sequence=extract_sequence_from_parsed_data(raw),
                                           structure_molecule_type=classify_molecule_type(raw),
                                           aa_len=aa, nt_len=nt)
        chain.update(by_selection[selection], embedded_annotations=raw.get("embedded_annotations", {}))
        chains.append(chain)
    atoms, ca = contact_views(structure["atom_data"], prepare=True)
    pairs = []
    for left, right in chain_pairs(structure["atom_data"], atoms, profile["all_atoms_radius"],
                                   structure.get("_original_pair_budget"),
                                   spatial_budget=structure.get("_spatial_pair_budget")):
        a, b = left["unique_chain_id"], right["unique_chain_id"]
        all_count = count_contacts(atoms[a], atoms[b], profile["all_atoms_radius"])
        if not all_count:
            continue
        ca_count = count_contacts(ca[a], ca[b], profile["ca_radius"])
        pairs.append({"chain_a": a, "chain_b": b, "all_atoms_count": all_count, "ca_neighbors": ca_count})
        if len(pairs) > MAX_PAIRS:
            raise InputValidationError("STRUCTURE_FACTS_LIMIT_EXCEEDED", "Too many contact candidates to prepare.")
        if contact_sink is not None:
            emitted = 0
            for row in iter_contact_rows(atoms, a, b, profile["all_atoms_radius"]):
                contact_sink(row)
                emitted += 1
            if emitted != all_count:
                raise InputValidationError("CONTACT_COUNT_MISMATCH", "Detailed contacts differ from measured counts.")
    if input_file_signature(source) != signature:
        raise InputValidationError("INPUT_CHANGED_DURING_PROCESSING", "Structure source changed during preparation.")
    facts = validate_facts({
        "schema_version": STRUCTURE_FACTS_SCHEMA_VERSION, "producer_version": __version__,
        "profile": dict(profile), "profile_id": profile_id(profile),
        "structure_identity": structure["structure_identity"], "source_sha256": structure["source_sha256"],
        "source_expanded_bytes": structure["source_expanded_bytes"],
        "input_format": structure["input_format"], "input_kind": structure["input_kind"],
        "warnings": [{k: w[k] for k in ("code", "message")} for w in structure["input_warnings"]],
        "coordinates": structure["coordinates"], "chains": chains, "pairs": pairs,
    })
    if native_source_sink is not None:
        native_source_sink(native_source_record(facts, {
            c.get("source_chain_id", c["chain_id"]): c["native_taxid"] for c in structure["atom_data"] if c.get("native_taxid")
        }))
    return facts


def analyze_prepared(structures, config, output_paths=None, contact_sources=None, provenance=None, *,
                     native_sources=None, web_output_dir=None, include_alternatives=False):
    """Annotate validated facts anew and export through the ordinary Core writers.

    Each contact source is a zero-argument iterator factory, keyed by canonical
    PDB ID. Call in a dedicated process with one immutable reference generation.
    The caller must bound file decoding before handing dictionaries to Core.
    """
    activate_config(config)
    started = datetime.now().isoformat(timespec="seconds")
    start = time.monotonic()
    reserved = attempted = False
    timings = pipeline.PipelineTimings()
    pipeline._validate_output_root(web_output_dir, output_paths)
    config_snapshot = {}
    try:
        pipeline._validate_analysis_config()
        config_snapshot = pipeline._config_snapshot(active_config["networks"])
        pipeline._validate_web_reference_manifest(web_output_dir)
        annotation_config = config_snapshot["network_annotations"]
        profile = geometry_profile()
        if (model_policy(active_config) not in ("auto", "first")
                or any(active_config["distance_thresholds"][k] != profile[k] for k in ("ca_radius", "all_atoms_radius"))):
            raise InputValidationError("STRUCTURE_PROFILE_UNSUPPORTED", "Prepared analysis requires the stored model policy and radii.")
        if web_output_dir:
            attempted = True
            reserve_web_output_directory(web_output_dir)
            reserved = True
        pipeline._validate_required_reference_files()
        limits = pipeline._resource_limits()
        payloads, materialized, seen = [], [], set()
        total_chains = total_pairs = 0
        for payload in structures:
            payload = validate_facts(payload)
            if not matches_prepared_model(active_config, payload["coordinates"]):
                raise InputValidationError("STRUCTURE_PROFILE_UNSUPPORTED", "Prepared inputs use the automatic NMR model.")
            total_chains += len(payload["chains"])
            total_pairs += len(payload["pairs"])
            if total_chains > MAX_REQUEST_CHAINS or total_pairs > MAX_REQUEST_PAIRS:
                raise InputValidationError("STRUCTURE_FACTS_LIMIT_EXCEEDED", "Prepared inputs exceed the aggregate chain or pair limit.")
            identity = payload["structure_identity"]["canonical_id"]
            if identity in seen:
                raise InputValidationError("DUPLICATE_STRUCTURE_IDENTITY", "Requested structures are duplicated.")
            seen.add(identity)
            if limits["max_input_files"] is not None and len(seen) > limits["max_input_files"]:
                raise InputValidationError("INPUT_FILE_COUNT_LIMIT_EXCEEDED", "Too many prepared inputs.")
            payloads.append(payload)
            materialized.append(_materialize_validated_facts(
                payload, use_embedded_sifts=annotation_config["use_embedded_sifts"],
                native_source=(native_sources or {}).get(identity),
            ))
            select_coordinates(materialized[-1], config, include_alternatives=include_alternatives)
        if not payloads:
            raise InputValidationError("NO_PARSEABLE_STRUCTURES", "No prepared inputs were supplied.")
        if web_output_dir:
            pipeline._check_web_output_count(materialized)
        provenance = prepared_provenance(payloads, provenance)
        output_paths = output_paths or create_run_output_paths(active_config["output_path"])
        detailed = bool(active_config.get("export_detailed_interactions"))
        budget = pipeline._detail_budget(limits, web_output_dir)
        interactions = _analyze_prepared_batch(payloads, materialized, output_paths, contact_sources, budget, timings)
        skipped = pipeline._export_network_outputs(materialized, interactions, active_config["networks"], output_paths, timings)
        warnings = pipeline._embedded_annotation_warnings(materialized) + [
            {"code": "COMBINED_GRAPH_LIMIT_EXCEEDED", "message": f"Skipped {item['name']} because configured graph limits were exceeded.", "output": item["name"]}
            for item in skipped
        ]
        generated = collect_generated_outputs(output_paths)
        budget.report_skips(generated, skipped, warnings)
        total = time.monotonic() - start
        write_runtime_analysis(output_paths.log_file, timings.as_dict(), total)
        write_run_manifest(
            output_paths.manifest_file, input_files=[s["file_path"] for s in materialized], output_paths=output_paths,
            config_snapshot=config_snapshot, status="success",
            started_at=started, finished_at=datetime.now().isoformat(timespec="seconds"), total_time=total,
            generated_outputs=generated,
            extra_counts={"structures": len(payloads), "chains": sum(len(s["atom_data"]) for s in materialized),
                          "interactions": len(interactions), "skipped_outputs": len(skipped)},
            annotations=pipeline._annotation_summary(materialized), references=pipeline._reference_summary(),
            resources={"input": {"files": len(payloads)}, "processing": {"mode": "prepared", "parsing_workers": 0},
                       "detailed_interactions": budget.as_dict(enabled=detailed)},
            skipped_outputs=skipped, warnings=warnings, identities=pipeline._identity_summary(materialized),
            structure_inputs=pipeline._structure_input_summary(materialized), prepared_inputs=provenance,
        )
        write_run_summary(output_paths)
        if web_output_dir:
            collect_web_outputs(output_paths, web_output_dir, web_output_prepared=True)
        return output_paths
    except (Exception, KeyboardInterrupt) as exc:
        failure = InputValidationError("RUN_INTERRUPTED", "Run interrupted by user.") if isinstance(exc, KeyboardInterrupt) else exc
        try:
            output_paths = write_failed_run_manifest(
                active_config["output_path"], input_path="prepared", config_snapshot=config_snapshot,
                error=failure, started_at=started, output_paths=output_paths,
            )
            if web_output_dir and (reserved or not attempted):
                collect_web_outputs(output_paths, web_output_dir, web_output_prepared=reserved)
        except Exception as report_error:
            pipeline.logger.warning("Could not write failure report: %s", report_error)
        raise
