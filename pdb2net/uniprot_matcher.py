"""UniProt matching via BLASTP.

This module:
- Optionally builds a local BLAST database from a UniProt FASTA.
- Extracts protein sequences from parsed chain data (3-letter → 1-letter).
- Runs BLASTP to find UniProt matches for eligible protein chains.
- Updates chain dictionaries in-place with:
    - 'uniprot_id'
    - 'molecule_name'
    - 'molecule_type'

Key behaviors
-------------
- Chains that already have a UniProt assignment are skipped:
    chain['uniprot_id'] not in {None, "Unknown"}
- Chains classified as nucleic acid are skipped for BLAST:
    'Nucleic Acid', 'DNA', 'RNA', 'DNA/RNA'
- For chains with unknown/empty molecule_type, a residue-based type inference is applied
  BEFORE BLAST selection (prevents nucleic-acid chains from being left as "Unknown").
- Chains with too many unknown residues are skipped for BLAST:
    X-fraction > 0.20
  If such a chain still has unknown/empty molecule_type, residue-based type inference is
  applied before skipping (prevents "Unknown" from leaking downstream).
- BLAST hit selection uses additional quality criteria:
    - query coverage (from BLAST-reported qcovs)
    - % identity
    - bitscore
    - e-value
- Full observed matches compete before quality filtering, with a native lineage veto.
- Without a full match, require 95% observed identity and no known conflict.
- Exact top ranks across different accessions require one compatible native
  lineage and known incompatible lineages for every other tied candidate.
- For a unique top rank:
    - Dynamic bitscore margin based on best hit strength (floor/cap)
    - Small relaxations when best is reviewed (sp) or clearly better in qcov/pident
    - Accept a narrow lead for qlen >= 80 when every contender is near-perfect
      (high identity + high coverage).

Debugging
---------
- PDB2NET_BLAST_DEBUG=1: verbose per-chain decisions.
- PDB2NET_BLAST_DIAG=1: aggregated counters printed at end of BLAST stage.
"""

from __future__ import annotations

import math
import os
import re
import shutil
import subprocess
import tempfile
import threading
import uuid
import hashlib
import json
import sqlite3
from datetime import UTC, datetime
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from typing import Any, Dict, List, Optional, Tuple

from Bio.Data import IUPACData
from .config_loader import config, config_revision, validate_sequence_search_timeout
from .taxonomy import Taxonomy, configured_taxonomy
from .search_process import SearchAborted, SearchProcesses
from .residue_types import (
    AMINO_ACIDS,
    DNA_RESIDUES,
    MODIFIED_RESIDUES_3TO3,
    NUCLEIC_ACID_TYPES,
    POLYMER_MOLECULE_TYPES,
    RNA_RESIDUES,
    normalize_residue_name,
    observed_positions,
)

def _blast_config() -> Dict[str, Any]:
    raw = config.get("blast", {})
    return raw if isinstance(raw, dict) else {}


def _blast_db_path() -> str:
    return str(config.get("blast_db_path") or "")


def _blast_executable() -> str:
    return str(config.get("blastp_executable") or "blastp")


def _uniprot_fasta_path() -> str:
    return str(config.get("uniprot_fasta_path") or "")


def _blast_cache_path() -> str:
    return str(
        config.get("blast_cache_path")
        or os.environ.get("PDB2NET_BLAST_CACHE_PATH", "").strip()
        or os.path.join(_blast_db_path(), "blast_cache.sqlite3")
    )

# Include the two encoded amino acids absent from Biopython's standard map.
three_to_one: Dict[str, str] = {
    **IUPACData.protein_letters_3to1, "Sec": "U", "Pyl": "O",
}

# Common modified residues (PDB) → canonical amino acids.
# This reduces artificial 'X' inflation from frequent modifications
# (e.g., selenomethionine MSE), improving BLAST eligibility without
# changing the underlying polymer.
MODRES_3TO3: Dict[str, str] = MODIFIED_RESIDUES_3TO3

# Debug flag (opt-in)
_DEBUG_BLAST: bool = str(os.environ.get("PDB2NET_BLAST_DEBUG", "")).strip().lower() in {"1", "true", "yes", "on"}

# Diagnostics flag (opt-in). Prints an aggregated summary of where UniProt matching fails.
_DIAG_BLAST: bool = str(os.environ.get("PDB2NET_BLAST_DIAG", "")).strip().lower() in {"1", "true", "yes", "on"}
_DIAG_LOCK = threading.Lock()
_DIAG = Counter()

_UNIPROT_ACCESSION_PATTERN = (
    r"(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|"
    r"[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})"
)


def _is_uniprotkb_accession(value: Any) -> bool:
    """Return whether ``value`` is a complete UniProtKB accession or isoform ID."""
    accession = str(value or "").strip()
    return re.fullmatch(rf"{_UNIPROT_ACCESSION_PATTERN}(?:-[0-9]+)?", accession) is not None


def _diag_inc(key: str, n: int = 1) -> None:
    if not _DIAG_BLAST:
        return
    with _DIAG_LOCK:
        _DIAG[key] += n


def _diag_reset() -> None:
    if not _DIAG_BLAST:
        return
    with _DIAG_LOCK:
        _DIAG.clear()


def _diag_print_summary() -> None:
    if not _DIAG_BLAST:
        return
    with _DIAG_LOCK:
        if not _DIAG:
            print("\n[BLASTDIAG] Summary: (no diagnostic counters recorded)\n")
            return

        print("\n[BLASTDIAG] Summary (counts):")
        preferred_order = [
            "pre_chains_seen",
            "pre_skip_has_uniprot",
            "pre_skip_nucleic_acid",
            "pre_skip_empty_sequence",
            "pre_skip_xfrac",
            "pre_candidates_for_blast",
            "blast_calls",
            "accepted",
            "accepted_perfect_tie",
            "fail_ambiguous_margin",
            "fail_no_hits",
            "fail_evalue",
            "fail_qcov",
            "fail_pident",
            "fail_bitscore",
            "fail_thresholds_other",
            "blast_error",
            "blast_no_output",
            "blast_exception",
        ]

        shown = set()
        for k in preferred_order:
            if k in _DIAG:
                print(f"[BLASTDIAG]  {k:24s} {_DIAG[k]:8d}")
                shown.add(k)

        for k, v in sorted(((k, v) for k, v in _DIAG.items() if k not in shown), key=lambda kv: (-kv[1], kv[0])):
            print(f"[BLASTDIAG]  {k:24s} {v:8d}")
        print("")


# --- Persistent sequence-search cache (sequence + native lineage → decision) ---
#
# This cache is used to avoid re-running BLAST for identical sequences across:
#   - multiple chains within one batch/run (dedupe is handled separately), and
#   - multiple batches / repeated runs (persistent SQLite cache).
#
# The cache is keyed by:
#   (db_signature, seq_key)
# The key adds a normalized native TaxID when available. The database
# signature covers the selection policy and immutable taxonomy generation.
#
# Cache can be disabled via: PDB2NET_BLAST_CACHE=0
_CACHE_ENABLED: bool = str(os.environ.get("PDB2NET_BLAST_CACHE", "1")).strip().lower() not in {"0", "false", "no", "off"}

_CACHE_LOCK = threading.Lock()
_CACHE_CONN: sqlite3.Connection | None = None
_CACHE_DB_SIG: str | None = None
_CACHE_CONFIG_REVISION = -1


def _search_policy_payload() -> Dict[str, Any]:
    """Return result-relevant search settings used to namespace cache rows."""
    blast_cfg = _blast_config()
    return {
        "swissprot": {
            "max_target_seqs_default": int(blast_cfg.get("max_target_seqs_default", 50)),
            "max_target_seqs_short": int(blast_cfg.get("max_target_seqs_short", 100)),
            "short_query_length": int(blast_cfg.get("short_query_length", 80)),
            "very_short_query_length": int(blast_cfg.get("very_short_query_length", 30)),
            "use_blastp_short": bool(blast_cfg.get("use_blastp_short", True)),
            "max_hsps": int(blast_cfg.get("max_hsps", 1)),
            "max_x_fraction": float(blast_cfg.get("max_x_fraction", 0.20)),
            "thresholds": {
                "short": _blast_search_parameters(20)[:4],
                "medium": _blast_search_parameters(100)[:4],
                "long": _blast_search_parameters(200)[:4],
            },
            "selection_policy": {
                "version": 6,
                "id": "lineage_resolve",
                "observed_identity_min": 0.95,
                "observed_identity_denominator": "qend-qstart+1",
                "dynamic_margin_fraction": 0.05,
                "dynamic_margin_floor": 4.0,
                "dynamic_margin_cap": 10.0,
                "perfect_tie_min_length": 80,
                "perfect_tie_min_pident": 99.0,
                "perfect_tie_min_qcov": 0.95,
                "canonical_accession_validation": "uniprotkb-fullmatch-v1",
            },
        },
    }


def _executable_signature(executable: str) -> tuple:
    """Track the configured command and its target in this reference generation."""
    path = shutil.which(executable)
    if path:
        target = os.path.realpath(path)
        try:
            st = os.stat(target)
            return executable, target, st.st_size, st.st_mtime_ns, st.st_ctime_ns
        except OSError:
            pass
    return executable, None


def _db_signature() -> str:
    """Compute a signature for Swiss-Prot references and result-affecting policies."""
    reference_manifest_id = str(config.get("reference_manifest_id") or "").strip()

    fasta_signature: tuple[str, int, int, int] | None = None
    try:
        uniprot_fasta_path = _uniprot_fasta_path()
        st = os.stat(uniprot_fasta_path)
        if os.path.isfile(uniprot_fasta_path):
            fasta_signature = (
                os.path.abspath(uniprot_fasta_path),
                st.st_size,
                st.st_mtime_ns,
                st.st_ctime_ns,
            )
    except Exception:
        pass

    blast_components: list[tuple[str, int, int, int]] = []
    try:
        with os.scandir(_blast_db_path()) as entries:
            for entry in entries:
                if not entry.name.startswith("uniprot_db.") or not entry.is_file():
                    continue
                st = entry.stat()
                blast_components.append(
                    (entry.name, st.st_size, st.st_mtime_ns, st.st_ctime_ns)
                )
    except Exception:
        pass
    taxonomy = configured_taxonomy()
    swissprot_payload = {
        "alignment_validation": "length-nident-pident-v1",
        "blastp_executable": _executable_signature(_blast_executable()),
        "taxonomy_sha256": taxonomy.generation if taxonomy else None,
        "blast_db_path": os.path.abspath(_blast_db_path()),
        "components": sorted(blast_components),
        "fasta": fasta_signature,
        "reference_manifest_id": reference_manifest_id,
    }
    swissprot_json = json.dumps(swissprot_payload, sort_keys=True, separators=(",", ":"))
    swissprot_sig = hashlib.sha256(swissprot_json.encode("utf-8")).hexdigest()

    policy_json = json.dumps(_search_policy_payload(), sort_keys=True, separators=(",", ":"))
    policy_sig = hashlib.sha256(policy_json.encode("utf-8")).hexdigest()
    return f"swissprot:{swissprot_sig}|policy:{policy_sig}"


def _seq_cache_key(sequence: str) -> str:
    """Stable cache key for a query sequence (robust across runs)."""
    h = hashlib.sha1(sequence.encode("utf-8")).hexdigest()
    return f"{h}:{len(sequence)}"


def _cache_init() -> None:
    global _CACHE_CONFIG_REVISION, _CACHE_CONN, _CACHE_DB_SIG
    if not _CACHE_ENABLED:
        return
    revision = config_revision()
    if _CACHE_CONN is not None and _CACHE_CONFIG_REVISION == revision:
        return

    with _CACHE_LOCK:
        if _CACHE_CONN is not None and _CACHE_CONFIG_REVISION == revision:
            return
        if _CACHE_CONN is not None:
            _CACHE_CONN.close()
            _CACHE_CONN = None
            _CACHE_DB_SIG = None
        try:
            cache_path = _blast_cache_path()
            cache_dir = os.path.dirname(cache_path)
            if cache_dir:
                os.makedirs(cache_dir, exist_ok=True)

            conn = sqlite3.connect(cache_path, timeout=30, check_same_thread=False)
            conn.execute("PRAGMA journal_mode=WAL;")
            conn.execute("PRAGMA synchronous=NORMAL;")
            conn.execute(
                "CREATE TABLE IF NOT EXISTS blast_cache ("
                "db_sig TEXT NOT NULL, "
                "seq_key TEXT NOT NULL, "
                "has_hit INTEGER NOT NULL, "
                "accession TEXT, "
                "reviewed INTEGER, "
                "bitscore REAL, "
                "evalue REAL, "
                "qcov REAL, "
                "pident REAL, "
                "title TEXT, "
                "source TEXT, "
                "database_name TEXT, "
                "matched_id TEXT, "
                "representative_accession TEXT, "
                "confidence TEXT, "
                "swissprot_decision TEXT, "
                "updated_at TEXT, "
                "PRIMARY KEY (db_sig, seq_key)"
                ")"
            )
            for ddl in [
                "ALTER TABLE blast_cache ADD COLUMN source TEXT",
                "ALTER TABLE blast_cache ADD COLUMN database_name TEXT",
                "ALTER TABLE blast_cache ADD COLUMN matched_id TEXT",
                "ALTER TABLE blast_cache ADD COLUMN representative_accession TEXT",
                "ALTER TABLE blast_cache ADD COLUMN confidence TEXT",
                "ALTER TABLE blast_cache ADD COLUMN swissprot_decision TEXT",
            ]:
                try:
                    conn.execute(ddl)
                except sqlite3.OperationalError:
                    pass
            conn.execute("CREATE INDEX IF NOT EXISTS idx_blast_cache_seq_key ON blast_cache(seq_key)")
            conn.commit()
            _CACHE_CONN = conn
            _CACHE_DB_SIG = _db_signature()
            _CACHE_CONFIG_REVISION = revision
        except Exception:
            _CACHE_CONN = None
            _CACHE_DB_SIG = None
            _CACHE_CONFIG_REVISION = revision
            _diag_inc("blast_cache_error")


def _cache_get(seq_key: str) -> _SearchOutcome | None:
    """Return a completed contextual decision, or None for a cache miss."""
    if not _CACHE_ENABLED:
        return None
    try:
        _cache_init()
        if _CACHE_CONN is None or _CACHE_DB_SIG is None:
            return None

        with _CACHE_LOCK:
            if _CACHE_CONN is None or _CACHE_DB_SIG is None:
                return None
            row = _CACHE_CONN.execute(
                "SELECT has_hit, accession, reviewed, bitscore, evalue, qcov, pident, title, "
                "source, database_name, matched_id, representative_accession, confidence, swissprot_decision "
                "FROM blast_cache WHERE db_sig=? AND seq_key=?",
                (_CACHE_DB_SIG, seq_key),
            ).fetchone()

        if row is None:
            return None

        reason = str(row[13] or "")
        if int(row[0]) != 1:
            return _SearchOutcome("no_hit", reason=reason)

        return _SearchOutcome(
            "hit", reason=reason,
            hit=BlastHit(
                accession=str(row[1] or ""),
                reviewed=bool(int(row[2] or 0)),
                bitscore=float(row[3] or 0.0),
                evalue=float(row[4] or 0.0),
                qcov=float(row[5] or 0.0),
                pident=float(row[6] or 0.0),
                title=str(row[7] or ""),
                source=str(row[8] or "blastp_swissprot"),
                database=str(row[9] or "Swiss-Prot"),
                matched_id=str(row[10] or row[1] or ""),
                representative_accession=str(row[11] or row[1] or ""),
                confidence=str(row[12] or "high"),
            ),
        )
    except Exception:
        _diag_inc("blast_cache_error")
        return None


def _cache_put(seq_key: str, outcome: _SearchOutcome) -> None:
    """Store a BLAST result (including NO_HIT) in the persistent cache."""
    if not _CACHE_ENABLED or outcome.is_error:
        return
    hit = outcome.hit
    try:
        _cache_init()
        if _CACHE_CONN is None or _CACHE_DB_SIG is None:
            return

        now = datetime.now(UTC).isoformat(timespec="seconds").replace("+00:00", "Z")

        with _CACHE_LOCK:
            if _CACHE_CONN is None or _CACHE_DB_SIG is None:
                return
            if hit is None:
                _CACHE_CONN.execute(
                    "INSERT OR REPLACE INTO blast_cache (db_sig, seq_key, has_hit, swissprot_decision, updated_at) "
                    "VALUES (?,?,0,?,?)",
                    (_CACHE_DB_SIG, seq_key, outcome.reason, now),
                )
            else:
                _CACHE_CONN.execute(
                    "INSERT OR REPLACE INTO blast_cache "
                    "(db_sig, seq_key, has_hit, accession, reviewed, bitscore, evalue, qcov, pident, title, "
                    "source, database_name, matched_id, representative_accession, confidence, swissprot_decision, updated_at) "
                    "VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
                    (
                        _CACHE_DB_SIG,
                        seq_key,
                        1,
                        hit.accession,
                        int(bool(hit.reviewed)),
                        float(hit.bitscore),
                        float(hit.evalue),
                        float(hit.qcov),
                        float(hit.pident),
                        hit.title or "",
                        hit.source,
                        hit.database,
                        hit.matched_id or hit.accession,
                        hit.representative_accession or hit.accession,
                        hit.confidence,
                        outcome.reason,
                        now,
                    ),
                )
            _CACHE_CONN.commit()
        _diag_inc("blast_cache_store")
    except Exception:
        _diag_inc("blast_cache_error")


@dataclass(frozen=True)
class BlastHit:
    """Selected sequence-search hit used for chain annotation."""
    accession: str
    reviewed: bool
    bitscore: float
    evalue: float
    qcov: float
    pident: float
    title: str = ""
    source: str = "blastp_swissprot"
    database: str = "Swiss-Prot"
    matched_id: str = ""
    representative_accession: str = ""
    confidence: str = "high"


class SequenceSearchError(RuntimeError):
    """Raised when an external sequence-search process fails operationally."""


@dataclass(frozen=True)
class _SearchOutcome:
    """Internal tri-state result for a completed or failed search query."""

    status: str
    hit: Optional[BlastHit] = None
    error: str = ""
    reason: str = ""

    @property
    def is_error(self) -> bool:
        return self.status == "error"


def _hit_outcome(hit: BlastHit) -> _SearchOutcome:
    return _SearchOutcome(status="hit", hit=hit)


def _no_hit_outcome() -> _SearchOutcome:
    return _SearchOutcome(status="no_hit")


def _error_outcome(message: str) -> _SearchOutcome:
    return _SearchOutcome(status="error", error=message)


def _alphafold_accession(stem: str) -> Optional[str]:
    """Require a complete AlphaFold or fragment name, including any release."""
    match = re.fullmatch(
        rf"(AF[-_])?({_UNIPROT_ACCESSION_PATTERN}(?:-[0-9]+)?)([-_]F[1-9][0-9]*)?"
        r"(?:[-_]MODEL[-_]V[1-9][0-9]{0,8})?",
        stem, flags=re.IGNORECASE | re.ASCII,
    )
    return match[2].upper() if match and (match[1] or match[3]) else None


def extract_direct_uniprot_accession(file_path_or_id: str) -> Optional[str]:
    """Return a UniProt accession encoded in an AlphaFold-style file name.

    This intentionally accepts only explicit AlphaFold/fragment-style names, e.g.
    ``AF-Q9BYF1-F1-model_v4.cif`` or ``Q8WZ42-F1.cif``. Generic custom names
    such as ``123456.cif`` are left for residue inference and BLAST fallback.
    """
    if not file_path_or_id:
        return None

    name = os.path.basename(str(file_path_or_id))
    stem = re.sub(r"\.(?:pdb|ent|cif|mmcif)(?:\.gz)?\Z", "", name, flags=re.IGNORECASE | re.ASCII)
    return _alphafold_accession(stem)


def _direct_uniprot_warning(structure, parsed):
    """Use references only to veto a conflicting or ambiguous direct assignment."""
    identity = structure["structure_identity"]
    if identity["source"] == "pdb" or len(structure["atom_data"]) != 1:
        return None
    chain = structure["atom_data"][0]
    source = chain.get("source_chain_id", chain["chain_id"])
    dbrefs = parsed.get("pdb_uniprot_refs", {}).get(source, set())
    targets, entries = parsed.get("modelcif_refs", (set(), set()))
    names = {identity["canonical_id"], *entries}
    names.update(c["value"] for c in structure["identity_claims"] if c["source"] == "filename")
    accessions = dbrefs | targets
    partial = False
    for name in names:
        if accession := _alphafold_accession(name):
            accessions.add(accession)
        elif re.search(rf"AF[-_]{_UNIPROT_ACCESSION_PATTERN}|^{_UNIPROT_ACCESSION_PATTERN}(?:-[0-9]+)?[-_]F[0-9]",
                       name, flags=re.IGNORECASE | re.ASCII):
            partial = True
    # A parent accession and one isoform are compatible. Distinct explicit
    # isoforms conflict even when the filename supplies only the parent.
    parents = {value.partition("-")[0] for value in accessions}
    isoforms = {value for value in accessions if "-" in value}
    if not partial and len(parents) <= 1 and len(isoforms) <= 1:
        return None
    pdb_conflict = dbrefs and _alphafold_accession(identity["canonical_id"])
    return {
        "code": "UNIPROT_FILENAME_DBREF_MISMATCH" if pdb_conflict else "AMBIGUOUS_UNIPROT_IDENTITY",
        "message": (f"{os.path.basename(structure['file_path'])}: ambiguous or conflicting "
                    f"{'filename and DBREF' if pdb_conflict else 'UniProt'} hints for chain {chain['chain_id']}. "
                    "Direct assignment was skipped. Eligible sequences use sequence search."),
    }


def _lookup_direct_uniprot_name(accession: str) -> Optional[str]:
    # process_molecule_info() runs before BLAST in the pipeline and loads this
    # cache already; reusing it avoids a second full UniProt FASTA parse.
    try:
        from . import unknown_molecule_uniprot

        names = unknown_molecule_uniprot.uniprot_dict
    except Exception:
        names = {}

    name = names.get(accession)
    if not name and "-" in accession:
        name = names.get(accession.split("-", 1)[0])
    if name and name != "Unknown Protein":
        return name
    return None


def _direct_uniprot_accession_for_structure(structure: Dict[str, Any]) -> Optional[str]:
    """Return an AF hint only when it respects structure and chain evidence."""
    chains = list(structure.get("atom_data", []))
    if len(chains) != 1:
        return None
    chain = chains[0]
    if (
        chain.get("filename_accession_conflict")
        or chain.get("external_sifts_status") == "ambiguous_external_mapping"
        or chain.get("embedded_uniprot_status") == "ambiguous_multi_mapping"
        and chain.get("annotation_source") == "embedded_sifts"
    ):
        return None
    molecule_type = str(chain.get("molecule_type") or "").strip()
    if molecule_type in {"", "Unknown", "UNKNOWN"}:
        molecule_type = classify_molecule_type(chain)
    if molecule_type in NUCLEIC_ACID_TYPES:
        return None

    return _structure_accession_hint(structure)


def _structure_accession_hint(structure: Dict[str, Any]) -> Optional[str]:
    identity = structure.get("structure_identity")
    if isinstance(identity, dict):
        # The parser already resolved content versus filename. Do not reopen
        # that decision using a conflicting filename as a second identity.
        if identity.get("source") == "pdb":
            return None
        return _alphafold_accession(str(identity.get("canonical_id") or ""))
    pdb_id = str(structure.get("pdb_id") or "").strip()
    if pdb_id:
        return extract_direct_uniprot_accession(pdb_id)
    return extract_direct_uniprot_accession(str(structure.get("file_path") or ""))


def _apply_direct_uniprot_to_structure(structure: Dict[str, Any], debug: bool = False) -> bool:
    """Apply an eligible single-chain AlphaFold identity without overriding SIFTS."""
    accession = _direct_uniprot_accession_for_structure(structure)
    if not accession:
        return False
    chain = structure["atom_data"][0]
    if chain.get("uniprot_id") not in [None, "Unknown"]:
        return False

    chain["uniprot_id"] = accession
    chain["annotation_source"] = "direct_uniprot"
    chain["matched_database"] = "UniProtKB"
    chain["matched_id"] = accession
    chain["molecule_type"] = "Protein"
    chain["molecule_name"] = _lookup_direct_uniprot_name(accession) or f"UniProt: {accession}"
    _diag_inc("direct_uniprot_assigned")

    if debug:
        chain_id = chain.get("chain_id", "?")
        uniq = chain.get("unique_chain_id", f"{structure.get('pdb_id', '?')}:{chain_id}")
        print(f"[BLASTSEL][{uniq}] DIRECT_UNIPROT: {accession}")

    return True


def create_blast_database(force_rebuild: bool = False) -> None:
    """Create a BLAST database from the UniProt FASTA if needed."""
    blast_db_path = _blast_db_path()
    os.makedirs(blast_db_path, exist_ok=True)
    db_prefix = os.path.join(blast_db_path, "uniprot_db")
    pin_file = db_prefix + ".pin"

    if os.path.exists(pin_file) and not force_rebuild:
        return

    makeblastdb = config.get("makeblastdb_executable", "makeblastdb")
    cmd = [
        makeblastdb,
        "-in", _uniprot_fasta_path(),
        "-dbtype", "prot",
        "-out", db_prefix,
    ]
    subprocess.run(cmd, check=True)


def _polymer_residues(chain_data: Dict[str, Any]) -> List[Dict[str, Any]]:
    """Select annotation residues without changing the chain's contact atoms.

    Parser records carry an explicit role; existing dictionary callers without
    that marker retain their previous residue-list meaning.
    """
    return [res for res in chain_data.get("residues", []) if res.get("is_polymer", True)]


def extract_sequence_from_parsed_data(chain_data: Dict[str, Any]) -> str:
    """Extract 1-letter protein-like sequence from parsed chain residues.

    Uses residue key 'residue_name' (project convention) with a fallback to 'resname'.
    Known non-polymers are excluded. Unknown / unmapped polymer residues become 'X'.
    """
    if "residues" not in chain_data and "structure_sequence" in chain_data:
        return chain_data["structure_sequence"]
    # A typed position with no residue name still occupies one letter.
    # Only empty, untyped legacy entries lack a position to represent.
    return "".join(
        "X" if name is None else three_to_one.get(name.capitalize(), "X")
        for name, unit in observed_positions(chain_data.get("residues", ()))
        if name != "" or unit is not None
    )


def _prepare_blast_sequence(chain_data: Dict[str, Any]) -> Tuple[str, bool]:
    """Share normalized sequence eligibility between preflight and search."""
    sequence = extract_sequence_from_parsed_data(chain_data).replace("O", "X")
    if not sequence:
        return sequence, False
    max_x_fraction = float(_blast_config().get("max_x_fraction", 0.20))
    return sequence, not (sequence.count("X") / len(sequence) > max_x_fraction)


def _extract_dbtag_and_accession(sseqid: str) -> Tuple[str, str]:
    """Extract db tag + accession from BLAST sseqid.

    Supported common sseqid patterns:
      - sp|P12345|NAME
      - tr|Q9XXXX|NAME
      - P12345
      - gi|...|ref|P12345.1|
    """
    s = sseqid.strip()

    if "|" in s:
        parts = s.split("|")
        if len(parts) >= 2 and parts[0] in {"sp", "tr"}:
            dbtag = parts[0]
            accession = parts[1]
            return dbtag, accession

        for p in parts:
            p2 = p.strip()
            if p2 and p2[0].isalpha() and any(ch.isdigit() for ch in p2):
                accession = p2.split(".")[0]
                return "unk", accession

    accession = s.split()[0].split(".")[0]
    return "unk", accession


def _protein_name_from_uniprot_title(stitle: str) -> Optional[str]:
    """Try to extract a usable protein name from UniProt FASTA title."""
    if not stitle:
        return None

    left = stitle.strip()

    for token in ("OS=", "OX=", "GN=", "PE=", "SV="):
        if token in left:
            left = left.split(token, 1)[0].strip()

    if " " in left:
        _id, rest = left.split(" ", 1)
        name = rest.strip()
        return name or None

    return None


def _blast_search_parameters(qlen: int) -> Tuple[float, float, float, float, int, Optional[str]]:
    """Return thresholds and process options for one Swiss-Prot query."""
    blast_cfg = _blast_config()
    if qlen < 80:
        thresholds = (1e-6, 0.85, 35.0, 60.0)
    elif qlen < 200:
        thresholds = (1e-10, 0.70, 30.0, 70.0)
    else:
        thresholds = (1e-20, 0.60, 25.0, 80.0)
    short_query_length = int(blast_cfg.get("short_query_length", 80))
    max_targets = (
        int(blast_cfg.get("max_target_seqs_short", 100))
        if qlen < short_query_length
        else int(blast_cfg.get("max_target_seqs_default", 50))
    )
    blast_task = (
        "blastp-short"
        if bool(blast_cfg.get("use_blastp_short", True))
        and qlen < int(blast_cfg.get("very_short_query_length", 30))
        else None
    )
    return (*thresholds, max_targets, blast_task)


def _select_blastp_swissprot_hit(
    query_sequence: str,
    rows: List[str],
    *,
    use_qcovs: bool,
    source_taxid: int | None = None,
    taxonomy: Taxonomy | None = None,
    label: str = "",
    debug: bool = False,
) -> Optional[BlastHit]:
    """Apply the established Swiss-Prot thresholds to one query's rows."""
    qlen0 = len(query_sequence)
    max_evalue, min_query_coverage, min_pident, min_bitscore, _max_targets, _task = (
        _blast_search_parameters(qlen0)
    )
    prefix = f"[BLASTDBG][{label or _seq_cache_key(query_sequence)[:8]}]"
    seen_any = False
    seen_pass_evalue = False
    seen_pass_qcov = False
    seen_pass_pident = False
    seen_pass_bitscore = False
    best_per_accession: Dict[str, Tuple[int, float, float, float, float, str, str]] = {}
    raw_top: List[Tuple[str, str, float, float, float, float, float]] = []

    for index, line in enumerate(rows):
        cols = line.rstrip("\n").split("\t")
        if (use_qcovs and len(cols) < 11) or (not use_qcovs and len(cols) < 10):
            continue
        dbtag, accession = _extract_dbtag_and_accession(cols[1].strip())
        try:
            pident = float(cols[2])
            qstart = int(float(cols[4]))
            qend = int(float(cols[5]))
            qlen = int(float(cols[6]))
            evalue = float(cols[8] if use_qcovs else cols[7])
            bitscore = float(cols[9] if use_qcovs else cols[8])
            title = cols[10] if use_qcovs else cols[9]
        except (TypeError, ValueError):
            continue
        if qlen <= 0:
            continue

        if use_qcovs:
            try:
                qcov = float(cols[7]) / 100.0
            except (TypeError, ValueError):
                qcov = max(0.0, min(1.0, (abs(qend - qstart) + 1) / float(qlen)))
        else:
            qcov = max(0.0, min(1.0, (abs(qend - qstart) + 1) / float(qlen)))

        seen_any = True
        reviewed = 1 if dbtag == "sp" else 0
        if index < 5:
            raw_top.append((dbtag, accession, pident, qcov, evalue, bitscore, min_query_coverage))
        seen_pass_evalue = seen_pass_evalue or evalue <= max_evalue
        seen_pass_qcov = seen_pass_qcov or qcov >= min_query_coverage
        seen_pass_pident = seen_pass_pident or pident >= min_pident
        seen_pass_bitscore = seen_pass_bitscore or bitscore >= min_bitscore

        if evalue > max_evalue:
            continue
        qcov_threshold = min_query_coverage
        if bitscore >= min_bitscore + 40.0 and pident >= min_pident + 5.0:
            qcov_threshold = max(0.0, qcov_threshold - 0.05)
        if qcov < qcov_threshold or pident < min_pident or bitscore < min_bitscore:
            continue

        current = (reviewed, bitscore, evalue, qcov, pident, accession, title)
        previous = best_per_accession.get(accession)
        # Prefer lower E-values, consistently with the cross-accession ranking.
        current_rank = (reviewed, bitscore, -evalue, qcov, pident)
        if previous is None or current_rank > (
            previous[0], previous[1], -previous[2], previous[3], previous[4]
        ):
            best_per_accession[accession] = current

    if not seen_any:
        _diag_inc("fail_no_hits")
        if debug:
            print(f"{prefix} NO_HITS: BLAST returned no rows.")
        return None
    if not best_per_accession:
        if not seen_pass_evalue:
            _diag_inc("fail_evalue")
        elif not seen_pass_qcov:
            _diag_inc("fail_qcov")
        elif not seen_pass_pident:
            _diag_inc("fail_pident")
        elif not seen_pass_bitscore:
            _diag_inc("fail_bitscore")
        else:
            _diag_inc("fail_thresholds_other")
        if debug:
            print(f"{prefix} NO_PASS: no accession passed thresholds.")
            for dbtag, accession, pident, qcov, evalue, bitscore, qcov_threshold in raw_top:
                print(
                    f"{prefix}   top: {dbtag}|{accession} pid={pident:.1f} qcov={qcov:.2f} "
                    f"ev={evalue:.2g} bs={bitscore:.1f} (qthr={qcov_threshold:.2f})"
                )
        return None

    ranked = sorted(
        best_per_accession.values(),
        key=lambda hit: (-hit[0], -hit[1], hit[2], -hit[3], -hit[4]),
    )
    best = ranked[0]
    best_reviewed, best_bitscore, best_evalue, best_qcov, best_pident, best_acc, best_title = best
    dynamic_margin = max(4.0, min(10.0, best_bitscore * 0.05))
    relax = 2.0 if best_reviewed == 1 else 0.0
    if len(ranked) > 1:
        runner_up = ranked[1]
        if best_qcov - runner_up[3] >= 0.10 or best_pident - runner_up[4] >= 10.0:
            relax += 2.0
    effective_margin = max(2.0, dynamic_margin - relax)

    ties = [
        candidate
        for candidate in ranked[1:]
        if best_bitscore - candidate[1] <= effective_margin
    ]

    ambiguous = bool(ties)
    contenders = [best, *ties]
    # Equal review status, bitscore, E-value, coverage and identity. A lower
    # rank cannot win. Unknown lineages must remain in the competition.
    if ties and ties[0][:5] == best[:5]:
        if taxonomy and taxonomy.lineage(source_taxid):
            possible = [
                candidate for candidate in contenders
                if candidate[:5] == best[:5]
                and not taxonomy.incompatible(source_taxid, _hit_taxid(candidate[6]))
            ]
            if len(possible) == 1 and taxonomy.lineage(_hit_taxid(possible[0][6])):
                best_acc, best_title = possible[0][5:]
                _diag_inc("resolved_lineage_tie")
                ambiguous = False
    elif ambiguous and qlen0 >= 80 and all(
        candidate[4] >= 99.0 and candidate[3] >= 0.95
        for candidate in contenders
    ):
        _diag_inc("accepted_perfect_tie")
        ambiguous = False

    if ambiguous:
        _diag_inc("fail_ambiguous_margin")
        if debug:
            print(
                f"{prefix} AMBIGUOUS: best={('sp' if best_reviewed else 'tr')}|{best_acc} "
                f"bitscore={best_bitscore:.1f} margin={effective_margin:.1f} ties={len(ties)}"
            )
        return None

    return BlastHit(
        accession=best_acc,
        reviewed=bool(best_reviewed),
        bitscore=best_bitscore,
        evalue=best_evalue,
        qcov=best_qcov,
        pident=best_pident,
        title=best_title,
        source="blastp_swissprot",
        database="Swiss-Prot",
        matched_id=best_acc,
        representative_accession=best_acc,
        confidence="high",
    )


@dataclass(frozen=True)
class _Alignment:
    row: str
    accession: str
    taxid: int | None
    nident: int
    span: int
    rank: tuple[float, float, float, float]


def _hit_taxid(title: str) -> int | None:
    match = re.search(r"(?:^|\s)OX=(\d+)(?:\s|$)", title)
    return int(match[1]) if match else None


def _parse_alignments(sequence: str, rows: list[str], *, use_qcovs: bool) -> list[_Alignment]:
    """Keep all raw rivals. Rounded pident cannot reconstruct exact match counts."""
    alignments = []
    offset = 8 if use_qcovs else 7
    for row in rows:
        cols = row.rstrip("\r\n").split("\t")
        if len(cols) != offset + 4 or not cols[0].strip() or not cols[1].strip():
            raise ValueError("Malformed BLASTP alignment row (nident required)")
        accession = _extract_dbtag_and_accession(cols[1])[1]
        if not accession.strip():
            raise ValueError("Missing BLASTP subject accession")
        length, start, end, qlen = map(int, cols[3:7])
        nident = int(cols[offset + 3])
        span = end - start + 1
        if (qlen != len(sequence) or not 1 <= start <= end <= qlen
                or length < span or not 0 <= nident <= span):
            raise ValueError("Inconsistent BLASTP alignment length, query span or nident")
        if use_qcovs:
            # Subject coverage can aggregate several HSPs and round down to a whole percent.
            qcovs = float(cols[7])
            if qcovs < 100 * span // qlen:
                raise ValueError("BLASTP subject coverage below the query span")
            coverage = qcovs / 100
        else:
            coverage = span / qlen
        pident = float(cols[2])
        evalue, bitscore = map(float, cols[offset:offset + 2])
        rank = (bitscore, -evalue, coverage, pident)
        if (not all(math.isfinite(value) for value in rank) or not 0 <= coverage <= 1
                or not 0 <= pident <= 100 or evalue < 0 or bitscore < 0):
            raise ValueError("Invalid BLASTP score or coverage")
        # BLAST+ rounds pident to three decimal places. Its denominator includes
        # query gaps, unlike the observed identity test during selection.
        if not math.isclose(pident, 100 * nident / length, rel_tol=0, abs_tol=0.0005000001):
            raise ValueError("Inconsistent BLASTP pident, length or nident")
        alignments.append(_Alignment(row, accession, _hit_taxid(cols[offset + 2]), nident, span, rank))
    return alignments


def _lineage_resolve(sequence: str, alignments: list[_Alignment], *, source_taxid: int | None,
                     taxonomy: Taxonomy | None, use_qcovs: bool = True,
                     label: str = "", debug: bool = False) -> _SearchOutcome:
    """Apply the selection policy independently to one native source context."""
    full = []
    if set(sequence) <= set("ACDEFGHIKLMNPQRSTVWYU"):
        full = [a for a in alignments if a.nident == len(sequence)]
    candidates = alignments
    if full:
        candidates = [a for a in full if not taxonomy or not taxonomy.incompatible(source_taxid, a.taxid)]
        if not candidates:
            return _SearchOutcome("no_hit", reason="no_full_observed_match_no_fallback")
        if len({a.accession for a in candidates}) > 1:
            return _SearchOutcome("no_hit", reason="multiple_full_observed_matches")
    hit = _select_blastp_swissprot_hit(
        sequence, [a.row for a in candidates], use_qcovs=use_qcovs,
        source_taxid=source_taxid, taxonomy=taxonomy, label=label, debug=debug,
    )
    if hit is None:
        reason = "original_quality_rejection" if full else "baseline_abstention"
        return _SearchOutcome("no_hit", reason=reason)
    if full:
        return _SearchOutcome("hit", hit, reason="unique_full_observed_match")
    # A stronger raw HSP of this accession may have failed coverage or quality.
    # Preserve the first equal-ranked row, just as in the original selector.
    selected_rank = (hit.bitscore, -hit.evalue, hit.qcov, hit.pident)
    chosen = next(a for a in candidates if a.accession == hit.accession and a.rank == selected_rank)
    if chosen.nident / chosen.span < 0.95:
        return _SearchOutcome("no_hit", reason="observed_identity_below95")
    if taxonomy and taxonomy.incompatible(source_taxid, _hit_taxid(hit.title)):
        return _SearchOutcome("no_hit", reason="incompatible_native_lineage")
    return _SearchOutcome("hit", hit, reason="observed_identity95")


def _run_blastp_swissprot_batch(
    queries: List[Tuple[str, str, str]],
    *,
    max_workers: int = 1,
    debug: bool = False,
    source_taxids: dict[str, int] | None = None,
) -> Dict[str, _SearchOutcome]:
    """Search each sequence once per batch, then resolve each source separately."""
    results = {
        key: _error_outcome("Swiss-Prot search was not executed")
        for key, _sequence, _label in queries
    }
    if not queries:
        return results
    execution = SearchProcesses(validate_sequence_search_timeout(config.get("sequence_search_timeout_seconds")))
    debug = bool(debug or _DEBUG_BLAST)
    blast_cfg = config.get("blast", {}) if isinstance(config.get("blast"), dict) else {}
    max_sequences = _positive_int_config(blast_cfg.get("batch_max_sequences"), 5000)
    max_fasta_bytes = _positive_int_config(blast_cfg.get("batch_max_fasta_bytes"), 50 * 1024 * 1024)
    taxonomy = configured_taxonomy()
    contexts: dict[str, list[tuple[str, str]]] = {}
    groups: Dict[Tuple[float, int, Optional[str]], List[Tuple[str, str, str]]] = {}
    for query in queries:
        key, sequence, label = query
        contexts.setdefault(sequence, []).append((key, label))
        if len(contexts[sequence]) > 1:
            continue
        max_evalue, _, _, _, max_targets, task = _blast_search_parameters(len(sequence))
        groups.setdefault((max_evalue, max_targets, task), []).append(query)

    jobs: List[Tuple[float, int, Optional[str], List[Tuple[str, str, str]]]] = []
    for (max_evalue, max_targets, task), group_queries in groups.items():
        for chunk in _chunk_sequence_queries(
            group_queries,
            max_sequences=max_sequences,
            max_fasta_bytes=max_fasta_bytes,
        ):
            jobs.append((max_evalue, max_targets, task, chunk))

    def run_job(
        job: Tuple[float, int, Optional[str], List[Tuple[str, str, str]]]
    ) -> Dict[str, _SearchOutcome]:
        execution.check()
        max_evalue, max_targets, task, chunk = job
        chunk_results = {
            key: _error_outcome("Swiss-Prot batch did not complete")
            for _, sequence, _ in chunk for key, _ in contexts[sequence]
        }
        unique_id = str(uuid.uuid4())[:8]
        prefix = f"[BLASTDBG][batch {unique_id}]"
        _diag_inc("blast_calls")
        try:
            with tempfile.TemporaryDirectory(prefix="pdb2net-blast-") as temp_dir:
                query_file = os.path.join(temp_dir, "queries.fasta")
                output_file = os.path.join(temp_dir, "blast_results.tsv")
                query_ids = _write_query_fasta(query_file, chunk)

                db_prefix = os.path.join(_blast_db_path(), "uniprot_db")
                outfmt_qcovs = "6 qseqid sseqid pident length qstart qend qlen qcovs evalue bitscore stitle nident"
                outfmt_span = "6 qseqid sseqid pident length qstart qend qlen evalue bitscore stitle nident"

                def run_process(outfmt: str) -> subprocess.CompletedProcess[str]:
                    command = [
                        _blast_executable(),
                        "-query", query_file,
                        "-db", db_prefix,
                        "-out", output_file,
                        "-evalue", str(max_evalue),
                        "-max_target_seqs", str(max_targets),
                        "-outfmt", outfmt,
                    ]
                    max_hsps = int(_blast_config().get("max_hsps", 1))
                    if max_hsps > 0:
                        command.extend(["-max_hsps", str(max_hsps)])
                    if task:
                        command.extend(["-task", task])
                    return execution.run(command, tool="BLASTP")

                use_qcovs = True
                process_result = run_process(outfmt_qcovs)
                if process_result.returncode != 0:
                    stderr = (process_result.stderr or "").lower()
                    if any(token in stderr for token in ("qcovs", "outfmt", "unknown", "unrecognized")):
                        use_qcovs = False
                        # The failed process may have left an empty or partial result.
                        output_file = os.path.join(temp_dir, "blast_span_results.tsv")
                        process_result = run_process(outfmt_span)
                if process_result.returncode != 0:
                    _diag_inc("blast_error")
                    error = (process_result.stderr or "").strip()
                    for key in chunk_results:
                        chunk_results[key] = _error_outcome(
                            f"BLASTP exited with code {process_result.returncode}: {error[:400]}"
                        )
                    if debug:
                        print(f"{prefix} ERROR: {error[:400]}")
                    return chunk_results
                if not os.path.exists(output_file):
                    _diag_inc("blast_no_output")
                    for key in chunk_results:
                        chunk_results[key] = _error_outcome("BLASTP did not create its output file")
                    return chunk_results

                rows_by_query: Dict[str, List[str]] = {query_id: [] for query_id in query_ids}
                with open(output_file, "r", encoding="utf-8") as handle:
                    for line in handle:
                        query_id = line.split("\t", 1)[0]
                        if query_id not in rows_by_query:
                            raise ValueError("Unexpected BLASTP query identifier")
                        rows_by_query[query_id].append(line)
                for query_id, (_, sequence, _) in query_ids.items():
                    alignments = _parse_alignments(sequence, rows_by_query[query_id], use_qcovs=use_qcovs)
                    for key, label in contexts[sequence]:
                        chunk_results[key] = _lineage_resolve(
                            sequence, alignments, source_taxid=(source_taxids or {}).get(key),
                            taxonomy=taxonomy, use_qcovs=use_qcovs, label=label, debug=debug,
                        )
                        _diag_inc("accepted" if chunk_results[key].hit else chunk_results[key].reason)
        except SearchAborted:
            raise
        except Exception as exc:
            _diag_inc("blast_exception")
            for key in chunk_results:
                chunk_results[key] = _error_outcome(f"BLASTP batch exception: {exc}")
            if debug:
                print(f"{prefix} EXCEPTION: {exc}")
        return chunk_results

    worker_count = max(1, min(_positive_int_config(max_workers, 1), len(jobs)))
    try:
        with ThreadPoolExecutor(max_workers=worker_count) as executor:
            try:
                for chunk_results in executor.map(run_job, jobs):
                    results.update(chunk_results)
            except BaseException:
                # Signal before the executor context waits for its workers.
                execution.cancel()
                raise
    except SearchAborted as exc:
        raise SequenceSearchError(str(exc)) from exc
    return results


def run_blast_search(query_sequence: str, label: str = "", debug: bool = False) -> Optional[BlastHit]:
    """Run Swiss-Prot BLASTP for one query via the bounded batch path."""
    outcome = _run_blastp_swissprot_batch(
        [("query", query_sequence, label)],
        max_workers=1,
        debug=debug,
    )["query"]
    if outcome.is_error:
        raise SequenceSearchError(f"Swiss-Prot BLASTP search failed: {outcome.error}")
    return outcome.hit


def _positive_int_config(raw: Any, default: int) -> int:
    """Return a positive integer config value, falling back for invalid input."""
    try:
        value = int(raw)
    except (TypeError, ValueError):
        return default
    return value if value > 0 else default


def _fasta_record(sequence: str, index: int | None) -> tuple[str, bytes]:
    query_id = "query" if index is None else f"q{index:06d}"
    return query_id, f">{query_id}\n{sequence}\n".encode("utf-8")


def _write_query_fasta(path: str, chunk: list[tuple[str, str, str]]) -> dict[str, tuple[str, str, str]]:
    query_ids = {}
    with open(path, "wb") as handle:
        for index, query in enumerate(chunk):
            query_id, record = _fasta_record(query[1], None if len(chunk) == 1 else index)
            query_ids[query_id] = query
            handle.write(record)
    return query_ids


def _chunk_sequence_queries(
    queries: List[Tuple[str, str, str]],
    *,
    max_sequences: int,
    max_fasta_bytes: int,
) -> List[List[Tuple[str, str, str]]]:
    """Split intact queries by count and the bytes written to each FASTA file."""
    chunks: List[List[Tuple[str, str, str]]] = []
    current: List[Tuple[str, str, str]] = []
    current_bytes = 0

    for query in queries:
        sequence = query[1]
        # Budget the first numbered ID too, since adding a second query
        # changes the first header from >query to >q000000.
        record_bytes = len(_fasta_record(sequence, len(current))[1])
        if current and (len(current) >= max_sequences or current_bytes + record_bytes > max_fasta_bytes):
            chunks.append(current)
            current = []
            current_bytes = 0
            record_bytes = len(_fasta_record(sequence, 0)[1])
        if record_bytes > max_fasta_bytes:
            single_bytes = len(_fasta_record(sequence, None)[1])
            if single_bytes > max_fasta_bytes:
                raise SequenceSearchError(
                    f"One FASTA query needs {single_bytes} bytes. "
                    f"Increase blast.batch_max_fasta_bytes (currently {max_fasta_bytes})."
                )
        current.append(query)
        current_bytes += record_bytes

    if current:
        chunks.append(current)
    return chunks


def classify_molecule_type(chain_data: Dict[str, Any], label: str = "", debug: bool = False) -> str:
    """Infer molecule type based on polymer residue composition.

    Reads residue key 'residue_name' with fallback to 'resname'. When names
    cannot determine a type, use consistent supported polymer-type metadata.
    """
    if "residues" not in chain_data and "structure_molecule_type" in chain_data:
        return chain_data["structure_molecule_type"]
    residues = _polymer_residues(chain_data)
    if not residues:
        return "Unknown"

    aa_count = 0
    nt_count = 0
    unk_count = 0

    for r in residues:
        res = str(r.get("residue_name") or r.get("resname") or "").strip().upper()
        if not res:
            continue

        res = normalize_residue_name(res)

        if res in AMINO_ACIDS:
            aa_count += 1
        elif res in DNA_RESIDUES or res in RNA_RESIDUES:
            nt_count += 1
        else:
            unk_count += 1

    total = aa_count + nt_count + unk_count
    if total == 0:
        return "Unknown"

    aa_frac = aa_count / total
    nt_frac = nt_count / total

    if aa_frac >= 0.50:
        return "Protein"
    if nt_frac >= 0.50:
        if any(normalize_residue_name(rr.get("residue_name") or rr.get("resname")) in DNA_RESIDUES for rr in residues):
            if any(normalize_residue_name(rr.get("residue_name") or rr.get("resname")) in RNA_RESIDUES for rr in residues):
                return "DNA/RNA"
            return "DNA"
        if any(normalize_residue_name(rr.get("residue_name") or rr.get("resname")) in RNA_RESIDUES for rr in residues):
            return "RNA"
        return "Nucleic Acid"

    types = {POLYMER_MOLECULE_TYPES.get(res.get("polymer_type")) for res in residues}
    if None not in types:
        if len(types) == 1:
            return next(iter(types))
        if types <= {"DNA", "RNA", "DNA/RNA"}:
            return "DNA/RNA"
    return "Unknown"


def parallel_blast_search(
    parsed_data: List[Dict[str, Any]], max_workers: int = 16, *,
    run_queries: dict[str, tuple[str, int | None] | None] | None = None,
) -> None:
    """Run BLASTP in parallel for all eligible chains and update them in-place."""
    debug = _DEBUG_BLAST

    _diag_reset()

    na_types = NUCLEIC_ACID_TYPES

    # Final decisions depend on both sequence and native lineage.
    taxonomy = configured_taxonomy()
    source_taxids: dict[str, int] = {}
    seq_groups: dict[tuple[str, int | None], list[tuple[dict, str]]] = {}

    def _apply_result(chain: Dict[str, Any], label: str, outcome: _SearchOutcome) -> None:
        chain["swissprot_decision"] = outcome.reason or outcome.status
        hit = outcome.hit
        if hit:
            chain["annotation_source"] = hit.source
            chain["matched_database"] = hit.database
            chain["matched_id"] = hit.matched_id or hit.accession
            chain["representative_accession"] = hit.representative_accession or hit.accession
            chain["annotation_confidence"] = hit.confidence
            chain["alignment_identity_percent"] = float(hit.pident)
            chain["query_coverage_percent"] = round(hit.qcov * 100, 6)
            chain["search_evalue"] = float(hit.evalue)
            source, target = chain.get("native_taxid"), _hit_taxid(hit.title)
            checked = taxonomy and taxonomy.lineage(source) and taxonomy.lineage(target)
            chain["lineage_check"] = "unavailable"
            if checked:
                chain["lineage_check"] = "incompatible" if taxonomy.incompatible(source, target) else "compatible"

            if _is_uniprotkb_accession(hit.accession):
                chain["uniprot_id"] = hit.accession
            else:
                _diag_inc("skip_non_uniprotkb_accession")
            chain["molecule_type"] = "Protein"

            chain["molecule_name"] = _protein_name_from_uniprot_title(hit.title) or f"Matched UniProt: {hit.accession}"

            if debug:
                src = hit.source
                print(
                    f"[BLASTRES][{label}] HIT: {src}|{hit.accession} qcov={hit.qcov:.2f} "
                    f"pid={hit.pident:.1f} conf={hit.confidence} → molecule_type=Protein"
                )
        else:
            if debug:
                print(f"[BLASTRES][{label}] NO_HIT")
            mt = (chain.get("molecule_type") or "").strip()
            if mt in ("", "Unknown") or chain.get("molecule_type") is None:
                chain["molecule_type"] = classify_molecule_type(chain, label=label, debug=debug)

    for structure in parsed_data:
        pdb_id = structure.get("pdb_id", "?")
        file_path = structure.get("file_path", "?")
        _apply_direct_uniprot_to_structure(structure, debug=debug)

        for chain in structure.get("atom_data", []):
            _diag_inc("pre_chains_seen")
            chain_id = chain.get("chain_id", "?")
            uniq = chain.get("unique_chain_id", f"{pdb_id}:{chain_id}")
            label = f"{uniq} ({os.path.basename(str(file_path))})"

            # An enriched SIFTS file can intentionally map one chain to
            # multiple best UniProt accessions (for example fusion proteins).
            # Preserve that ambiguity instead of replacing it with one BLAST
            # hit and thereby creating a misleading protein identity node.
            if (
                chain.get("embedded_uniprot_status") == "ambiguous_multi_mapping"
                and chain.get("annotation_source") == "embedded_sifts"
            ):
                _diag_inc("pre_skip_embedded_ambiguous")
                continue
            if chain.get("external_sifts_status") == "ambiguous_external_mapping":
                _diag_inc("pre_skip_external_ambiguous")
                continue

            if chain.get("uniprot_id") not in [None, "Unknown"]:
                _diag_inc("pre_skip_has_uniprot")
                if debug:
                    print(f"[BLASTSEL][{label}] SKIP: already has uniprot_id={chain.get('uniprot_id')}")
                continue

            mt0 = chain.get("molecule_type")
            mt = (mt0 or "").strip()
            if mt in ("", "Unknown") or mt0 is None:
                inferred = classify_molecule_type(chain, label=label, debug=debug)
                chain["molecule_type"] = inferred
                mt = inferred

            if mt in na_types:
                _diag_inc("pre_skip_nucleic_acid")
                if debug:
                    print(f"[BLASTSEL][{label}] SKIP: molecule_type={mt}")
                continue

            sequence, passes_quality = _prepare_blast_sequence(chain)
            if not sequence:
                chain["search_skipped"] = "no_query_sequence"
                _diag_inc("pre_skip_empty_sequence")
                if debug:
                    print(f"[BLASTSEL][{label}] SKIP: empty sequence (residues={len(chain.get('residues', []))})")
                continue

            x_fraction = (sequence.count("X") / len(sequence)) if sequence else 1.0

            if debug:
                print(f"[BLASTSEL][{label}] candidate mol_type={mt or 'Unknown'} qlen={len(sequence)} Xfrac={x_fraction:.3f}")

            if not passes_quality:
                chain["search_skipped"] = "too_many_unknown_residues"
                _diag_inc("pre_skip_xfrac")
                mt1 = (chain.get("molecule_type") or "").strip()
                if mt1 in ("", "Unknown") or chain.get("molecule_type") is None:
                    chain["molecule_type"] = classify_molecule_type(chain, label=label, debug=debug)

                if debug:
                    print(
                        f"[BLASTSEL][{label}] SKIP_X: Xfrac={x_fraction:.3f} exceeds configured maximum "
                        f"(molecule_type={chain.get('molecule_type')})"
                    )
                continue

            _diag_inc("pre_candidates_for_blast")

            lineage = taxonomy.lineage(chain.get("native_taxid")) if taxonomy else ()
            context = (sequence, lineage[0] if lineage else None)
            seq_groups.setdefault(context, []).append((chain, label))

    if seq_groups:
        unique_sequences = len({sequence for sequence, _taxid in seq_groups})
        candidate_chains = sum(map(len, seq_groups.values()))
        saved_calls = candidate_chains - unique_sequences
        _diag_inc("pre_dedup_unique_sequences", unique_sequences)
        if saved_calls > 0:
            _diag_inc("pre_dedup_saved_blast_calls", saved_calls)

    # Exact queries determine the groups. If distinct groups share a storage
    # key, bypass SQLite for this batch and keep their search results separate.
    # Retain only query text and lineage across batches that can share SQLite.
    seen = run_queries if _CACHE_ENABLED and run_queries is not None else {}
    cache_keys = []
    unambiguous = True
    for context in seq_groups:
        seq, taxid = context
        key = _seq_cache_key(seq) + (f":taxid={taxid}" if taxid is not None else "")
        if seen.setdefault(key, context) != context:
            seen[key] = None  # Keep the key ambiguous for the rest of this run.
            unambiguous = False
        cache_keys.append(key)
    to_blast = []
    for index, ((sequence, taxid), targets) in enumerate(seq_groups.items()):
        seq_key = cache_keys[index] if unambiguous else f"query-{index}"
        cached = _cache_get(seq_key) if unambiguous else None
        if cached is not None:
            _diag_inc("blast_cache_hit")
            for chain, label in targets:
                _apply_result(chain, label, cached)
        else:
            _diag_inc("blast_cache_miss")
            if taxid is not None:
                source_taxids[seq_key] = taxid
            to_blast.append((len(sequence), seq_key, sequence, targets))

    # Keep the old behavior of sorting by query length for larger workloads
    if len(to_blast) > 40:
        to_blast.sort(key=lambda t: t[0])

    swissprot_queries: List[Tuple[str, str, str]] = []
    for _qlen, seq_key, seq, targets in to_blast:
        label0 = targets[0][1] if targets else ""
        label_call = f"{label0} (+{len(targets) - 1} dup)" if len(targets) > 1 else label0
        swissprot_queries.append((seq_key, seq, label_call))
    search_results = _run_blastp_swissprot_batch(
        swissprot_queries,
        source_taxids=source_taxids,
        max_workers=max_workers,
        debug=debug,
    )

    search_errors: List[str] = []
    for _qlen, seq_key, _seq, targets in to_blast:
        outcome = search_results.get(
            seq_key,
            _error_outcome("Sequence-search batch omitted the query result"),
        )
        if outcome.is_error:
            _diag_inc("search_error")
            search_errors.append(f"{seq_key[:12]}: {outcome.error}")
            if debug:
                print(f"[BLASTRES][{targets[0][1] if targets else seq_key}] SEARCH_ERROR: {outcome.error}")
        elif unambiguous:
            _cache_put(seq_key, outcome)

        for chain, label in targets:
            _apply_result(chain, label, outcome)

    if search_errors:
        raise SequenceSearchError(
            f"Sequence search failed for {len(search_errors)} unique query context(s); "
            f"first error: {search_errors[0]}"
        )

    _diag_print_summary()
