# Server Backend Usage

External applications call PDB2Net through its installed CLI or documented Python API and output contracts. Core receives filesystem paths and validated configuration;
the caller owns HTTP validation, access policy, scheduling, notifications and
deployment. No particular web framework, database or adapter repository is
required by Core.

Use `pdb2net run` for supplied structure files. Applications with a managed
structure collection can call the [prepared-input API](prepared_structures.md)
in a fresh child process. Core owns scientific processing; the application owns
its store, updates and strictly read-only runtime retrieval.

## Recommended Worker Command

Configure the [reference paths](#required-configuration) first. Both
commands require a nonempty `reference_manifest_id` for `--web-output-dir`.
Replace the example value with the ID of the active reference generation.

```bash
PDB2NET_REFERENCE_MANIFEST_ID=example-refs-v1-blastp-2.16.0 \
pdb2net run \
  --input-dir /path/to/job/inputs \
  --output-dir /path/to/job/work \
  --web-output-dir /path/to/job/outputs \
  --headless
```

For production worker images, install PDB2Net as a Python package and use the
`pdb2net` console script without requiring a source checkout.

The module form is useful for local development or transitional deployments
where the console script is not installed:

```bash
PDB2NET_REFERENCE_MANIFEST_ID=example-refs-v1-blastp-2.16.0 \
python3 -m pdb2net run \
  --input-dir /path/to/job/inputs \
  --output-dir /path/to/job/work \
  --web-output-dir /path/to/job/outputs \
  --headless
```

Use Python 3.11 or 3.12 in the worker image. The project is developed and
tested against those versions; avoid Python 3.13 unless the dependency stack is
explicitly verified there.

## Capability And Compatibility Probe

Before a real worker accepts jobs, it should run the configuration-free probe:

```bash
pdb2net --version
pdb2net capabilities --json
```

The JSON document is the stable handshake between Core and an external worker.
It reports the PDB2Net package version, capability schema, CLI contract, web
output contract, prepared-facts schema, available commands, input
formats, network outputs, model policies, and relevant features. The probe does not
load machine-local configuration or inspect reference data.

`input_formats` lists `.pdb`, `.cif`, `.mmcif`, `.pdb.gz`, `.cif.gz`,
and `.mmcif.gz` for Web and MCP uploads.
The Core file reader and local CLI also accept PDB files named `.ent`
or `.ent.gz`. These two aliases are outside the server handshake.

Capability schema 4 is intentionally small. Integrations check the required
scalar contract versions and that their required command, format, output,
policy, and feature members are present. They do not compare the complete JSON
document and do not duplicate Core's CLI, configuration, scientific, CX2, or
CSV semantics. The worker image pins the installed package revision separately.

Real web workers set finite values for
`resource_limits.max_detailed_interaction_rows`,
`resource_limits.max_detailed_interaction_bytes`, and
`resource_limits.min_output_free_bytes` whenever detailed atom-interaction CSV
export is offered. PDB2Net checks those cumulative limits while serializing and
publishes each CSV only after the complete file has been written successfully.
Before opening a table, Core checks the filtered contact counts against the
remaining row budget. An interaction shared by several requested assemblies
contributes once per matching table. Byte limits include headers.
Exact-source reuse preserves upload priority for this budget. Explicit
prepared IDs follow uploads in request order.

For web output with networks requested, a row or byte overflow omits the
affected input's contact tables as a group. Completed tables and networks
remain available. After a byte overflow no further tables are attempted.
Check `skipped_outputs` for `output_type: detailed_interactions`, the input
name and reason. Corresponding warnings identify the row or byte limit.
Counts and file lists describe only completed files. A run with no remaining
artifacts fails. CSV-only jobs, runs without web output, storage failures
and data validation errors still fail on the original error path.
Standalone defaults remain `null` so local scientific workflows choose their
own appropriate budgets explicitly.

## Package Installation Requirements

The installed package includes PDB2Net's shared default configuration files:

- `pdb2net/configs/config.base.json`
- `pdb2net/configs/config.linux.json`
- `pdb2net/configs/config.windows.json`
- `pdb2net/configs/config.darwin.json`
- `pdb2net/configs/config.local.example.json`

It intentionally does not include `pdb2net/configs/config.local.json`, because
that file is for machine-specific paths and may contain local reference data
locations. Server deployments should provide reference data paths through
environment variables or a per-job `--config` file.

An adapter can give each job a writable temporary BLAST cache while keeping
reference data read-only. Cache placement is caller configuration; Core does
not require a shared persistent cache service.

Before switching a worker image to `PDB2NET_COMMAND=pdb2net`, verify the
installed package from outside the source tree:

```bash
python3 -m pip install .
cd /tmp
python3 -c 'import pdb2net, pathlib; root = pathlib.Path(pdb2net.__file__).parent; print((root / "configs/config.base.json").exists()); print((root / "configs/config.local.json").exists())'
pdb2net --help
pdb2net capabilities --json
```

Expected output for the config check is `True` for `config.base.json` and
`False` for `config.local.json`.

## Required Configuration

For web workers, provide reference data through an explicit `--config` file or
environment variables. `pdb2net/configs/config.local.json` is acceptable for a
local workstation checkout, but should not be used as the production deployment
mechanism for installed worker packages.

- `PDB2NET_REFERENCE_MANIFEST_ID` or `reference_manifest_id` in JSON identifies
  the [immutable reference generation](runtime-reference-decisions.md),
  including search tool versions. Web output requires this value even when
  all reference paths are set. Core reports it as `references.manifest_id`.
- `PDB2NET_PDB_FASTA`: `pdb_seqres.txt`
- `PDB2NET_SIFTS_TSV`: `pdb_chain_uniprot.tsv`
- `PDB2NET_UNIPROT_FASTA`: Swiss-Prot FASTA
- `PDB2NET_BLAST_DB`: folder containing `uniprot_db.pin`, `uniprot_db.phr`,
  and `uniprot_db.psq`
- `PDB2NET_TAXONOMY` points to the optional [NCBI lineage snapshot](runtime-reference-decisions.md).
  Pin it with the other references. The `annotations.swissprot` summary reports
  effective selection settings, taxonomy digest, source coverage and decisions.
- `PDB2NET_BLASTP`: `blastp` executable path or command name
- `PDB2NET_BLAST_CACHE_PATH`: writable SQLite cache path, recommended for
  server deployments

Use `--headless` or `PDB2NET_OPEN_IN_CYTOSCAPE=false` for web jobs. A running
Cytoscape desktop UI should not be required on servers.

For public workers, set hard limits in the server-controlled JSON configuration.
The package defaults are `null` (unlimited) for backward compatibility:

```json
{
  "workers": {"parsing": 2},
  "resource_limits": {
    "max_input_files": 50,
    "max_total_input_bytes": 2500000000,
    "max_single_input_bytes": 600000000,
    "max_processing_batch_bytes": 600000000,
    "max_total_input_expanded_bytes": 2500000000,
    "max_single_input_expanded_bytes": 600000000
  },
  "network_annotations": {
    "use_embedded_sifts": true,
    "tooltip_fields": ["uniprot"],
    "max_tooltip_segments_per_database": 20
  },
  "combined_graph_limits": {
    "max_nodes": 50000,
    "max_edges": 500000
  }
}
```

Compressed upload limits and expanded limits are independent. Gzip input is
streamed to validate decompression, CRC, nested-gzip rejection, and expansion
limits before scientific processing. The processing-batch limit bounds the sum
of expanded file sizes parsed, annotated,
and distance-checked at once. After each batch, atom coordinates are discarded;
only compact chain metadata and interaction summaries remain for final network
exports. It is a scheduling bound, not a guaranteed process-RSS ceiling, because
parsed in-memory expansion depends on structure complexity.

Worker concurrency and admission limits are deployment decisions for the caller.
Choose them from measured memory, storage and execution costs on the target
system; Core's processing-batch limit alone does not establish a safe job count.

## Prepared input integration

Core exposes `prepare_structure` and `analyze_prepared` through the installed
Python package. An adapter may retain reference-independent facts and atom
contacts offline, then pass selected validated entries to Core for fresh
annotation and export. No archive or persistence implementation is part of Core.
See [the facts API](prepared_structures.md) for exact fields and profiles.

A runtime reader must not download, populate or silently replace a missing
entry. Select one immutable structure snapshot and one immutable reference
generation at job start. Reference changes do not require geometry rebuilding.
Use a fresh process and explicit configuration paths for each generation.
Detailed CSV export is supported when the caller supplies complete contact
iterators; network-only requests do not need those iterators.

## Output Contract

The current output contract is **3.2**. `prepared_inputs` is a required top-level
field: null for fully raw/failed runs, otherwise provenance for the reused subset described in
[prepared structures](prepared_structures.md#public-contracts-and-provenance).
The former `references.precomputed_store` block is removed. `references.manifest_id`
identifies the current annotation references, independently of geometry.


PDB2Net always keeps its normal timestamped internal output under
`--output-dir`, with folders such as:

- `combined/`
- `protein/`
- `chain/`
- `distances/`
- `runtime_analysis.txt`
- `manifest.json`
- `run_summary.json`

Run directories are reserved atomically. Concurrent runs that start during the
same second receive distinct names; collisions use suffixes such as `_2` while
retaining the timestamp prefix.

The local manifest and run summary list each selected network file in
`outputs.network_files`, including `*.graphml`, `*_nodes.csv` and `*_edges.csv`.
`counts.network_files` counts files. The effective `config.network_formats`
defaults to `["cx2"]`. Detailed atom tables remain in `interaction_csv_files`.
When publishing networks with `--web-output-dir`, include `cx2` in the list.
Additional formats stay in the local run directory. The web output contract
is 3.2 and carries only CX2 networks and the optional atom tables.
For contact tables, follow the [CSV decoding rules](../README.md#reading-csv-files)
before matching identifiers to CX2. The eleven columns are unchanged.

When `--web-output-dir` is provided, PDB2Net also creates a stable
user-facing structure:

```text
outputs/
├── summary.json
├── networks/
│   └── *.cx2
└── interactions/
    └── *.csv
```

The Web output path must be absent or an existing empty regular directory.
Core reserves it before processing, accepts the empty directory created by the
worker, and rejects a non-empty target without modifying its existing files.
Workers and standalone callers must use a fresh Web output path for every run.
The internal and public roots must be disjoint after path resolution.
An overlap or an already populated explicit run path fails before writing
reports there. Treat the process exit code as authoritative when no new
summary can be published.

A failed-run summary is diagnostic-only and lists no public networks or
interaction tables. If publication fails partway through, Core removes the
partial copies created by that attempt, including on an interrupt during
copying. Internal run artifacts remain available for diagnosis.
The public report uses short error messages derived from the error code.
The internal manifest keeps the original exception text, which can include
local paths. Keep this manifest private.

The `biological_assemblies` and `model_position` capabilities identify support
for [coordinate selection](network-semantics-decision.md). Successful inputs
carry `coordinates` and `variants` in `structure_inputs`. Each variant has a
deposited ID (null for original coordinates), output label, usable model
positions and a `files` mapping from generated basenames to `chain`, `protein`,
`contacts` or the integer position of a model-specific chain graph. Only serve
files listed by the corresponding artifact list. Multiple variants still
count as one input. Inspect `config.structure_assembly_policy` and
`config.structure_model_policy` for the request. The default `auto` selects a unique declared NMR representative or position 1. Read `variants[].models` for the actual positions and `coordinates.model_numbers` for their corresponding serial numbers. An explicit missing selection
raises `ASSEMBLY_UNAVAILABLE` or `MODEL_UNAVAILABLE`. Invalid definitions and
expansion limits raise `INVALID_ASSEMBLY` or `ASSEMBLY_LIMIT_EXCEEDED`.
Optional `variants[].single_chain_models` lists positions with exactly one
eligible chain. Inter-chain contacts are impossible at these positions.
A standard versioned AlphaFold name supplies `structure_inputs[].alphafold`
with `entry_id` and numeric `version` if consistent with the resolved identity.
The version is a filename claim, independent of the selected coordinate model.

Contract `3.2` retains `identities` and `structure_inputs` alongside annotation
counts, reference identity/metadata, resource observations, and
`skipped_outputs`. Combined graphs
over the configured node or edge cap are listed in `skipped_outputs` and
`warnings`; the job still succeeds and retains its other outputs. `summary.json`
also includes `output_contract_version` and `pdb2net_version` so workers can
detect the structure they are reading. The `config` object mirrors the relevant
runtime settings from the internal `run_summary.json`, which lets a web UI show
the exact defaults or advanced settings used for a job.
If analysis rejects the configuration before a validated snapshot exists,
the diagnostic report contains an empty `config` object. A settings file that
cannot be read or decoded can stop the CLI before it creates any output.

The four network projections and their model restrictions are described in the
[README](../README.md#what-the-four-network-outputs-mean). Cross-file `identity`
links carry zero geometric contact count; they still contribute to the number
of exported edges in artifact metadata. These count fields retain their meaning in summary contract `3.2`. Interpret contact analyses using the edge type, not merely a positive
or zero weight.

### File exclusions and result status

Search timeouts are operational errors, not excludable input-file problems.
The optional `sequence_search_timeout_seconds` is recorded in the existing
runtime config snapshot; it does not change contract versions or the scientific
store profile. A search timeout uses the existing failed-run/diagnostic path.
An interrupted folder-based run reports `RUN_INTERRUPTED`; the CLI exits 130
for user interruption. No successful subset is released for these failures.

Raw-file runs may successfully produce results for a subset of the submitted
files. An explicitly recognized content failure produces one warning with code
`INPUT_FILE_SKIPPED`; its message contains the filename, original cause code,
explanation and correction advice. The messages use public file labels, not
server paths. No additional full structure-parsing pass is performed.

`MISSING_CHAIN_ID` identifies an empty or whitespace-only chain identifier in
a selected model. The entire file is omitted, including its named chains; the
message asks the user to correct the identifiers or export the structure again.
The existing model selection applies (`first` ignores later models). This cause
uses the ordinary `INPUT_FILE_SKIPPED` warning and needs no adapter-specific
classification or additional UI. Preparation rejects this cause; an adapter
must not expose an incomplete structure as available.

`INVALID_ATOM_COORDINATES` identifies a missing Cartesian column in an mmCIF
atom table or a missing, malformed or nonfinite coordinate of a contact atom
in a selected model. The raw input is omitted with `INPUT_FILE_SKIPPED` and
the cause in its message. Other usable inputs continue. With no usable
inputs, the job fails and retains the diagnostics. Preparation must not
publish an incomplete structure or substitute zero for a missing coordinate.

Q01 uses the same fields for `INVALID_ATOM_OCCUPANCY` and
`AMBIGUOUS_ATOM_IDENTITY` file exclusions. If other chains remain usable,
`CHAIN_WITHOUT_CONTACT_ATOMS` describes the omitted chain and model in an
ordinary warning; the file still counts as analyzed. Display that warning with
the existing warning list, without counting it as an omitted file. Explicit
zero occupancy and excluded ligands do not individually produce warnings;
missing occupancy is accepted silently. Contact and CSV semantics are described
in the [README](../README.md). CSV columns and public contracts are unchanged.

`MMCIF_ATOM_LABEL_FALLBACK` is an ordinary warning for an analyzed mmCIF
file. Its count covers source atom rows with a missing chemical name and an
available author name. C-alpha selection falls back to the author name for
those rows. Core emits one warning per affected file on raw and prepared
runs, subject to the public summary limit below.
Different, valid author and chemical names alone produce no warning.

`INVALID_EMBEDDED_SIFTS_SEGMENT` reports discarded mapping evidence, including
contradictory author chains or entity identifiers. `PARTIAL_SIFTS_MAPPING`
identifies an observed gap in the selected assignment. Protein edges and
contact CSV identifiers still describe whole chains. See
[partial mappings](network-semantics-decision.md#partial-sifts-mappings).
Conflicting prediction identifiers can produce `AMBIGUOUS_UNIPROT_IDENTITY`
or `UNIPROT_FILENAME_DBREF_MISMATCH`. Eligible unassigned chains proceed
through sequence search. These warnings do not denote skipped files.

`AMBIGUOUS_POLYMER_POSITIONS` reports the number of observed source positions
with different normalized residue identities in the retained chains of the
selected models. Each counts once for length and contributes one `X` to
the structural search sequence. Core emits one ordinary warning per affected
file before assembly copies are generated. The input remains analyzed and all
eligible atom alternatives still participate in contacts.

A file within the fixed finite-negative-occupancy allowance remains an analyzed
input. `NEGATIVE_OCCUPANCY_ATOMS_SKIPPED` reports omitted atom positions, not an
omitted file. Show it in the existing warning list. Each selected model must
have at most 2% negative positions among otherwise contact-relevant nonzero or
unknown-occupancy heavy-atom positions. Nonnumeric/nonfinite values and a model
above the limit remain `INVALID_ATOM_OCCUPANCY` file exclusions. This is part of
normal parsing, not an additional upload inspection or a configurable option.

The public summary keeps `INPUT_FILE_SKIPPED`,
`NEGATIVE_OCCUPANCY_ATOMS_SKIPPED` and warnings for omitted contact
tables outside the limit of 100 other warnings.

| Outcome | CLI / Core summary | Adapter interpretation |
| --- | --- | --- |
| All inputs analyzed | Exit 0, `success` | Completed; display any other warnings. |
| Usable subset analyzed | Exit 0, `success`, `INPUT_FILE_SKIPPED` warnings | Completed with exclusions; show the counts and complete file report prominently. |
| No usable inputs or global failure | Nonzero exit, `failed` | No results released; show diagnostics when available. |

On a successful raw run, `input_files`, `identities`, `structure_inputs` and
`counts.structures` describe only analyzed files. `resources.input.files` is the
original submitted count; analyzed files plus exclusion warnings must equal
that count. Combined networks describe only the analyzed subset. A zero exit
code alone does not establish dataset completeness.

Failed summaries retain any file-exclusion warnings already collected, alongside
the global error, with no downloadable networks or interaction tables. After
a global interruption, the file report need not cover inputs not yet processed.
Adapters must validate a failed summary before retaining it, remove partial
result artifacts, and distinguish a diagnostic-report download from a successful
result download. Display warnings as escaped text; do not parse their message
strings as structured fields or rebuild Core's error classification in Web.

Exclusion feedback remains required independently of the version handshake.
Prepared-input analysis does not silently return a subset of requested entries.

## Reproducing an analysis

Use the existing summary and artifacts together. No additional report is required.

- `pdb2net_version`, `config`, `structure_inputs` and `prepared_inputs` describe
  the software, cutoffs, contact filters, requested policies, actual variants
  and prepared revisions. `source_sha256` hashes the expanded input bytes.
  Compression wrappers do not affect this digest.
- `references.manifest_id` identifies the pinned reference set. The optional
  `references.sifts_release` records the SIFTS table's date, PDB release and
  UniProt release when stated in the standard header. It does not establish
  the version of a separately installed Swiss-Prot search database.
- `annotations.swissprot` includes the search limits, ordered threshold
  fields and length ranges, decision counts, native lineage availability and
  optional taxonomy digest. Query coverage is a base minimum. For hits
  at least 40 bits and five identity percentage points above their respective
  minima, coverage may fall five percentage points below that base.
- `annotations.uniprot_assigned`, `uniprot_unassigned` and
  `unassigned_by_reason` distinguish actual IDs from other annotations.
  Each retained chain instance counts once, including copies. Consult
  warnings, skipped outputs and exclusion diagnostics before interpreting
  missing results. Counts apply to the run, including combined outputs.
- Chain nodes store the individual evidence. For selected sequence hits,
  `alignment_identity_percent` is the search tool's percent identity,
  `query_coverage_percent` is the reported query coverage or the aligned
  query span as a percentage, and `search_evalue` is the hit E-value.
  The observed-identity rule uses exact matches divided by the query span.
  The rounded search percentage cannot reconstruct this decision.
  `lineage_check` is unavailable without both resolved lineages.
  `unassigned_reason` and `swissprot_decision` describe missing assignments
  and Swiss-Prot selection. No sequence text or local reference paths are
  needed in the public summary.

## Web UI Settings Model

The recommended webserver model is:

- keep the default submission form simple and do not expose scientific tuning
  unless the user opens advanced settings
- validate advanced settings in the webserver worker
- write validated values into a per-job JSON config
- pass that config with `--config <job>/pdb2net_config.json`

Expose embedded tooltip fields through a validated allowlist. Their usefulness
depends on annotations in the supplied structures or selected store generation;
Core does not prescribe a particular archive or application selector. The
default is UniProt, with Pfam, CATH and SCOP2 available as additional fields.
Other useful advanced settings are
distance/contact thresholds, selected network types and detailed interaction
export.
Do not pass arbitrary user-provided shell strings to PDB2Net. Keep reference
data paths and executable paths server-controlled.

## Notes For Workers

- Run each job in an isolated job directory.
- Do not write uploaded files into the PDB2Net repository.
- Do not require Cytoscape for automated jobs.
- Treat non-zero process exit as a failed job, then inspect
  `outputs/summary.json` or the internal `run_summary.json` when present.
- For exit 0, inspect warnings as well as status; expose excluded inputs instead
  of presenting the analyzed subset as a complete submitted dataset.
- Keep large reference datasets and BLAST databases outside Git.


### Reference-independent input identity inspection

Adapters may call `pdb2net.file_parser.resolve_structure_identity(file_path,
maximum_expanded_bytes=...)` before submitting analysis. It returns a
`StructureIdentity`, warning records and identity claims. Use `identity.key` for
cross-format uniqueness; content claims take precedence over the original
filename, and conflicting content claims raise `InputValidationError`. Preserve
the original filename when presenting a stored upload to this function.

This inspects identity metadata without annotation, contact calculation or
reference access. mmCIF inspection reads the CIF document; callers should bound
input size, memory and runtime, and distinguish a deferred check from successful
inspection. It does not certify usable coordinates or supported chains. Analysis
still performs its own integrity, identity and scientific validation.
