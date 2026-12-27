# PDB2Net

**PDB2Net** automatically extracts **Protein Interaction Networks (PINs)** from **PDB/mmCIF files** and visualizes them as **Cytoscape networks**.  
It uses **Gemmi** for structure parsing, **SciPy cKDTree** for distance-based interaction detection, and **BLAST+** for **UniProt annotation** of unidentified chains.

## Features

- Automatic parsing of PDB (`.pdb`, `.ent`) and mmCIF (`.cif`, `.mmcif`) structures, optionally gzip-compressed
- Content-first structure identity with classic and Extended PDB IDs (`1abc` / `pdb_00001abc`)
- Distance-based chain interaction detection  
- Protein-level and chain-level networks  
- Full UniProt annotation via SIFTS and BLAST+, including embedded SIFTS in enriched NextGen mmCIF
- Configurable UniProt, Pfam, CATH, and SCOP2 segment annotations in existing CX2 tooltips
- Export of chain, protein, and combined networks as CX2, CSV and GraphML
- Machine-readable, configuration-free capability contract for deployment compatibility checks

## Documentation

- [Scientific contact rules](docs/contact-semantics-decision.md) and
  [network projections](docs/network-semantics-decision.md)
- [Architecture](docs/architecture.md) and [development checks](docs/development.md)
- [Reference and search lifecycle](docs/runtime-reference-decisions.md)
- [Backend contract](docs/server_backend_usage.md) and developer [prepared-input API](docs/prepared_structures.md)
- [Validation summary](docs/core-quality-audit.md) and [remaining work](docs/core-quality-plan.md)

## Installation

PDB2Net supports Python 3.11 and 3.12. A base installation is sufficient for
headless CX2 export and does not install Cytoscape integration:

```bash
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install --upgrade pip==26.3.1
python3 -m pip install .
```

From a source checkout, `python3 -m pip install -r requirements.txt` installs
the same base scientific dependencies. Desktop users who want live Cytoscape
integration can install the optional extra instead:

```bash
python3 -m pip install ".[cytoscape]"
```

Live mode also requires Cytoscape 3.10.4 or newer. Headless runs use
`--headless` or `open_in_cytoscape: false` and never import `py4cytoscape`.
For development setup, Ruff, tests, and the environment pre-flight check, see
[`docs/development.md`](docs/development.md).

## Reference data

| File                    | Source                                                                                                         | Purpose                          |
| ----------------------- | -------------------------------------------------------------------------------------------------------------- | -------------------------------- |
| `pdb_seqres.txt`        | [https://www.rcsb.org/downloads/fasta](https://www.rcsb.org/downloads/fasta)                                   | PDB single-FASTA (chains)        |
| `pdb_chain_uniprot.tsv` | [https://www.ebi.ac.uk/pdbe/docs/sifts/quick.html](https://www.ebi.ac.uk/pdbe/docs/sifts/quick.html)           | PDB ⇄ UniProt mapping (SIFTS)    |
| `uniprot_sprot.fasta`   | [https://www.uniprot.org/uniprotkb?query=reviewed:true](https://www.uniprot.org/uniprotkb?query=reviewed:true) | Swiss-Prot for building BLAST DB |


### Setting up BLAST for UniProt matching

#### **Download & Install BLAST+**
1. **Go to the NCBI BLAST+ Download page:**  
   🔗 [NCBI BLAST+ Download](https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/LATEST/)  
2. **Download the correct version for your OS:**
   - **Windows**: Download `ncbi-blast-*-win64.exe`
   - **Linux**: Download `ncbi-blast-*-x64-linux.tar.gz`
   - **MacOS**: Download `ncbi-blast-*-universal-macosx.tar.gz`
3. **Install BLAST+**:
   - **Windows**: Run the `.exe` file and follow the installation wizard.
   - **Linux/MacOS**: Extract the files and move them to `/usr/local/bin`:
     ```bash
     tar -xvzf ncbi-blast-*-x64-linux.tar.gz
     sudo mv ncbi-blast-* /usr/local/bin
     ```

### Create the BLAST database
Now, generate the BLAST database from the downloaded UniProt FASTA file.

1. Open a **terminal** (Linux/Mac) or **PowerShell/Git Bash** (Windows).
2. Run the following command:
   ```bash
   makeblastdb -in C:/blast_db/uniprot_sprot.fasta -dbtype prot -out C:/blast_db/uniprot_db
   ```
   Explanation:
   - `-in` → Input FASTA file.
   - `-dbtype prot` → Specifies a **protein** database.
   - `-out` → Output database name (`uniprot_db`).

3. Expected output:
   ```
   Building a new DB, current time: 03/16/2025 12:45:32
   New DB name:   C:/blast_db/uniprot_db
   Number of sequences: 570,000
   ```
   This confirms that BLAST has successfully created the database.

---

## Configuration

**PDB2Net** loads configuration in layers — later files override earlier ones:

1. `pdb2net/configs/config.base.json` — shared defaults
2. `pdb2net/configs/config.{windows|linux|darwin}.json` — OS defaults
3. `pdb2net/configs/config.local.json` — machine settings *(git-ignored)*
4. `PDB2NET_CONFIG_FILE` — an explicit JSON configuration file
5. individual `PDB2NET_*` environment overrides

> 🗂️ Paths support `~` and `$VARS` expansion.

Each CLI invocation builds a fresh merged configuration snapshot. `--config`
selects the explicit-file layer without changing `PDB2NET_CONFIG_FILE` for a
later invocation. Invalid types in validated configuration sections and invalid
environment values fail before the scientific pipeline starts, with a concise
configuration error. Optional files may be absent. An existing configuration
file must be readable and contain a valid JSON object. Use JSON booleans,
positive integer worker counts or `"auto"`, and whole numbers for byte,
row and graph limits. Environment variables still use their documented
text forms.

### Core keys (by file)

`config.base.json`(defaults):
```json
{
  "networks": {
    "chain_per_pdb": true,
    "combined_chain_network": true,
    "protein_per_pdb": true,
    "combined_protein_network": true
  },
  "network_formats": ["cx2"],
  "network_annotations": {
    "use_embedded_sifts": true,
    "tooltip_fields": ["uniprot"],
    "max_tooltip_segments_per_database": 20
  },
  "distance_thresholds": { "ca_radius": 12.0, "all_atoms_radius": 5.0 },
  "workers": { "parsing": "auto", "blast_threads": "auto" },
  "keep_last_n_networks": null,
  "export_detailed_interactions": false
}
```
### OS examples (adjust to your system):
- `config.windows.json`
```json
{
  "input_folder_path": "%USERPROFILE%/pdb2net/pdb_inputs",
  "pdb_fasta_path": "%USERPROFILE%/pdb2net/reference/pdb_seqres.txt",
  "uniprot_fasta_path": "%USERPROFILE%/pdb2net/reference/uniprot_sprot.fasta",
  "sifts_tsv_path": "%USERPROFILE%/pdb2net/reference/pdb_chain_uniprot.tsv",
  "output_path": "%USERPROFILE%/pdb2net/outputs",
  "cytoscape_path": "C:/Program Files/Cytoscape_v3.10.4/Cytoscape.exe",
  "blast_db_path": "%USERPROFILE%/pdb2net/reference/blast_db",
  "blastp_executable": "blastp",
  "open_in_cytoscape": false
}
```
- `config.linux.json`
```json
{
  "input_folder_path": "$HOME/pdb2net/pdb_inputs",
  "pdb_fasta_path": "$HOME/pdb2net/reference/pdb_seqres.txt",
  "uniprot_fasta_path": "$HOME/pdb2net/reference/uniprot_sprot.fasta",
  "sifts_tsv_path": "$HOME/pdb2net/reference/pdb_chain_uniprot.tsv",
  "output_path": "$HOME/pdb2net/outputs",
  "blast_db_path": "$HOME/pdb2net/reference/blast_db",
  "blastp_executable": "blastp",
  "open_in_cytoscape": false
}
```
- `config.darwin.json` (macOS)
```json 
{
  "input_folder_path": "$HOME/pdb2net/pdb_inputs",
  "pdb_fasta_path": "$HOME/pdb2net/reference/pdb_seqres.txt",
  "uniprot_fasta_path": "$HOME/pdb2net/reference/uniprot_sprot.fasta",
  "sifts_tsv_path": "$HOME/pdb2net/reference/pdb_chain_uniprot.tsv",
  "output_path": "$HOME/pdb2net/outputs",
  "blast_db_path": "$HOME/pdb2net/reference/blast_db",
  "blastp_executable": "blastp",
  "open_in_cytoscape": true,
  "cytoscape_path": "/Applications/Cytoscape.app/Contents/MacOS/Cytoscape"
}
```
## Environment variable overrides
You can override individual settings via ENV:

| ENV var                     | Maps to config key                            |
| --------------------------- | --------------------------------------------- |
| `PDB2NET_INPUT`             | `input_folder_path`                           |
| `PDB2NET_OUTPUT`            | `output_path`                                 |
| `PDB2NET_PDB_FASTA`         | `pdb_fasta_path`                              |
| `PDB2NET_UNIPROT_FASTA`     | `uniprot_fasta_path`                          |
| `PDB2NET_SIFTS_TSV`         | `sifts_tsv_path`                              |
| `PDB2NET_CYTO_PATH`         | `cytoscape_path`                              |
| `PDB2NET_BLAST_DB`          | `blast_db_path`                               |
| `PDB2NET_BLAST_CACHE_PATH`  | `blast_cache_path` (optional SQLite cache)    |
| `PDB2NET_BLASTP`            | `blastp_executable`                           |
| `PDB2NET_OPEN_IN_CYTOSCAPE` | `open_in_cytoscape` (`true/false/1/0/yes/no`) |
| `PDB2NET_EXPORT_DETAILED_INTERACTIONS` | `export_detailed_interactions` (`true/false/1/0/yes/no`) |
| `PDB2NET_WORKERS_PARSING`   | `workers.parsing` (`auto` or int)             |
| `PDB2NET_WORKERS_BLAST`     | `workers.blast_threads` (`auto` or int)       |
| `PDB2NET_MAX_INPUT_FILES`   | `resource_limits.max_input_files`             |
| `PDB2NET_MAX_TOTAL_INPUT_BYTES` | `resource_limits.max_total_input_bytes`   |
| `PDB2NET_MAX_SINGLE_INPUT_BYTES` | `resource_limits.max_single_input_bytes` |
| `PDB2NET_MAX_TOTAL_INPUT_EXPANDED_BYTES` | `resource_limits.max_total_input_expanded_bytes` |
| `PDB2NET_MAX_SINGLE_INPUT_EXPANDED_BYTES` | `resource_limits.max_single_input_expanded_bytes` |
| `PDB2NET_MAX_DETAILED_INTERACTION_ROWS` | `resource_limits.max_detailed_interaction_rows` |
| `PDB2NET_MAX_DETAILED_INTERACTION_BYTES` | `resource_limits.max_detailed_interaction_bytes` |
| `PDB2NET_MIN_OUTPUT_FREE_BYTES` | `resource_limits.min_output_free_bytes` |
| `PDB2NET_USE_EMBEDDED_SIFTS` | `network_annotations.use_embedded_sifts` |
| `PDB2NET_ANNOTATION_TOOLTIP_FIELDS` | comma-separated `network_annotations.tooltip_fields` |
| `PDB2NET_MAX_TOOLTIP_SEGMENTS_PER_DATABASE` | `network_annotations.max_tooltip_segments_per_database` |
| `PDB2NET_MAX_PROCESSING_BATCH_BYTES` | `resource_limits.max_processing_batch_bytes` |
| `PDB2NET_COMBINED_MAX_NODES` | `combined_graph_limits.max_nodes`            |
| `PDB2NET_COMBINED_MAX_EDGES` | `combined_graph_limits.max_edges`            |
| `PDB2NET_REFERENCE_MANIFEST_ID` | `reference_manifest_id`                   |
| `PDB2NET_CA_RADIUS`         | `distance_thresholds.ca_radius`               |
| `PDB2NET_ALL_ATOMS_RADIUS`  | `distance_thresholds.all_atoms_radius`        |
| `PDB2NET_PP_MIN_CA_NEIGHBORS` | `interaction_filters.protein_protein_min_ca_neighbors` |
| `PDB2NET_PP_MIN_ALL_ATOM_CONTACTS` | `interaction_filters.protein_protein_min_all_atom_contacts` |
| `PDB2NET_PNA_MIN_ALL_ATOM_CONTACTS` | `interaction_filters.protein_nucleic_acid_min_all_atom_contacts` |
| `PDB2NET_NA_MIN_ALL_ATOM_CONTACTS` | `interaction_filters.nucleic_acid_min_all_atom_contacts` |
| `PDB2NET_STRUCTURE_MODEL_POLICY` | `structure_model_policy` (`auto`, `first`, `all` or a position such as `"17"`) |
| `PDB2NET_STRUCTURE_ASSEMBLY_POLICY` | `structure_assembly_policy` (`auto`, `asymmetric_unit`, `all` or a deposited ID) |

## Examples:

**Windows PowerShell:**
```
setx PDB2NET_INPUT "E:\PDB_Files\Dataset"
setx PDB2NET_OUTPUT "E:\Networks"
setx PDB2NET_OPEN_IN_CYTOSCAPE "true"
```
**Linux/macOS:**
```
export PDB2NET_INPUT=~/pdb2net/pdb_inputs
export PDB2NET_OUTPUT=~/pdb2net/outputs
export PDB2NET_OPEN_IN_CYTOSCAPE=false
```

For server or read-only reference-data deployments, set `blast_cache_path` (or
`PDB2NET_BLAST_CACHE_PATH`) to a writable SQLite file outside the BLAST database
directory. If unset, PDB2Net keeps the previous default next to `blast_db_path`.

For automated jobs, keep `open_in_cytoscape: false` and use
`structure_model_policy: "auto"` for automatic NMR selection. To disable the
persistent BLAST cache, set `PDB2NET_BLAST_CACHE=0` before starting Core.

For model selection `"all"`, disable both protein-network outputs. They require a single model.

```json
{
  "structure_model_policy": "all",
  "networks": {
    "chain_per_pdb": true,
    "combined_chain_network": true,
    "protein_per_pdb": false,
    "combined_protein_network": false
  }
}
```

Detailed CSVs use model-qualified chain IDs such as `1ABC:model2:A` for
`"all"` or a numbered model position. With `"auto"` and `"first"`, the
chain columns use the selected chain labels. Additional assembly copies
receive distinct labels such as `A.2`.

### Swiss-Prot chain annotation

Unresolved chains use BLASTP with `lineage_resolve`. Set `taxonomy_path` or
`PDB2NET_TAXONOMY` to a [versioned NCBI lineage snapshot](docs/runtime-reference-decisions.md)
to check native source compatibility. For equally ranked partial matches,
exactly one top candidate must have a compatible origin and every tied rival
must have a known incompatible origin. Otherwise the chain stays unassigned.
Partial hits still require 95% observed query identity. A chain
without an accepted match keeps its contacts in the chain network and has no
UniProt ID for the protein projection.

## Run the Tool

The local CLI accepts `.pdb`, `.ent`, `.cif`, and `.mmcif` files, each with
an optional `.gz` suffix. Extensions are case-insensitive. Web and MCP uploads
use the six [server-facing formats](docs/server_backend_usage.md#capability-and-compatibility-probe)
and exclude `.ent` and `.ent.gz`.

Once all dependencies and reference files are configured, run PDB2Net headlessly
with explicit input and output folders.

```bash
python3 -m pdb2net run \
  --input-dir /path/to/input_structures \
  --output-dir /path/to/pdb2net_outputs \
  --headless
```

If the package is installed, the console command is also available:

```bash
pdb2net run \
  --input-dir /path/to/input_structures \
  --output-dir /path/to/pdb2net_outputs \
  --headless
```

The legacy config-driven entry point remains available:

```bash
python3 -m pdb2net.main
```

The legacy batch runner continues with later batches after a child failure or
timeout. It exits with status 1 for failed/timed-out batches or files skipped by
its size/stat checks. Known content exclusions inside an otherwise successful
child run are reported in that run's summaries and do not change its exit code.
Interrupting the runner stops its current batch before returning control.
Inspect `INPUT_FILE_SKIPPED` warnings when the full submitted dataset is required.

- Output goes to a **timestamped** subfolder in `output_path`, e.g.:
  `/…/Networks/2025-10-20_18-32-45/`. If that name is already reserved,
  PDB2Net creates a distinct suffixed directory such as
  `2025-10-20_18-32-45_2/`.

For backend-style jobs, add `--web-output-dir` to collect stable user-facing
outputs. This requires a nonempty `reference_manifest_id`. Replace the
example value with the ID of your [reference generation](docs/runtime-reference-decisions.md).

```bash
PDB2NET_REFERENCE_MANIFEST_ID=example-refs-v1-blastp-2.16.0 \
python3 -m pdb2net run \
  --input-dir /path/to/job/inputs \
  --output-dir /path/to/job/work \
  --web-output-dir /path/to/job/outputs \
  --headless
```

The `--web-output-dir` path must either not exist or be an empty regular
directory. Choose separate roots for internal and web outputs. Neither may
contain the other. PDB2Net reserves the public destination before processing.
If publication is interrupted, check the run status before using any output.

See [`docs/server_backend_usage.md`](docs/server_backend_usage.md) for the
worker-facing output contract.

Uploaded/local enriched NextGen mmCIF files are ordinary supported inputs; no
separate mode is required. When `network_annotations.use_embedded_sifts` is
enabled, PDB2Net reads embedded SIFTS segments directly from the same mmCIF
document. `tooltip_fields` controls which of `uniprot`, `pfam`, `cath`, and
`scop2` are added to existing network-node tooltips. UniProt is enabled by
default; the other categories are opt-in. Ambiguous embedded UniProt mappings
remain explicitly unassigned instead of being guessed.

mmCIF field names are case-insensitive. Chain and operator IDs retain their
case. An embedded segment needs its required identifiers, an unambiguous
author chain and a consistent entity. Missing or contradictory evidence
produces an `INVALID_EMBEDDED_SIFTS_SEGMENT` warning and cannot supply a
direct assignment. `PARTIAL_SIFTS_MAPPING` flags a known gap in a selected
mapping. Protein edges count contacts across whole chains. Some or all
contacts may fall outside the mapped segment.

Valid structure files may have arbitrary filenames: an identifier in the file
content takes precedence. Renaming a file does not require editing its internal
IDs. Conflicting IDs inside the document are rejected, as are duplicate
structure identities supplied in the same run. Short and extended PDB IDs
are compared in canonical form. The data block, entry and structure IDs
and the PDB row of `_database_2` must agree. Superseded IDs and references
to other databases are separate.

Single-chain AlphaFold DB structures are also supported as raw PDB/mmCIF input.
An AlphaFold-style filename or retained internal AlphaFold identity can provide
the UniProt accession directly. After renaming, mmCIF may retain that identity;
a PDB file without it may need BLAST fallback. Normal reference-data requirements
still apply. The [default real-file tests](docs/development.md#frozen-real-file-integration-tests)
exercise these cases alongside complete NextGen files.

For a standard name such as `AF-P69905-F1-model_v6.pdb` or its mmCIF
equivalent, the same versioned identifier is shown in both formats. The
summary separates the entry ID from the version indicated by the filename.
Different releases and fragments retain distinct identities. Each entry
and release can appear once per run. A single supported chain has no
inter-chain contacts, even if its protein assignment is well established.

Direct AlphaFold assignment respects the resolved content identity, existing
SIFTS assignments and explicit mapping ambiguity. A conflicting AlphaFold-style
filename cannot reclassify a nucleic-acid chain or replace another content
identity. A partial filename match, conflicting UniProt DBREF segments
or inconsistent ModelCIF target identifiers prevent a direct assignment.
A warning records the conflict. DBREF alone cannot assign an ID.
Unresolved eligible protein chains continue through sequence-search fallback.

Fallback sequence extraction and residue-based molecule typing use observed
polymer residues, using the roles already assigned by Gemmi. Waters and
non-polymer ligands are excluded from these annotation steps, even when they
share an author chain ID. Modified polymer residues such as MSE remain included
and normalized; unknown polymer residues remain `X` and still count against the
existing sequence-quality limit. This does not reconstruct missing residues.
Supported polymer chains are retained even when every residue is modified.
If residue names cannot determine a molecule type, consistent supported polymer
types provide a fallback; existing determinate name-based types and reference
annotations keep their precedence. Conflicting or incomplete polymer types do
not resolve an otherwise unknown type. Queries rejected by the X-fraction limit
do not require BLAST executables or databases merely to complete a raw run.

Displayed `aa_len` and `nt_len` count observed polymer positions, including
modified and unknown residues. The search sequence also uses one letter per
observed position. Multiple identities at a site are compared after
normalization. MET and MSE give one `M`, while SER and PRO give one `X`
and an `AMBIGUOUS_POLYMER_POSITIONS` warning in the summary.
For example, [1CBN](https://www.rcsb.org/structure/1CBN) has 46 positions
with alternatives at 22 and 25. Its search sequence has 46 letters, including
two `X` characters. These count toward the existing sequence-quality limit.

The [position rules](docs/contact-semantics-decision.md#observed-polymer-positions)
preserve insertion codes, omit unobserved gaps and keep every eligible atom
alternative for contacts. Lengths are independent of contact occupancy.
Name-only inputs retain their previous counting rules.

Contact calculations use only heavy atoms of protein/DNA/RNA polymer residues,
including the actual atoms of modified residues. Water, separate glycans, lipids,
cofactors, ions and other ligands do not contribute. Explicit occupancy zero is
excluded; positive or missing occupancy is retained without weighting or warnings.
Finite negative positions are omitted with `NEGATIVE_OCCUPANCY_ATOMS_SKIPPED` when
they account for at most 2% of otherwise eligible nonzero/unknown contact-atom
positions in each selected model. Larger fractions and nonfinite/nonnumeric
occupancy remain file-content errors. See the [contact rules](docs/contact-semantics-decision.md).
All eligible alternative positions are considered, but each logical atom-site
pair counts only once. Detailed CSVs contain one row per such pair with the
minimum distance (rounded only for display). An insertion code distinguishes
residue sites; an altloc label or alternative residue name does not multiply a
site. These are possible geometric contacts, not binding probabilities or proof
that all contacts coexist in one conformation.

For mmCIF and NextGen files, the chemical name `_atom_site.label_atom_id`
determines which atoms count as Cα. CSVs retain the author's atom names.
If a chemical name is missing, PDB2Net uses the available author name and
reports `MMCIF_ATOM_LABEL_FALLBACK` once for that file. Classic PDB files
use their single atom name.

The existing cutoffs remain: protein pairs need at least ten Cα site pairs at
≤12 Å and one heavy-atom site pair at ≤5 Å; pairs involving DNA/RNA need at least
one heavy-atom site pair at ≤5 Å. The default uses the unique declared NMR
representative when available and otherwise the first model.
`structure_model_policy: "all"` keeps models separate without cross-model
contacts or merging. No AlphaFold confidence filter is applied.

A supported chain without eligible heavy contact atoms is omitted with
`CHAIN_WITHOUT_CONTACT_ATOMS` in the run reports. A chain with atoms and zero
contacts remains valid. Invalid contact occupancy or ambiguous atom identity
is a file-content error; missing occupancy alone is not an error.

Every eligible atom in a selected model needs finite X, Y and Z coordinates.
Zero and negative coordinates are valid. A blank field or a partial number
such as `4.000a` can otherwise create a spurious contact. PDB2Net skips the
affected file with cause `INVALID_ATOM_COORDINATES` and continues with usable
inputs. See the [coordinate checks](docs/contact-semantics-decision.md#coordinate-validity).

Raw-file runs continue past known file-content failures (including structures
with no supported chains). Each omitted file is reported as `INPUT_FILE_SKIPPED`
with its filename, cause and correction advice in the run summaries. The CLI
prints exclusions explicitly. Successful output metadata lists only analyzed
files; `resources.input.files` retains the original input count. A successful
run with exclusions exits with code 0, so automation must also inspect warnings
when it requires the entire submitted dataset. Combined networks contain only
the analyzed subset. If no input is usable, the run fails and retains all file
diagnostics without publishing results. Integrity, storage and tool failures
still abort the run. When web output includes networks, an optional contact CSV
that exceeds its row or byte budget can be omitted with a warning.
See [web output limits](docs/server_backend_usage.md).

An empty or whitespace-only chain identifier in a selected model produces
`MISSING_CHAIN_ID` and excludes the whole file, even if it also contains named
chains. Correct the chain identifiers or export the structure again; Core does
not invent names. With `structure_model_policy: "first"`, later models do not
participate in this check; with `"all"`, every selected model does. Structure
preparation rejects the same invalid identities.

### Sequence-search timeout and cancellation

`sequence_search_timeout_seconds` defaults to `null` (no additional Core limit).
Set positive whole seconds in the existing config layers or through
`PDB2NET_SEQUENCE_SEARCH_TIMEOUT_SECONDS`; the ENV value `null` disables it,
and an unset/empty ENV variable does not override config. Zero, negative values,
Booleans and fractional seconds are invalid. The limit applies to each BLASTP
process, including a separate budget for a BLAST format-compatibility
retry. It is not a total-job limit and does not cover the separate makeblastdb
helper. Time to stop/reap a process is additional; OS-level process creation
cannot always be interrupted.

On timeout, pending search chunks do not start and active direct search processes
are stopped, given a shared grace period of at most five seconds, then killed
if necessary and reaped before query files are removed. Search processes remain
in the caller's process group. Arbitrary wrappers that detach their own process
trees are outside this guarantee. A timeout fails the run without creating a
negative search result. Scientific cache/store
profiles are unchanged by this runtime setting.

Ctrl+C during sequence searching triggers the same cleanup. The library then
propagates `KeyboardInterrupt`; the `run` CLI command returns 130.
Folder-based raw runs retain a failed summary with `RUN_INTERRUPTED` when the
reporting path is available. No success result is published. With `null`, a
standalone search can still run indefinitely unless interrupted; the existing
Web job time limit remains a separate outer bound.

### Reference generations and process lifetime

Use one unchanged, matching set of SIFTS, PDB FASTA, UniProt FASTA and search
databases for the lifetime of a Core process. Prepare updates in a new directory,
assign a new `reference_manifest_id`, and start a new Core process with those
paths. Keep the previous generation available until its running jobs finish.
For Python-library or notebook use, restart the process/kernel when changing
reference generations: `activate_config()` does not reload cached reference
tables. In-place replacement during a running process is unsupported and is
not detected by repeated file scans.

The caches serve different purposes: parsed reference lookups live in RAM;
sequence-search results use a database/policy-specific cache; prepared structural
facts depend on source contents and geometry rules, independently of references. The Web workflow already starts
a new Core process per job and mounts references read-only. No automatic cache
invalidation, reference-file hashing per job or change in memory usage is implied.

### What the four network outputs mean

| Output | Nodes and connections |
| --- | --- |
| Chain per structure | One node per retained chain, with its measured geometric contacts. Keeps contacts between copies of the same protein and contacts of typed protein chains without a UniProt assignment. |
| Protein per structure | Merges chains with the same UniProt ID and sums contacts between different IDs. Includes DNA/RNA chains contacting assigned proteins. Omits contacts within one UniProt group, proteins without an assigned ID, and nucleic-acid-only edges. |
| Combined chain | Keeps separate structure/chain identities and their contacts. Connects components across files through shared UniProt IDs using red dotted `identity` edges. Unlinked structures remain available in per-structure outputs. |
| Combined protein | Summarizes those linked components into UniProt protein nodes, summing contacts between different IDs across the included chains/structures. Contains no DNA/RNA nodes or self-loops. |

For example, if two chains assigned to protein P contact Q with 5 and 7 atom
pairs, the protein edge P–Q has weight 12. A contact between those two P chains
remains visible in the chain network. Summed weights are contact totals; they
do not reconstruct individual chain contributions or measure binding affinity.
The chain network is the detailed view for contacts between copies of the same
protein and for chains without a UniProt assignment. A molecule typed as
`Unknown` is retained as a chain node but is not assigned contact edges.

Cross-file `identity` edges have `all_atoms_count: 0`: they represent a shared
UniProt assignment and carry no geometric contact weight. Their red dotted
style and technical layout attraction are independent of this value. When
analyzing contact topology, filter by `interaction` to exclude identity links;
a zero weight alone does not exclude them from unweighted graph statistics.

### Checking an assignment

The chain network retains the evidence for each assignment. Inspect
`annotation_source`, `matched_id` and `annotation_confidence`. For a selected
sequence hit, alignment identity and query coverage are percentages. BLASTP
also records whether both organism lineages were available and compatible.
An unassigned chain carries a reason, including ambiguous SIFTS mappings
and nucleic acids. One structural contact alone cannot demonstrate that two
molecules interact in their biological setting.

The [run summary](docs/server_backend_usage.md#reproducing-an-analysis)
combines input checksums, coordinate selections, search settings, reference
identity, assignment counts, warnings and exclusions.

### Choosing coordinates

The default `structure_assembly_policy: "auto"` uses biological assembly 1 or
the first listed assembly if ID 1 is absent. NMR entries, recognized assembly
downloads and inputs without assembly definitions use supplied coordinates.
Choose `"asymmetric_unit"` to reproduce the earlier behavior on original files.
An expanded file cannot recover chains omitted from its source.

Model selection is independent. The default `structure_model_policy: "auto"`
uses the single declared representative of an NMR ensemble when the model
number matches exactly one model. Otherwise it uses the first model. A PDB
REMARK 210 and the corresponding mmCIF field (including enriched NextGen
mmCIF) have the same meaning. The summary records positions in file order
and the original model numbers. With numbers 7 and 42, select `"2"` for 42.

For example, to analyze the second assembly and the first model, set these keys
in your JSON configuration.

```json
{
  "structure_assembly_policy": "2",
  "structure_model_policy": "first"
}
```

Use a case-sensitive assembly ID or `"all"` for separate outputs per assembly.
Disable combined outputs for all assemblies. The CLI disables inherited base
defaults for this choice. Explicit combined selections are rejected.
For one model, use a quoted position such as `"17"` in file order. Each setting
applies to every selected input. Missing explicit selections fail with a
diagnostic. See [coordinate selection](docs/network-semantics-decision.md)
for copies, NMR ensembles, limits and result metadata.

With `structure_model_policy: "all"`, per-structure chain networks are exported
separately for each model; no geometric contacts cross model boundaries.
Combined chain views preserve model-qualified chain IDs and may link them
across files by UniProt identity. Both protein outputs are rejected for `all`.
Model indices in outputs are sequential positions, not necessarily the source
file's original MODEL serial numbers. There is no merging of model contact counts.

### Integration with external applications

Local users analyze structure files with `pdb2net run` and keep the results in
their output directory. No structure-store setup or maintenance is required.
External applications can use the [prepared-input Python API](docs/prepared_structures.md)
to retain structure measurements while applying current annotation references
for each request. Persistence and scheduled updates belong to those applications.

## **User input**  
Valid PDB/mmCIF files found in `input_folder_path`

## Outputs

Set `network_formats` in your configuration file to choose one or more formats
for every enabled network. Omit it to keep the default `["cx2"]`. For example,
to write all three formats and a separate table of atom contacts per structure,
include these settings in your JSON file.

```json
{
  "network_formats": ["cx2", "csv", "graphml"],
  "export_detailed_interactions": true
}
```

Use `["csv", "graphml"]` to skip CX2 in a standalone run. The two network
tables share numeric node IDs with CX2. Join `source` and `target` to `id`.
An isolated node still has its own row. GraphML preserves the original strings,
typed attributes and layout coordinates, with IDs such as `n0` and `e0`.
Both keep the interaction type and `all_atoms_count`, including zero-weight
identity links. Atom-contact export is independent of the network formats.

| File/Folder                 | Description                                                                    |
| --------------------------- | ------------------------------------------------------------------------------ |
| `runtime_analysis.txt`      | Timing summary (parsing, classification, BLAST, interaction, exports)          |
| `manifest.json` / `run_summary.json` | Machine-readable run status, inputs, generated files, counts, config snapshot, contract/package versions, warnings, and errors |
| `outputs/summary.json`      | Stable web-output summary with copied outputs, counts, status, config snapshot, warnings, and errors when `--web-output-dir` is used |
| `*.cx2`                     | Cytoscape networks (Chain/Protein/Combined), portable CX2                      |
| `*.graphml` | Undirected network with node and edge attributes |
| `*_nodes.csv`, `*_edges.csv` | A pair of UTF-8 tables per network |
| `*_detailed_interactions.csv` | Per-atom residue/atom distance pairs (if `export_detailed_interactions: true`) |
| `error_in_batch_log/`                     | Batch/runtime logs                                                             |

### Reading CSV files

Import the original UTF-8 CSV in Excel or LibreOffice with a comma delimiter,
double quotes as text delimiters and **Text** as the type for identifier
columns. Keep the original file for automated use. Saving a spreadsheet as CSV
again can change identifiers or remove the leading apostrophe.

Network and contact tables prefix text with one apostrophe when it begins
with an apostrophe, tab, carriage return or line feed. The same rule applies
when the first character after any Unicode whitespace or byte order marks is
`=`, `+`, `-`, `@` or one of their fullwidth forms `＝`, `＋`, `－`, `＠`.
Thus `+A` becomes `'+A` and `'+A` becomes `''+A`.
Numeric distances, counts and coordinates stay numeric. CX2 and GraphML
retain the original text.

For automated import, parse the CSV first, including quoted line breaks.
Remove exactly one leading apostrophe if present in each text field
(`value.removeprefix("'")` in Python). This also recovers negative residue
labels such as `-1:U` from `'-1:U`.

The eleven contact columns are unchanged. In `Residue_A` and `Residue_B`,
`12:U` identifies residue 12 and `1[2]:U` identifies residue 1 with insertion
code `2`. A single ASCII letter attaches directly, as in `12A:GLY`. All other
nonempty codes go in square brackets. Inside the brackets only, a backslash
escapes each literal `\`, `[` or `]`. Read the colon after the number and
optional code as the start of the residue name. Re-export older ambiguous
tables from the structures or saved contacts to recover these distinctions.

## Network types

See [the four network outputs](#what-the-four-network-outputs-mean) for
per-structure graphs, protein aggregation and the shared identities
required for combined networks.

## Cytoscape Behavior (important)

**Headless / Server** (`open_in_cytoscape: false`)  
PDB2Net writes the configured network files. CX2 includes deterministic
positions and visual mappings.

**Desktop** (`open_in_cytoscape: true`)  
PDB2Net also creates networks in **Cytoscape** via *py4cytoscape*.
By default, `keep_last_n_networks` is `null` and every network stays open.
A positive integer keeps the most recent N networks created by the current
analysis open. Networks from earlier runs and other applications stay open.
For large collections, use `--headless` to write files without opening any views.

## Citation

Use the software citation in [`CITATION.cff`](CITATION.cff). Publication details
can be updated there when a corresponding manuscript or archived release is
available.

## Authors
- Gregor Habitzreither
- Hadeer Elhabashy

## Contact
If you have any questions or inquiries, please feel free to contact Hadeer Elhabashy at (Elhabashylab [@] gmail.com))

## License
- The **PDB2NET code** in this repository is licensed under the [MIT License](./LICENSE).
