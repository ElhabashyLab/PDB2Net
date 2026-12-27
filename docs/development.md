# Development Setup

This project can be edited without the full reference datasets, but meaningful runtime checks need local Python dependencies and, for the full annotation pipeline, BLAST reference data.

## Local Python Environment

Create a virtual environment and install the package in editable mode:

```bash
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install --upgrade pip==26.3.1 setuptools wheel
python3 -m pip install -e ".[dev]"
```

After the venv exists, run development commands through the venv interpreter
unless you have explicitly activated it:

```bash
.venv/bin/python -m pytest
.venv/bin/ruff check pdb2net tests scripts
.venv/bin/python scripts/check_environment.py
```

This matters because the system `python3` may point to a different Python
version without development dependencies. For example, a shell can have
`python3` from Conda while this project uses `.venv/bin/python` with Python
3.11 or 3.12 and `pytest` installed.

If editable install is not needed, installing the pinned runtime dependencies is enough:

```bash
python3 -m pip install -r requirements.txt
```

If editable install needs to be refreshed in an offline or sandboxed
environment, avoid build isolation so pip uses the build tooling already
installed in the venv:

```bash
.venv/bin/python -m pip install --no-build-isolation --no-deps -e .
```

## Small real fixture in the default suite

The normal suite runs the checked-in, provenance-documented 8ALY NextGen excerpt
through the real headless CLI and coordinate-free prepared analysis. It
asserts known author-chain mapping, UniProt/Pfam segment ranges and CX2 contents.
Tiny synthetic FASTA/TSV lookups are created under pytest's temporary directory;
this test needs neither an external dataset nor a BLAST database or Cytoscape.
It runs in the existing Python 3.11/3.12 CI jobs. The excerpt has two coordinate
residues, so it complements rather than replaces the full-structure suite below.

## Large structure regressions

`tests/test_large_structures.py` forces the large-file path on small fixtures.
It compares metadata, ordered contact rows and complete raw-job outputs with
the ordinary path. It covers quoted chain identifiers, multiple models, Gzip
integrity, alternative positions, chain-pair budgets and transport of copies.
Coordinate regressions cover all three axes and missing mmCIF columns in both
parsers. `tests/test_atom_metadata.py` checks PDB fixed fields, numeric
prefixes, zero and negative coordinates, excluded atoms and model selection.
`tests/test_input_exclusions.py` verifies that the CLI reports the affected
file and retains the good subset or fails if all inputs are unusable.

`tests/test_streamed_assemblies.py` lowers the expansion threshold on small
fixtures. It compares ordinary and on-demand processing for ordered contacts,
source evidence, facts and raw/prepared exports. It also checks cutoff
boundaries, shared subsets, independent copies, cache eviction and rejection
before the first pair is measured when the spatial budget is exceeded.

No large file download is required. Check larger inputs in disposable
directories with headless output. Compare the same sources and settings,
including every serialized candidate row and the profile ID. Report peak
memory for the whole process tree separately from individual process RSS.

## Frozen real-file integration tests

The annotation regressions also generate a 200,001-row polymer mapping table
around two synthetic coordinate residues, both with and without embedded SIFTS.
They verify successful preparation and known chain/annotation results without
large coordinate downloads. Small boundary cases separately enforce real SIFTS
segment limits and structural mapping limits, and preserve quoted/missing CIF
token interpretation. Existing enriched real-fixture tests cover mapping
precedence, ambiguity and atom-site fallback.

The default suite now includes the real-file checks using the 23 full structures
and three frozen mini-reference files in `tests/fixtures/core_reference/`:

```bash
.venv/bin/python -m pytest -q -ra
```

To compare with an existing frozen confirmation benchmark, run
`.venv/bin/python -m scripts.verify_lineage /path/to/benchmark`. It reads the
stage 3 taxonomy and stage 4 cohort, checks the dataset and raw-hit hashes,
and compares all decisions in both source scenarios, including abstentions.
Use the expected results for the policy under test. By default the checker
reads `stage4/results/confirmation/`. If those tables describe an older
policy, pass `--expected-dir /path/to/independent-expectations` with the
separately frozen `decisions_all.tsv` and `precision.tsv` for the same cohort.
The query data, search results and taxonomy still come from the benchmark.
Each query needs exactly one decision per scenario. The precision table
must contain exactly one score for each of `natural` and `source_missing`
for the selected variant. Missing, extra and duplicate rows fail the replay.
It uses the frozen scoring labels only after selection. This is a replay of
existing evidence. It does not launch BLASTP, download data or change the benchmark.

CI also installs the built wheel and its runtime dependencies into a separate
environment without the Cytoscape extra. From outside the checkout,
`scripts/check_installed_pipeline.py` exercises the installed console command
through `run` and the public prepared-input Python API using frozen 4HHB/1BNA inputs.
Both paths are checked against fixed chain identities, annotations, polymer
lengths, contact counts and protein aggregation. Raw CSV row counts are also
checked. Coordinate sources are removed before prepared analysis; immutable
facts and byte-equal CSVs are checked while annotation still uses the references.

To repeat with an already installed wheel (use a new work directory):

```bash
cd /tmp
/path/to/package-venv/bin/python -I /path/to/PDB2Net/scripts/check_installed_pipeline.py \
  --fixtures /path/to/PDB2Net/tests/fixtures/core_reference \
  --work-dir /tmp/pdb2net-installed-pipeline
```

The checker rejects source-tree imports and environments containing
`py4cytoscape`. This check needs no BLAST database or reference download.

Run the marked integration cases with
`.venv/bin/python -m pytest -m integration -q -ra`. They include tests outside
`tests/integration/`. For a smaller selection, use `-m "not integration"`.
Some of these tests still read frozen real structures. Full search checks
require local `blastp` and `makeblastdb`. Missing tools fail those checks. CI installs both
under Python 3.11 and 3.12.

The [fixture README](../tests/fixtures/core_reference/README.md) lists every
file, its purpose, reference selection and scientific expectations. The dataset
contains the previous 19 reviewed inputs plus pure DNA (1BNA), modified RNA
(1EHZ), phosphorylated protein (2ERK), and ambiguous SIFTS mapping (1AO7).
These are about 26 MB of structures and 42 KB of reference text. No external
Datensatz22 directory, production references or runtime downloads are needed.
Input hashes are checked against `provenance.json`; Git preserves payload bytes
across checkouts. Older unverified source dates are explicitly identified.

`config.json` in that fixture directory freezes scientific settings. Test CLI
processes isolate local configuration and PDB2NET environment overrides. Tests
build a small BLAST database once per session, recording reference hashes and
tool versions. Databases, caches, configurations, stores and outputs remain in
pytest's temporary directory. Use `--junitxml /path/to/results.xml` to retain a
summary; CLI cases also retain command, stdout and stderr logs.

Existing external path options remain available for identical copies of this
same pinned dataset, including all four new files and the updated mini-references:

```bash
.venv/bin/python -m pytest tests/integration --run-integration \
  --integration-data /path/to/frozen/structures \
  --integration-references /path/to/frozen/references -q -ra
```

Both paths and `--run-integration` are required when overriding locations.
`--run-integration` alone selects the same built-in default data. Missing files
and mismatching hashes fail; these options do not accept arbitrary new reference
snapshots under old scientific expectations.

The existing real suite checks parsing, annotation, all four network views,
CSV, model separation, batching and raw/read-only-store output. It rejects
duplicate contacts for the same chain pair within a model. Export tests check
the eleven contact columns, one complete row with both UniProt IDs and the
CX2 success status against expectations independent of the exporters. Fixed structure
and network expectations are independently derived from source records and
blocked Euclidean calculations in `tests/reference_oracle.py`, without Core's
atom selectors or KD-trees. Reproduce candidates outside the accepted directory:

```bash
.venv/bin/python tests/reference_oracle.py --output-dir /tmp/pdb2net-reference-candidates
```

Review differences before changing accepted expectations. Raw/prepared agreement
alone is not independent scientific validation. Tests also check all 652 atom
pairs in the small 1BNA CSV, a real competing BLAST hit, and a controlled miss.
The F06/F07 length regressions run normally: 1EHZ has 76 nt, both 170D chains
have 12 nt, and 6M17 chains A/C have 605 aa. A dedicated raw/prepared
case verifies these lengths in compact facts and coordinate-free output as well.
`tests/test_polymer_lengths.py` checks raw/compact export consistency, modified
and unknown polymers, excluded nonpolymers and legacy name-only calls. Length
counting does not apply atom-occupancy or contact filters.

`tests/test_polymer_annotation.py` checks alternative identities in PDB and
mmCIF, reordered mmCIF rows, missing positions, insertion codes, conflicting
numbering and repeated copies of a partial polymer. The expected query merges
MSE and MET, uses one `X` per conflicting site and retains all contact atoms.

The independent pairwise distance oracle runs in the normal test suite without
external fixtures. It checks inclusive cutoffs, atom ordering, translation, and
rotation. A small overlapping-model fixture also verifies that geometrically
close atoms from alternative models never form cross-model contacts.

The normal suite also checks polymer-only sequence/type annotation with small,
independently written PDB/mmCIF fixtures containing waters, ligands, MSE and an
unknown polymer residue. Atom retention and the existing X-fraction filter are
checked separately. The frozen real-file suite forces actual BLAST fallback
for hydrated 1A8O in both formats by removing its direct SIFTS/FASTA lookup from
temporary test references. It requires the known 70-position sequence and
P12497 assignment while retaining all 644 raw heavy atoms; Q01 contact selection
uses only eligible polymer positions from those raw records.

Q01 regressions cover missing versus zero occupancy in PDB/mmCIF, stable
metadata identity, modified polymer atoms, excluded nonpolymers, all-alternative
site unions, insertion codes and residue alternatives, minimum-distance CSV
witnesses, inclusive thresholds, the Cα minimum and row-budget prechecks.
`tests/test_contact_atoms.py` contains the small contact oracles;
`tests/test_atom_metadata.py` checks occupancy and both directions of a
chemical and author atom-name disagreement. A modified copy of 1TUP must
retain 239 and 132 Cα pairs for A–B and B–C, all nine chain edges and 2,041
CSV rows. Raw and prepared paths retain the author labels and the same
missing-label warning. The large-file tests cover separate models, fragments
and a renamed NextGen excerpt.
Prepared-input tests retain independent alternative-position, insertion and
occupancy witnesses through serialization and CSV. Geometry profiles reject
incompatible facts while remaining independent of annotation references.
Boundary regressions include translated and rotated decimal 3–4–5 pairs,
12 Å pairs, just-inside/outside positions, composed operators, cancellation
of large offsets, artificial KD-tree search bounds, alternatives and row-budget
checks on repeated copies. The protein regression keeps the tenth Cα pair,
the network edge and the same CSV after a shared translation.
Prepared tests retain the corrected boundary contact
through serialization and reject earlier contact/sequence profiles. Rare-residue
tests verify SEC/PYL identity in parsed CIF and source-free prepared PDB facts.
Multi-HSP tests permute rows and check the direction of the E-value preference.
The search-cache test verifies rejection of earlier-policy hits and misses.
Combined-protein CX2 tests exclude an isolated same-accession chain's name and
annotation evidence from component metadata while preserving per-structure data.
`tests/test_documentation_examples.py` runs all three self-checking scripts in
separate processes. The nine paired-format [contact examples](examples/q01_contact_examples.py)
compare the implemented union rule with hand-counted alternatives. The
[network examples](examples/q02_network_examples.py) check the transformations
of a synthetic dimer in PDB and mmCIF and explicitly select the supplied
single chain. The [reference probe](examples/reference_generation_probe.py)
compares cached mappings with a fresh process using tiny temporary references.

Q02 tests exercise real validated CX2 for all four network views, with manually
specified aggregation inputs: same/different/missing UniProt IDs, DNA/RNA,
summed weights, linked components and identity links with zero contact count.
They preserve the independent tests of geometry and annotation rather than
substituting for them. Layout regression compares identity links against the
historical raw weight 1000 through the ordinary weighted layout path. Existing
model tests remain authoritative. Frozen historical examples explicitly use
`asymmetric_unit`. `tests/test_coordinates.py` checks the new default, separate
assembly and model selection, independent symmetry coordinates, malformed
operators, content placeholders and prepared contact exports.

Raw-run exclusion regressions are in `tests/test_input_exclusions.py`. They
compare a mixed-input run with a valid-only control, check complete reports and
counts, and exercise real CLI exits. Explicit counterexamples keep resource,
integrity and unexpected parser/annotation failures fatal. These tests use tiny
local fixtures and run in the standard suite without external search databases.
Missing-chain cases cover real PDB/mmCIF parsing, complete file omission despite
remaining named chains, offline manifest rejection and real CLI worker error
propagation. `tests/test_data_processor.py` also checks whitespace-only names,
the unchanged rejection before residue selection, and first/all model scope.

## Local Configuration

Prepared-input regression tests are in `tests/test_structure_analysis.py`.
They use frozen structures, independent contact expectations and disposable
reference generations. Run them with the existing integration tools; see
[the API contract](prepared_structures.md). They also verify that prepared
analysis works after its coordinate inputs have been removed.

Search lifecycle tests use finite fake executables rather than large databases.
They check actual process exit, query cleanup, cancelled launch races, a timeout
behind an earlier `executor.map` input, SIGTERM escalation and parent-only SIGINT.
Configuration accepts null or positive integer search seconds; runtime limits
must not affect store/search fingerprints. Real signal/shebang probes are POSIX
tests; no Windows/macOS cancellation validation is implied by a Linux run.

Native Windows runs use the same suite (`.venv\Scripts\python.exe -m pytest -q -ra`)
with Windows BLAST+ on `PATH`.
The five symlink tests skip only if Windows denies creation with error 1314;
they still run when that privilege is available. The separate POSIX-only tests
retain their explicit platform skips. No administrator rights are needed for
ordinary analysis.

Input checks retain full path-stat comparisons before and after reads. Only the
Windows comparison between path stat and an opened handle excludes `ctime`,
because those APIs can disagree for unchanged files; file identity, size and
modification time must still match. POSIX retains its full handle comparison.
Public summaries are file-synced and replaced on both platforms. Additional
parent-directory synchronization is POSIX-only; Windows does not claim the same
directory-entry durability across abrupt system loss. Scientific profiles and
output contracts are unchanged.

Reference-loader caches follow a one-generation-per-process contract. New
reference generations require new paths/manifest IDs and a fresh process (or
notebook kernel); changing config alone does not invalidate RAM lookups.
`tests/test_reference_data.py` exercises fresh-process annotation, repeatability,
search-cache separation and a stable geometry profile across reference
changes using tiny local references.
This work intentionally does not change reference loading or add memory profiling.

Copy the example local config and adjust paths:

```bash
cp pdb2net/configs/config.local.example.json pdb2net/configs/config.local.json
```

`config.local.json` is ignored by Git. Keep machine-specific input folders, output folders, reference files, and BLAST database paths there.

For automated or Codex-driven checks, prefer:

```json
{
  "open_in_cytoscape": false,
  "workers": {
    "parsing": 1,
    "blast_threads": 1
  }
}
```

This avoids opening Cytoscape and keeps fixture runs small and predictable.

## Environment Check

Run:

```bash
python3 scripts/check_environment.py
```

The check reports:

- Python version
- required Python packages
- external commands such as `blastp`, `makeblastdb` and `cytoscape`
- whether configured local inputs, required references, and output storage are
  usable

The check uses the same configuration loader and layer order as the CLI. It
returns a non-zero status for invalid configuration, unsupported Python,
missing or broken required imports, unusable configured inputs or output
storage, missing required reference files, and unavailable explicitly enabled
live Cytoscape support. Missing BLAST search tools or databases and a
missing `makeblastdb` builder are reported as non-fatal readiness warnings
because inputs resolved through direct or SIFTS annotation do not use those
fallbacks.

Missing Cytoscape is acceptable when `open_in_cytoscape` is false. Missing
required references is always fatal for a normal raw-file run; missing BLAST
tools only blocks inputs that actually require BLAST-backed annotation.

`py4cytoscape` is intentionally absent from the base package. Install
`.[cytoscape]` only when testing live Cytoscape behavior; the headless suite and
base package must pass without it.

If Matplotlib warns that its default config directory is not writable, set a temporary cache directory before running imports or scripts:

```bash
export MPLCONFIGDIR=/tmp/pdb2net-matplotlib
```

## Packaging Checks

PDB2Net is intended to run as an installed package in worker containers. The
wheel must include the shared config defaults and OS-specific config files, but
must not include `pdb2net/configs/config.local.json`, which is reserved for
machine-local paths and is ignored by Git.

Check this from outside the source tree so Python imports the installed copy,
not the working directory:

```bash
PDB2NET_PY="$PWD/.venv/bin/python"
.venv/bin/python -m pip install --no-build-isolation --no-deps \
  --target /tmp/pdb2net-package-check .
cd /tmp
PYTHONPATH=/tmp/pdb2net-package-check "$PDB2NET_PY" -c 'import pdb2net, pathlib; root = pathlib.Path(pdb2net.__file__).parent; print(root); print((root / "configs/config.base.json").exists()); print((root / "configs/config.local.json").exists())'
```

Expected result:

- `configs/config.base.json` exists in the installed copy
- `configs/config.local.json` does not exist in the installed copy
- `pdb2net --version` and help for `run` and `capabilities` work after installation
- removed `pdb2net.precomputed` modules are absent from the installed wheel

## Full Pipeline Requirements

The full pipeline needs:

- a folder with `.pdb`, `.ent`, `.cif`, or `.mmcif` inputs, optionally gzip-compressed
- `pdb_seqres.txt`
- `pdb_chain_uniprot.tsv`
- `uniprot_sprot.fasta`
- a BLAST database and `blastp` when unresolved inputs require sequence-search
  fallback; `makeblastdb` is needed to build that database

Run the current script entry point with:

```bash
python3 -m pdb2net.main
```

The legacy runner continues after individual batch failures and timeouts so it
can process the remaining inputs. Its final exit status is non-zero whenever
any batch fails, times out, or an eligible input is skipped.
An interrupted wait also triggers bounded cleanup of the current batch.
On POSIX the process group belongs to that batch. The runtime tests for
interrupts need a foreground shell that delivers SIGINT. The POSIX timeout
test waits for a grandchild to record its PID, then checks the termination
signal and verifies that the process is gone.

Do not run full batch jobs on large datasets during routine development. Use tiny fixtures or a small local input folder first.

## Detailed interaction CSVs

With `structure_model_policy: "auto"` or `"first"`, `Chain_A` and `Chain_B` use the
selected chain labels, including distinct assembly copies such as `A.2`. With
`"all"` or an explicit numbered position, they contain the model-qualified IDs
used by the chain networks, for example `1ABC:model2:A`.

The [CSV format](../README.md#reading-csv-files) distinguishes `12:U`,
`1[2]:U` and `12A:U` using the existing residue fields. Apply the same text
escaping as for network tables after forming each label. For example, the
CSV stores negative residue `-1:GLY` as `'-1:GLY`. Count the final UTF-8
bytes including quoting, embedded line breaks and the LF record separator
against the detailed export budget.

## Goldstandard CX2 Regression Check

Use the accepted CX2 output directory as a semantic goldstandard. The check
compares graph semantics, annotations, visual style semantics, and layout
metrics without relying on byte-for-byte CX2 equality.

Compare an existing output directory:

```bash
python3 scripts/run_goldstandard_check.py \
  --actual /path/to/pdb2net_outputs/2026-06-13_14-44-59 \
  --expected /path/to/goldstandard/expected
```

Without `--actual`, the script runs the configured input folder headlessly
in a new directory under the output root and compares only that run.
Keep the output root outside the expected directory.

```bash
python3 scripts/run_goldstandard_check.py \
  --expected /path/to/goldstandard/expected
```

Reports are written to `/tmp/pdb2net-goldstandard` by default. A `FAIL` status
means graph semantics, annotations, required style semantics, or expected files
changed. A `WARN` status is acceptable for intentional layout-only differences
unless `--fail-on-warn` is used.

Comparison inputs must be existing directories, each containing at least one
regular `.cx2` file (nested directories are searched). Individual files, missing
paths and directories without CX2 files are rejected with a diagnostic and a
nonzero exit; the direct comparison CLI uses exit 2 and writes no new report.
The Python directory API raises `ValueError` for these invalid inputs. An actual
CX2 file containing an empty graph can still be compared. Check the reported
number of compared files against the intended dataset as part of acceptance.

The comparison checks explicit biological node attributes, including polymer
lengths, molecule names/types, UniProt assignments, annotation source/confidence,
embedded mapping status, `annotation_*` fields, and structure/chain provenance.
It also compares assembly ID, original chain and operator, Swiss-Prot decision,
lineage check, alignment identity, query coverage, search E-value and reason
for an unassigned chain. Small E-values retain their full numeric precision.
Changed or one-sided missing values fail, even when a tooltip still contains the
old value. Contact counts and other supported scientific edge values are also
compared. Duplicate numeric or semantic identities and missing edge endpoints
fail on either side rather than disappearing during graph normalization.

`source_file` and `source_files` are intentionally excluded because raw-file and
assembled networks use different file labels. Structure IDs and `source_chains`
remain significant. Export IDs, record order, tooltip formatting and timestamps
are not scientific differences; layout differences remain warnings. This tool
compares the selected semantics and graph integrity, not every CX2 schema rule.
