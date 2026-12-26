# Architecture

PDB2Net is a batch pipeline for turning PDB/mmCIF structure files into protein and chain interaction networks.

## Product boundary

Core is the standalone scientific product. Its current public boundary is
package `0.2.0rc6`, capability schema `4`, CLI contract `3`, Web output contract
`3.2`, and prepared structure facts schema `2`. External applications install
the package and use the CLI or documented Python API. Core has no dependency
on a web framework, database service, deployment or adapter repository.

The raw-file pipeline is the scientific reference path. `coordinates.py`
resolves model positions and assembly definitions, preserves copy provenance
and selects matching chains for both raw and prepared analysis. Preparation retains
reference-independent chain facts and geometric candidates; analysis annotates
them with the current reference generation and uses the same contact filters
and exporters. Storage, archive synchronization and scheduling belong to the
external adapter. Runtime prepared analysis never downloads structures or
populates missing entries. See [prepared structures](prepared_structures.md).

## Pipeline

1. Discover valid `.pdb`, `.ent`, `.cif`, and `.mmcif` files, including one gzip layer,
   and validate compressed and expanded input limits.
2. Group files into optional expanded-size-bounded processing batches.
3. Parse each batch once with Gemmi, derive a content-first structure identity,
   merge noncontiguous author-chain parts within each model, and extract chain,
   residue, atom, and embedded SIFTS data.
4. Annotate chains using embedded SIFTS, external SIFTS, and PDB/UniProt FASTA
   reference files in that precedence order.
5. Search Swiss-Prot with BLASTP for eligible unresolved protein chains.
6. Detect interactions with SciPy `cKDTree` distance searches and optionally write detailed tables,
   using the same polymer/occupancy selection and unique atom-site pair rule.
7. Compact completed structures to chain metadata and polymer lengths, releasing atom coordinates.
8. Export per-PDB and combined chain/protein networks in the configured formats from the accumulated summaries. Both combined views share the same partition of measured and identity edges.
9. Optionally create networks in a running Cytoscape session.

Raw runs exclude explicitly recognized file-content failures during the existing
inspection/identity/parsing stages, including parsed structures with no supported
chains. Each exclusion becomes an `INPUT_FILE_SKIPPED` diagnostic; only usable
structures enter annotation, contact calculation and final aggregation. There
is no additional full parsing pass. Resource limits still count the submitted
inputs. Integrity, storage and operational failures abort the run. A web job
requesting networks can retain completed outputs when an optional contact
table exceeds the row or byte budget. If no usable structures remain, the run
fails with the collected diagnostics.
The complete status/count interpretation is documented in
[Server Backend Usage](server_backend_usage.md#file-exclusions-and-result-status).
Prepared-input analysis validates all supplied structures and fails rather
than silently dropping a requested input. An adapter owns its publication policy.

The input inventory enforces cumulative byte limits as it reads. Compressed
files receive the smaller of the remaining expanded allowance and the
per-file limit. During mixed analysis, consecutive reusable uploads are
annotated as a group at their original position in the batch. Explicit
prepared IDs follow uploads. This order determines both the manifest and
which optional contact tables fit.

Contact views retain all eligible alternative positions but count each pair of
sites once; a site is identified within its structure/model/chain by author
residue number, insertion code and atom name. Alternative residue names provide
witness metadata, not additional sites. CSV emits the minimum-distance witness;
ties use residue label, original residue name, atom name, altloc and coordinates
in lexical/numeric order. Distances are compared before rounding. Without
alternatives, counts keep the `cKDTree.count_neighbors` fast path. With
alternatives, counting/export enumerate one partner site at a time, without a
global atom-pair matrix or pair set. Raw contact measurement and detailed
export share the same all-atom views for one structure at a time. Pair
enumeration groups chains by model before generating candidates.

Ordinary inputs use separate parser processes. Files of at least 64 MiB after
decompression run in individual batches with one parser thread. This keeps
native Gemmi objects in one address space and avoids interprocess copies.
The full expanded source still counts toward input limits and its hash covers
every byte.

PDB input uses the [fixed X, Y and Z columns](https://www.wwpdb.org/documentation/file-format-content/format33/sect9.html).
Before Gemmi can turn blanks or numeric prefixes into plausible values, Core
marks invalid fields as nonfinite in a private parser input. The original
bytes still supply the identity and digest. The mmCIF readers use Gemmi's
numeric conversion and check exceptional spellings on the coordinate columns.
Both formats use the same [eligibility check](contact-semantics-decision.md#coordinate-validity)
before spatial indexing. No atom-key lookup is needed to flag a bad position.

For large conventional mmCIF loops, `large_mmcif.py` reads chain-aligned
fragments with Gemmi. The 4 MiB target extends to the next identifiable chain
or model boundary. The parser retains the original model and chain order,
collects sparse occupancy and C-alpha overrides and applies mapping limits
across fragments. Both parsers compare mmCIF atom names during the same
metadata pass. Only differences that change C-alpha selection need a stored
classification. The same atom key links it to the correct model and alternative
position after chain parts merge.
Atypical layouts and files with anisotropic atom data use the ordinary parser.
This path still needs the decompressed bytes, native structure and metadata in
memory. A single very large chain can exceed the fragment target.

Symmetry copies share source atoms. For ordinary inputs the pipeline builds
search trees once per structure and reuses them for detailed contact export.
For [large assemblies](network-semantics-decision.md#supplied-coordinates-and-model-policy)
it computes a bounding box from each copy's transformed atom positions.
Pairs whose boxes are too far apart can be skipped. The remaining pairs use
the same atom-level distance checks as ordinary inputs.

For large assemblies each contact pass caches up to 48 transformed trees
with at most 250,000 positions in total. A larger tree is used temporarily.
The [contact rules](contact-semantics-decision.md) allow an identical rigid
motion on both partners to use the original measurement. Within one structure
Core retains up to 4,096 counts and up to 4,096 complete witness lists with
16,384 rows in total. Reuse requires the same source selections, model, atom
view, order and radius. Larger results can be streamed again from the sources.
Preparation and CSV use the same site indices. Copies keep their own chain
identities and each output counts against its own budget. Identical ordered
site labels, residue names, insertion codes and alternate labels can share
group indices within a structure. The direct helpers
`extract_coordinates` and `get_or_create_tree` read the current chain on
each call.

Raw residue records retain mmCIF polymer indices. Sequence extraction and
length computation share the [observed position rules](contact-semantics-decision.md#observed-polymer-positions).
Within one preparation, copies sharing the same selected source residue list
reuse its sequence, molecule type and lengths. Different subsets have separate
measurements. The original atom records remain intact.
Gemmi entity role and polymer type select protein/DNA/RNA contact residues;
when type metadata is absent, Gemmi's inferred polymer role is retained.
Supported polymer chains also survive initial extraction when all residue names
are modified. Unambiguous supported polymer types fill only otherwise unknown
residue-name classifications; reference annotations and determinate name-based
types retain their precedence.
H/D are removed upstream. Explicit zero occupancy is excluded; unknown occupancy
is retained silently. Finite negative positions are omitted with a warning when
they make up at most 2% of otherwise eligible nonzero/unknown contact-atom positions
in each selected model. Larger fractions, nonfinite/nonnumeric occupancy and
ambiguous identities use typed input errors. See the [contact rules](contact-semantics-decision.md). Chains with no eligible atoms are removed before annotation;
zero-contact chains with eligible atoms remain. Model selection is unchanged.

## Main Modules

- `pdb2net/structure_analysis.py` and `structure_facts.py`: reference-independent
  preparation and fresh analysis of validated compact structures, sharing raw
  annotation, contact filtering and export. See [prepared inputs](prepared_structures.md)
  for the API and current integration status.
- `pdb2net/config_loader.py`: layered configuration, path expansion, environment overrides, and headless defaults.
- `pdb2net/structure_identity.py`: canonical Extended PDB IDs, classic aliases,
  archive sharding, and stable identities for non-PDB uploads.
- `pdb2net/file_parser.py`: compressed input detection, content-first identity,
  embedded annotation extraction, and single-pass Gemmi structure parsing.
- `pdb2net/large_mmcif.py` handles chain-aligned parsing of large atom tables.
- `pdb2net/network_annotations.py`: validated embedded SIFTS segment extraction
  and compact UniProt/Pfam/CATH/SCOP2 tooltip attributes.
- `pdb2net/reference_data.py`: cached loaders for PDB FASTA, SIFTS, and UniProt reference files.
- `pdb2net/data_processor.py`: conversion from parsed structures to chain and atom dictionaries used by later stages.
- `pdb2net/atom_metadata.py` preserves exceptional occupancies and C-alpha assignments.
- `pdb2net/contact_atoms.py`: shared contact selection, alternative-site counts and minimum-distance CSV witnesses.
- `pdb2net/unknown_molecule_uniprot.py`: SIFTS, PDB FASTA, and UniProt FASTA annotation logic for known and unknown molecules.
- `pdb2net/native_sources.py` extracts native author-chain TaxIDs and validates prepared metadata.
- `pdb2net/taxonomy.py` resolves the optional NCBI lineage snapshot.
- `pdb2net/uniprot_matcher.py` searches distinct sequences, [selects Swiss-Prot
  hits by native context](runtime-reference-decisions.md) and caches decisions.
- `pdb2net/distances.py`: chain interaction detection using configurable CA and all-atom distance thresholds.
- `pdb2net/detailed_results_exporter.py`: optional atom-level distance CSV export.
- `pdb2net/visual_style.py`: shared visual profiles, color maps, and linked-identity border annotation.
- `pdb2net/cx2_export.py` normalizes network records and writes CX2.
- `pdb2net/network_export.py` writes optional CSV tables and GraphML from those same records.
- `pdb2net/cytoscape.py`: live Cytoscape/py4cytoscape integration and the public network export entry point.
- `pdb2net/protein_network.py`: aggregation from chain interactions to protein-level networks.
- `pdb2net/outputs.py`: per-run output folders and the versioned run/web output contract.
- `pdb2net/batching.py`: streamed batch sizing, timeout handling, and skipped-batch logging.
- `pdb2net/pipeline.py`: single-run orchestration, worker selection, parsing, annotation, interaction detection, and export sequencing.
- `pdb2net/main.py`: stable public entry points for single-run and batch execution.

## Network Views

Network projections are described in the [README](../README.md#what-the-four-network-outputs-mean).
Protein aggregation receives already filtered chain contacts and sums weights
between distinct UniProt IDs. Per-structure protein views retain assigned
protein–nucleic-acid neighbors; combined protein views contain UniProt proteins
only. Chain views retain the underlying chains, including unassigned ones.
Model policy and contact selection are applied before these projections.

`components.build_identity_edges` supplies the existing cross-file spanning
links with `interaction_type: "identity"` and contact count zero. The common
export preparation retains these links even though ordinary zero-contact edges
are omitted. `layout_engine` independently uses the historical raw strength
1000 (transformed to 4 by `1 + log10`) for identity links. Thus changing the
reported contact count preserves `python_fast` coordinates and visual styles.
Optional live Cytoscape runs its own force-directed layout; live coordinate
equality is not implied by the headless guarantee.

Headless layout uses stable node order within each component. Re-exporting
an older network can move nodes while preserving its edges. CX2 represents
border opacity on the portable 0–1 scale. The live Desktop style retains
its byte-valued column. Integer attributes use signed 32-bit or 64-bit
declarations as needed. Edge endpoints must be integer node IDs.

The store contains measured within-structure chain contacts; cross-file
identity links are constructed during output generation. The identity-link
presentation change alone required no geometry rebuild; facts must still
match the current geometry profile.
Previously exported CX2 files retain the former value until regenerated.

## External Inputs

The full pipeline depends on reference files that are intentionally not committed:

- `pdb_seqres.txt`: PDB chain FASTA reference.
- `pdb_chain_uniprot.tsv`: SIFTS PDB-to-UniProt mapping.
- `uniprot_sprot.fasta`: Swiss-Prot FASTA used to build the BLAST database.
- BLAST database files generated from the Swiss-Prot FASTA when unresolved
  chains require sequence-search fallback.

## Execution Modes

In headless mode, PDB2Net writes CX2 files directly and does not require Cytoscape. This is the preferred mode for automated checks and server runs.

In desktop mode, the optional `cytoscape` package extra lets PDB2Net connect to
Cytoscape through py4cytoscape, create networks in the UI, apply styles, and
also export CX2. The base package does not depend on py4cytoscape.

Prepared analysis accepts compact chain facts, annotation-independent pair
counts, and optional atom-contact iterators. It recomputes annotation and final
interaction selection for each invocation; detailed CSVs use the stored minimum
witnesses and current assignments. Reference changes do not invalidate geometry.
The ordinary local `run --input-dir` path does not require prepared inputs.

## Configuration

Configuration is loaded in layers:

1. `pdb2net/configs/config.base.json`
2. `pdb2net/configs/config.{linux|windows|darwin}.json`
3. `pdb2net/configs/config.local.json`
4. `PDB2NET_CONFIG_FILE`
5. environment variable overrides

`config.local.json` is intended for machine-specific paths and is ignored by Git.
The CLI creates and validates a fresh snapshot after applying every layer, then
passes that same snapshot to spawned parser workers. Runtime config loading does
not mutate `PDB2NET_CONFIG_FILE` or leak CLI overrides into a later invocation.

## Testing Strategy

Automated tests should start with small fixtures and headless behavior:

- config merge and environment override behavior
- file extension and PDB ID parsing
- distance calculations on small synthetic structures
- headless CX2 export shape and required fields

The default suite includes frozen real structures and tiny search-database
checks. Full reference datasets, archive workloads and live Cytoscape remain
separate acceptance scopes. See [Development](development.md) for tool
requirements and the explicit smaller test selection.
