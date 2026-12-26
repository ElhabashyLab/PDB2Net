# Prepared structure analysis

The Python API in `pdb2net.structure_analysis` separates structure-dependent
measurements from reference-dependent annotation. An external adapter owns
storage, bounded file decoding and scheduling. Core owns scientific validation,
annotation, contact selection and the normal network/CSV exporters.

## Preparation

`prepare_structure(source, profile=None, contact_sink=None, *, native_source_sink=None)` parses one official
PDB structure. It returns facts schema 2 and optionally sends each atom-contact
row to a caller-provided callback. No external annotation references or search
database are required. A callback failure aborts preparation; the caller must
discard incomplete outputs and enforce its streaming byte/row limits.

Embedded annotation extraction distinguishes structural chain-mapping tables
from SIFTS segment tables. Structural mappings read the chain and entity
columns with a separate ceiling of 20 million rows per table. SIFTS segment
categories retain their 200,000-row ceiling. An absent mapping can be supplied
by the atom table. Conflicting chain or entity evidence excludes the segment.
Stored segments are checked for required fields and consistency. The facts
do not include an independent copy of the original structural mapping tables.

The fixed profile covers the original coordinates and deposited assemblies
of the automatic model (unique declared NMR representative or first model), 5 Å polymer-heavy-atom
contacts and 12 Å C-alpha neighbours, using the current occupancy and alternative
site rules. Its identity includes parser/Gemmi, sequence/type, length and contact
policies, and excludes reference generations, sequence-search policy and rendering.
The change from `first` to `auto` changes the geometry fingerprint. Rebuild
facts and contacts together. Explicit `first` can only match the automatic
profile when that position is 1. Use raw inputs for other model choices.

Parser policy v9 records `CHAIN_WITHOUT_CONTACT_ATOMS` for supported chains
containing only hydrogen or deuterium. These warnings form part of the stored
facts. As in v8, Core reads mmCIF field names case-insensitively and checks
current PDB identifiers and embedded mapping evidence before storage.
It retains the v7 checks for [valid Cartesian coordinates](contact-semantics-decision.md#coordinate-validity)
for all contact-eligible positions. Preparation reports
`INVALID_ATOM_COORDINATES` before emitting contact rows. Earlier readers could
interpret a blank PDB coordinate as zero. Regenerate facts and contacts
from the original structures even if the contact policy itself matches.

The current contact policy is `pdb2net-distance-classification-v5`. It keeps
the inclusive assembly cutoffs introduced in v4 and uses the
[chemical mmCIF atom name](contact-semantics-decision.md#c-alpha-selection)
to count C-alpha pairs. Version 4 could miss or add pairs when the author's
atom names differed. These counts are stored even before network filtering.
Missing chemical names with an available author name produce one
`MMCIF_ATOM_LABEL_FALLBACK` warning per file. Prepared analysis carries it
into the run report under the [usual summary limits](server_backend_usage.md).
The sequence/type policy `polymer-residues-v3` and length policy
`polymer-length-v5` use [observed polymer positions](contact-semantics-decision.md#observed-polymer-positions).
They retain SEC/PYL, record different normalized identities at one position
as one `X` and count that position once. Earlier facts can contain duplicate
positions or a different query order. They are incompatible and must not be
relabelled as current.
Adapters need a new matching store generation built from source structures before
using the new Core with prepared inputs. Existing readers may finish with their
old Core and store; preserve that pair until the replacement is validated.

Ordinary and on-demand placements use the same geometry fingerprint and
contact order. Preparation extracts sequences and lengths from the selected
source residues before releasing them. Each copy contributes its own contacts,
including when an identical rigid motion permits reusing a measurement.
A bounded search cache limits memory during measurement. The contact stream
can still be large, so adapters must check their own storage and export limits.

Facts schema 2 includes `coordinates` with original model numbers, the NMR
flag, representative position, default assembly ID and assembly membership.
Original chains and pairs are stored once. Whole-chain subsets reference them.
Independent groups contain the extra chain instances and contacts needed for
partial chains or transformed geometry. Their IDs separate contact streams
even when author chain names recur. Existing schema 1 facts do not contain
enough information to reconstruct copied chains. Preserve that generation
for its original reader and build a separate generation from verified sources.

Facts contain canonical structure/chain identities, observed-polymer search
sequences, structural fallback types, polymer lengths, embedded source evidence,
input diagnostics, the SHA-256 of the expanded source bytes, and candidate-pair
counts. Final UniProt assignments, molecule names and interaction labels are
absent. Every supported chain with contact atoms remains, including isolated
and currently unassigned chains. Candidate pairs have at least one heavy-atom
contact and have not passed annotation-dependent filters.

Contact rows contain, in order:

```text
chain_a, chain_b,
residue_a_number, insertion_a, residue_a_label, atom_a,
residue_b_number, insertion_b, residue_b_label, atom_b,
minimum_distance
```

Residue numbers are strings. Stored labels still concatenate number, insertion
and `:` followed by the name. Use the separate number and insertion fields to
distinguish residue 12 from residue 1 with insertion 2. Both can have the
stored label `12:U`. The [CSV exporter](../README.md#reading-csv-files)
renders them as `12:U` and `1[2]:U` without changing the saved rows or
requiring new geometry.

Each logical site pair retains one minimum witness with its unrounded
distance. Rows follow candidate-pair order, then B-site
and A-site lexical order. `validate_contacts` checks strict ordering, endpoint
identity, finite in-range distances and agreement with every candidate count
without accumulating all contacts. Iterators must be consumed completely.

## Native organism metadata

Pass a callable as `native_source_sink` to receive one independent dictionary
after successful preparation. It contains `version` (1), canonical `pdb_id`,
expanded `source_sha256` and `taxids` keyed by retained author chain. The
adapter stores and verifies this record separately. Neither the facts schema
nor the geometry profile includes the record or a taxonomy snapshot.

For an existing revision, call
`pdb2net.native_sources.prepare_native_sources(expanded_bytes, facts)` offline.
Core checks the source size and SHA-256 and extracts only metadata. This
requires the original uncompressed contents, with no contact calculation.
The input can come from a differently compressed copy of those contents.
For already verified mmCIF inputs, Core omits a recognized wwPDB atom-site
loop before parsing metadata with Gemmi. This avoids building the coordinate
table again and retains categories on either side of it. Ambiguous layouts
use the full parser. The hash still covers all expanded bytes, including
the coordinates.

Both analysis functions accept `native_sources`, a mapping from canonical PDB ID
to record. Core checks the version, identity, source hash, chain membership
and TaxID types. A missing record gives no native evidence. Exact upload
reuse still obtains native metadata from the verified upload bytes.
Runtime prepared analysis reads only what the caller supplies.

mmCIF uses the entity's gene source, natural source and synthetic-source
TaxID fields linked by `_entity_poly.pdbx_strand_id`. Legacy PDB joins
`COMPND.CHAIN` and `SOURCE.ORGANISM_TAXID` through `MOL_ID`, respecting
continuations. `SYNTHETIC: YES` describes how a molecule was made. It allows
an explicit, unambiguous sequence origin, just like the mmCIF synthetic-source
field. Expression hosts are excluded. Missing or conflicting origins provide
no lineage evidence. The [selection rules](runtime-reference-decisions.md)
also exclude synthetic-construct TaxIDs from lineage decisions.

Earlier PDB-derived records can lack an explicit origin when the source
also declared synthetic production. Refresh those records offline from the
verified source bytes before reusing them for annotation. The version-1
record alone cannot recover a missing TaxID. Geometry and contacts are unchanged.

## Analysis

`analyze_prepared(structures, config, output_paths=None, contact_sources=None,
provenance=None, *, native_sources=None, web_output_dir=None, include_alternatives=False)` takes facts dictionaries and a complete
configuration snapshot. Keep all supplied records unchanged until the API call
returns, including records yielded by generators in mixed runs. Core validates
facts before internal reuse. Run it in a dedicated process with one immutable
reference generation, just as for the ordinary CLI. It validates facts before
materializing mutable annotation records; supplied facts are not modified.

The function applies embedded/external SIFTS and FASTA annotation followed by
BLASTP against Swiss-Prot for eligible chains. The shared contact selector then
applies current molecule types and minimum counts. It uses the ordinary CX2,
CSV, output-limit and diagnostic writers. Different model policies or radii
are rejected because the stored measurements cannot answer them exactly.

The normal assembly policy applies to prepared structures. Offline consumers
can request `include_alternatives=True` with `auto` and per-structure networks
to publish the default, original and available assembly views together.
A variant's `equivalent` IDs share exactly the same ordered chain identities
and can point to its artifacts. Explicit user selection of all assemblies
always produces separate outputs.

For detailed output, `contact_sources` maps each canonical PDB ID to a
zero-argument iterator factory. Core checks the accepted row count before
opening the stream. It validates each opened stream to completion, including
after a byte overflow on an optional web table. A table skipped in preflight
requires no stream read. Only accepted interactions are exported with their
fresh annotations. See the [output limits](server_backend_usage.md). No
source parsing or coordinate access occurs. Network-only requests need no
contact streams. Source warnings are retained in the generated report.

The storage adapter must bound input file sizes and decompression before JSON
decoding and must verify stored-file integrity. This API defines scientific
payloads, not a directory layout, archive downloader or persistence service.

## Public contracts and provenance

Package `0.2.0rc6` advertises facts schema 2 through capability schema 4. The
CLI contract 3 provides `run` and `capabilities`; persistence is an external
adapter responsibility. The former schema-3 Core store and its commands are
removed, with no migration layer.

Web-output contract 3.2 retains `prepared_inputs`. It is null for fully raw inputs and
failed reports. Prepared runs include facts schema, geometry profile, source
hashes and revision IDs; an adapter can additionally supply a catalog ID and
checked timestamp. Direct Python analysis without a catalog uses null for
those two snapshot fields. Provenance lists the prepared subset in exported-input
order; for entirely prepared runs this is every analyzed input. It contains no
filesystem paths. `facts_id` and `validate_prepared_provenance`
provide the shared revision-identity and provenance checks. Reference identity
continues to describe the references actually used during annotation.

The four CX2 views, CSV columns and stable output directories are unchanged.
An external adapter must update its capability/output validators together with
this package before admitting real jobs.

`tests/test_structure_analysis.py` checks frozen raw/prepared CX2 and CSV parity,
independent contact expectations, combined structures, fresh BLAST/SIFTS
reference generations, compression-independent source identity, corrupt payload
rejection and atomic detail-export failure. Full-archive capacity and server
publication are separate acceptance scopes.

## Mixed uploaded and prepared inputs

When providing `output_paths` to `analyze_prepared`, pass fresh paths from
`create_run_output_paths` with empty artifact directories and no reports.
Previous results or overlapping internal and web output roots cause an
error before publication. Omit the argument to reserve a new run automatically.

`analyze_mixed(input_directory, structures, config, contact_sources=None,
provenance=None, *, upload_sources=None, native_sources=None, web_output_dir=None)` runs the ordinary
bounded raw-file pipeline with supplied prepared facts. `upload_sources` maps
canonical PDB IDs to selected files in the input directory; other prepared facts
represent explicit additional inputs. All inputs enter one final network export
and share the detailed-output budget. The combined input count is bounded.
Uploads consume the contact CSV budget in input order, including exact
matches to reusable facts. Explicit prepared IDs follow in their supplied
order. A match cannot move ahead of or behind another upload.

If supplied, `provenance` must match all prepared candidates before upload
reuse is decided. Omit it or pass `None` when supplying no prepared structures.
Otherwise the run fails with `INVALID_STRUCTURE_FACTS`.

Replacement is conservative: exact expanded source hash, matching stored radii
and model policy, matching official filename identity and input format, and
warning-free stored facts. Incompatible upload candidates follow the ordinary
raw path. Raw identity resolution and its pinned signatures/hashes still run;
changed files cannot bypass integrity checks through reuse. Explicit prepared
inputs retain their strict validation and fixed geometry requirements. Duplicate
structure identities are errors, not merged silently. Uploaded file diagnostics
and original labels are retained.

The `mixed_structure_analysis` capability advertises this API. In output 3.2,
`prepared_inputs.entries` describes only the reused subset, in exported-input
order; `identities` and `structure_inputs` still describe every processed input.
Annotation remains fresh for every invocation.

Web artifact publication allows up to 3 GiB per contact CSV, 512 MiB per network,
and 3.5 GiB aggregate artifacts, in addition to configured streaming limits.
Raw and prepared runs use the same coordinate selection and contact rules.
