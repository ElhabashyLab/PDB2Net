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
from SIFTS segment tables. Polymer-scheme and atom-site mappings read only their
two chain-ID columns, with a separate ceiling of 20 million rows per mapping
table. Genuine SIFTS segment categories retain their 200,000-row ceiling.
Large polymer tables therefore do not consume the annotation-segment budget.
Scheme precedence, ambiguous mappings and atom-site fallback are unchanged.

The fixed profile covers the original coordinates and deposited assemblies
of the automatic model (unique declared NMR representative or first model), 5 Å polymer-heavy-atom
contacts and 12 Å C-alpha neighbours, using the current occupancy and alternative
site rules. Its identity includes parser/Gemmi, sequence/type, length and contact
policies, and excludes reference generations, sequence-search policy and rendering.
The change from `first` to `auto` changes the geometry fingerprint. Rebuild
facts and contacts together. Explicit `first` can only match the automatic
profile when that position is 1. Use raw inputs for other model choices.

The current contact policy is `pdb2net-distance-classification-v3` (exact decimal
decisions at numerical cutoff boundaries), and the sequence/type policy is
`polymer-residues-v2` (preserved SEC/PYL sequence identities). Facts produced with
the earlier policies are incompatible and must not be relabelled as current.
Adapters need a new matching store generation built from source structures before
using the new Core with prepared inputs. Existing readers may finish with their
old Core and store; preserve that pair until the replacement is validated.

Processing large symmetry copies on demand preserves the geometry fingerprint,
serialized facts and contact order. Preparation extracts sequences and lengths
before releasing residue records. Each copy contributes its own contacts.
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

Residue numbers are strings. Distances are unrounded; one minimum witness is
retained per logical site pair. Rows follow candidate-pair order, then B-site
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
continuations and synthetic flags. Expression hosts are excluded. Only an
unambiguous source is retained. The [selection rules](runtime-reference-decisions.md)
explain how the separate taxonomy snapshot is applied.

## Analysis

`analyze_prepared(structures, config, output_paths=None, contact_sources=None,
provenance=None, *, native_sources=None, web_output_dir=None, include_alternatives=False)` takes facts dictionaries and a complete
configuration snapshot. Keep all supplied records unchanged until the API call
returns, including records yielded by generators in mixed runs. Core validates
facts before internal reuse. Run it in a dedicated process with one immutable
reference generation, just as for the ordinary CLI. It validates facts before
materializing mutable annotation records; supplied facts are not modified.

The function applies embedded/external SIFTS and FASTA annotation followed by
eligible BLAST/optional DIAMOND fallback. The shared contact selector then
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

`analyze_mixed(input_directory, structures, config, contact_sources=None,
provenance=None, *, upload_sources=None, native_sources=None, web_output_dir=None)` runs the ordinary
bounded raw-file pipeline with supplied prepared facts. `upload_sources` maps
canonical PDB IDs to selected files in the input directory; other prepared facts
represent explicit additional inputs. All inputs enter one final network export
and share the detailed-output budget. The combined input count is bounded.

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
