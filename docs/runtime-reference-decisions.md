# Reference generations and search lifecycle

## One immutable reference generation per process

SIFTS, PDB FASTA, UniProt FASTA, the optional taxonomy snapshot and search databases form a coherent reference
generation. They must not be replaced or redirected during a Core process.
Loaders retain path-keyed reference mappings in memory; `activate_config` and a
new `reference_manifest_id` do not promise to reload those mappings.

Prepare updated references in a new directory with a new reference identifier,
then start new Core processes against that generation. Existing processes may
finish with their original generation. Notebook users must restart the kernel
when switching generations. This is a usage contract, not a per-access content
hash check or an automatic invalidation mechanism.

RAM reference mappings, SQLite sequence-search results and prepared structure facts
are separate layers. Search signatures distinguish relevant database/policy
changes; geometry profiles distinguish structure rules independently of reference generations.
Deleting a search cache does not refresh a process's reference mappings.

## Reference lookup during annotation

The normal annotation path collects the display, canonical and legacy PDB
identifiers in each batch before loading its SIFTS segments. Every segment
for a requested structure is retained, including multiple accessions and
case-sensitive author chains. UniProt assignment and name lookup use uppercase
keys for complete UniProt accessions only. Isoform suffixes remain distinct.
Embedded segments keep their original spelling in facts and exported evidence.
The same assignment runs on raw and prepared structures, so the geometry
profile is unchanged.

During normal analysis, Core reads Swiss-Prot names for accessions from SIFTS,
embedded assignments and possible AlphaFold identifiers, including base
accessions of isoforms. Explicit calls without a selection still return the
complete reference. The SIFTS, PDB and Swiss-Prot readers cache up to four
selections each per process.

A one-batch job streams each file. For another selection in the same process,
Core indexes line positions using compact arrays. A process-local hash finds
candidate lines. The readers recheck each actual identifier in file order,
so even identical hashes leave the selection unchanged. Quoted TSVs and
legacy carriage-return files fall back to streaming. Core creates no files
in the reference directory.

BLASTP continues to use its complete database. These runtime optimizations
do not change the search policy, reference manifest or prepared geometry.

## Swiss-Prot selection and native lineage

Swiss-Prot policy 5 (`lineage_resolve`) applies to unresolved eligible chains.
Earlier SIFTS mappings, including ambiguous ones, retain their precedence.
The BLASTP query, search limits, coverage, E-value, identity, score and ranking
rules are unchanged. Both output formats require explicit `nident`. A malformed
alignment is a search error. An empty successful search is an abstention.

1. For a sequence containing only the 20 standard amino acids and optionally U,
   collect every HSP covering the complete observed query with `nident` equal
   to its length. This permits unobserved residues in the subject.
2. If any such HSP exists, remove candidates with a known incompatible lineage.
   Require exactly one distinct remaining accession, then apply the original
   quality checks to its full matches. A low-scoring full rival still counts.
   Failure here ends Swiss-Prot selection for this chain.
3. Otherwise run the original ranking, including the tie rules. Require at least
   95% `nident / (qend - qstart + 1)` on the selected accession's best HSP.
   This measures identity across observed query positions. BLAST `pident`
   includes alignment gaps and can differ. Reject an incompatible choice
   without substituting a runner-up. The default `max_hsps` is 1.

Set `taxonomy_path` or `PDB2NET_TAXONOMY` to an immutable directory containing
both files from one NCBI Taxonomy snapshot. `parents.npy` is a one-dimensional
integer array indexed by TaxID, with the parent ID as value, zero for absent
nodes and 1 for the root. `merged.json` maps old TaxID strings to integer IDs.
These correspond to the first two fields of `nodes.dmp` and `merged.dmp`.
The generation digest is SHA-256 over the concatenated binary SHA-256 digests
of those files, parents first. An invalid configured snapshot fails analysis.

Compare the native author-chain TaxID to the hit's UniProt `OX` value after
resolving merged IDs. Equal IDs and ancestor/descendant pairs are compatible.
Unknown, ambiguous, root and synthetic-construct lineages give no evidence.
With no configured snapshot or usable source, the same competition and
identity tests run without a lineage veto. Sequence identity alone cannot
guarantee the correct accession, especially for fragments, truncated search
results and conflicting records. The confidence label is uncalibrated.
Optional DIAMOND stays disabled by default. An unknown query, incomplete
alignment row, invalid number or inconsistent query span fails the search.
Only a valid result can produce a cached miss. The DIAMOND selection signature
changes only when this optional fallback is enabled.

Within a batch, Core groups chains by their full normalized query string and
resolved native TaxID (or missing). BLASTP searches each distinct uncached
sequence once. Each native lineage context gets a separate decision. If two
different groups have the same persistent key, the affected batch skips
SQLite reads and writes and uses separate local query IDs. When SQLite is
enabled, the run retains the first normalized query and TaxID per key in
memory until raw and prepared batches have finished. The comparison covers
earlier batches of that run. A key found to be ambiguous stays blocked until
the run ends. No query text is added to SQLite. Across runs, SQLite stores
the decision and its reason under the sequence digest and length, native TaxID,
reference and search-policy signatures, and taxonomy digest. Version 5 excludes
old positive and negative entries. Geometry is unchanged. The run summary
under `annotations.swissprot` includes the policy, effective search settings,
taxonomy digest or null, counts of queried chains with and without usable native
lineage, and decision counts, including cached decisions.

## Optional search timeout

`sequence_search_timeout_seconds` is shared by BLASTP and DIAMOND. Its default
is `null`, leaving each search without a Core time limit. A positive integer
limits each external process invocation. The value follows normal configuration
layering and is included in the runtime configuration snapshot.

The limit is not per file or per whole job. A BLAST output-format compatibility
retry is a separate invocation with its own limit. A caller may impose an
additional overall job deadline. No fixed timeout suits every database,
hardware configuration and query batch.

A timeout is an operational failure, not a biological non-hit. It must not
create a negative cache entry or trigger DIAMOND as a consequence of a BLAST
failure. Raw processing fails; prepared analysis also fails without publishing successful results. Already completed valid cache results may remain.

## Cancellation and boundaries

On timeout or interruption, pending chunks do not start. Running direct native
search processes are terminated and awaited before temporary query files are
released. Concurrent workers share cancellation state; cancellation does not
wait for result delivery in input order. CLI interruption returns 130 and does
not produce a successful run report.

Search children retain their caller's process-group membership. The Core
guarantee covers direct native BLASTP/DIAMOND programs and their threads, not
arbitrary wrappers that detach new sessions or independent process trees.
An external adapter owns its own job supervision and cleanup policy.

Timeout configuration does not alter the scientific search/geometry profile.
Changing it alone requires neither a store rebuild nor a search-cache purge.
Scientific policy changes are handled separately by the existing fingerprints.

## Verification

`tests/test_search_runtime.py` uses bounded fake processes to check timeouts,
launch/cancellation races, interruption, cleanup and error propagation.
`tests/test_reference_data.py` checks reference-generation behavior. The example
`docs/examples/reference_generation_probe.py` reproduces the difference between
replacing a file in one process and reading a new generation in a fresh process.

Signal/process-group verification is limited to the tested Linux environment.
Windows/macOS behavior requires its own platform acceptance; see
[current status](core-quality-plan.md).
