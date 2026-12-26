# Current verification status and remaining work

Assembly and numbered model selection require capabilities 4, CLI 3, output
3.2 and facts 2. Verify raw and prepared geometry with the focused coordinate
tests and the original-coordinate regression suite. The policy 6 verification
passed 1,277 tests on Python 3.12 on Linux, including the independent 1A8O BIOMT checks,
the model/assembly selection matrix, large-file regressions, mutable-chain
coordinate checks, exact query grouping across batches and contact-label
validation at the text and length boundaries. Web export checks cover optional
CSV limits, shared pairs across assemblies, complete validation of started
streams and strict CSV-only jobs. An installed package reproduced the
four separate 8CTA contact tables from raw and prepared inputs.
The installed wheel also passed the isolated raw/prepared pipeline check on
Python 3.12. The current suite runs the three documented examples, checks
the contact CSV against a literal data row, and verifies that the timed-out
batch actually started its child. Native Windows and live Cytoscape rendering
remain separate platform checks.

Parser policy v9 retains diagnostics for supported chains containing only H/D.
It preserves the v8 checks for PDB identity claims and embedded mapping evidence
and handles mixed-case mmCIF field names. It retains the v7 checks for
missing, malformed and nonfinite coordinates on
eligible atoms. Raw runs report the affected file and retain valid inputs.
Local controls with seven valid structures preserved all 1,748,832 contact
rows including unrounded distances. The candidate search scales extreme
finite coordinates before squaring when needed.

The [observed polymer position rules](contact-semantics-decision.md#observed-polymer-positions)
give 1CBN a length of 46 residues and one `X` each at positions 22 and 25.
An independent local comparison confirmed the same sequence from mmCIF,
a PDB conversion and reordered mmCIF rows. Against a single-entry BLAST
database, the search returned P01542 with 44 of 46 identical positions.
This control cannot establish specificity against competing accessions.
The [Swiss-Prot selection tests](runtime-reference-decisions.md#swiss-prot-selection-and-native-lineage)
cover exact top ranks with and without `X`, reversed accessions, missing and
conflicting lineages, and the selected alignment's own identity threshold.

Contact policy `pdb2net-distance-classification-v5` uses the mmCIF chemical
atom name for C-alpha selection. Renaming only the author's C-alpha atoms
in copies of 1TUP and NextGen 8ALY preserved all nine and 52 chain edges,
respectively. A separate atom-name swap kept four true C-alpha pairs below
the ten-pair minimum. The previous classification counted 14.

The current policy retains the v4 correction for inclusive
5 Å and 12 Å contacts through a common rigid motion. A local check of 24,000
translated pairs at the cutoff and 0.001 Å to either side reproduced 669
missed boundary contacts with v3 and found no discrepancies with v4 or v5.
Separate placements, rounded matrices and composed operators have focused
regressions. The installed wheel passed the raw/prepared pipeline check
on both Python versions.
Rebuild [prepared facts and contacts](prepared_structures.md) together
before switching readers to the current geometry profile. This includes
stores with v5 contact measurements and earlier sequence or length policies.

The following measurements describe the earlier output 3.1 and facts 1 baseline.

Local Linux verification with Python 3.12
passed 850 tests, Ruff and the installed-wheel raw/prepared check without the
Cytoscape extra. The earlier Windows results below apply to their named revision.

The headless comparison against `643573f` used 1BNA, 4HHB, 6M17 and 8ALY with
the frozen references, one parser, one BLAST thread, detailed contacts and all
three network formats. All 32 files matched byte for byte, including a repeat
with six malformed files. Three-run median time fell from 1.77 s to 1.32 s.
Peak RSS of the main process changed from 227 to 226 MiB. These local results
exclude child-process memory and do not predict whole-archive throughput.

## Reference memory and result equivalence

A separate local comparison reused 208 prepared structures in six batches
of up to 40, with chain and protein CX2, contact CSV, one BLAST thread,
taxonomy and fixed reference files. Result caching was disabled. Three runs
per version gave these medians against `0285df7`.

| Measurement | Before | With selected names and compact indexes |
| --- | ---: | ---: |
| First 40 structures | 6.04 s | 5.83 s |
| All 208 structures | 26.81 s | 27.18 s |
| Peak main process RSS | 445 MiB | 214 MiB |
| Sampled peak process tree PSS | 436 MiB | 198 MiB |

The second batch pays the indexing cost once. PSS apportions shared pages
among processes and was sampled about every 35 ms. These measurements cover
local analysis and export. They exclude downloads and publication.

Against `dcb95ab`, all 208 structures produced identical expanded facts,
native-source records and contact streams from the original files. All 623
CX2 and CSV outputs matched byte for byte. The comparison covered 1,084 chains,
628,301 stored contacts, 1,796 accepted chain edges and 627,316 exported
contact rows. The separate [lineage replay](development.md) matched the
frozen accession and decision reason in all 4,327 contexts both with and
without origin metadata. This verifies reproducibility on fixed inputs.

## Native Windows file I/O corrections

Windows path-stat and handle-stat calls can disagree on `ctime` for unchanged
files. Only that cross-API Windows comparison omits `ctime`; full path-to-path
checks, file identity/size/mtime checks, existing digests and POSIX behavior
remain intact. Public summary publication retains file fsync and replacement
on both platforms; only Windows omits unsupported parent-directory fsync.
Scientific rules, fingerprints and public contracts are unchanged.

The symlink tests skip only on Windows error 1314, and home-directory/path-label
expectations now account for Windows conventions. Seventeen new cases cover
handle identity mismatches and summary synchronization ordering/error propagation.
Python 3.12.3 on Linux passed 746 tests without skips. Native Windows x64 with
Python 3.12.10 passed 732 tests, with nine existing POSIX-only skips and five
missing-symlink-privilege skips. Both suites retain three existing `utcnow()`
deprecation warnings. Isolated installed-wheel raw/prepared checks passed on both
platforms without the Cytoscape extra. Ruff also passed. Native Python 3.11 and
macOS were not rerun for this correction.
Independent review repeated 159 focused tests, checked the native test reports
and installed product files, and confirmed narrow privilege skips and preserved
POSIX directory-error propagation without open findings.

## Bounded negative-occupancy acceptance

Finite negative contact-atom positions are now omitted when they make up at most
2% of the otherwise eligible nonzero/unknown positions in each selected model.
The gate shares the existing contact-eligibility pass; counts and CSV share its
validated selection. Nonfinite/nonnumeric values, excessive negative fractions,
zero-only structures and unsupported polymer types retain their exclusions.
A bounded `NEGATIVE_OCCUPANCY_ATOMS_SKIPPED` warning records the omission.

The acceptance extension preserves the successful-input geometry profile and
facts schema. Twenty existing successful real fixtures produced byte-identical
facts and identical contact streams before/after the change. All 105 audited
sources were checked locally: 29 negative-occupancy cases now produce validated
facts/contact bundles; the other 76 retain `NO_VALID_CHAINS`. Original sources
and frozen scientific expectations were not changed.

Python 3.12 verification passed 729 tests, including 17 new boundary/reporting/
raw-prepared parity cases, with three existing `datetime.utcnow()` warnings and
no skips. Independent review repeated the full suite and verified all 29 local
bundles. Ruff and the isolated installed-wheel raw/prepared check also passed.
This is local verification, not publication or deployment; update runtime and
offline preparation together before publishing newly accepted entries.

## Earlier profile-changing audit corrections

Four audit findings established the earlier geometry and annotation baseline.

- Structural sequences retain SEC as U and PYL as O. Existing search masking
  of O remains unchanged. Prepared sequence/type policy became
  `polymer-residues-v2`.
- Contact decisions at numerical cutoff boundaries use exact decimal squared
  distances, with bounded KD-tree candidate selection. That change introduced
  `pdb2net-distance-classification-v3` and kept just-outside pairs excluded.
- Same-accession, equal-bitscore HSP reduction prefers the lower E-value.
  Swiss-Prot search selection policy 4 invalidates earlier cached decisions.
- Combined protein metadata uses only chains in its linked component, including
  source labels, names, embedded annotation evidence and tooltips.

Verification at that milestone passed 697 tests on Python 3.12 (26 additional cases), Ruff,
and the isolated installed-wheel raw/prepared pipeline check without Cytoscape.
The suite reports three existing `datetime.utcnow()` deprecation warnings.
Independent code and documentation reviews found no remaining blockers;
the independent numerical review additionally checked 640 boundary cases against
direct exact arithmetic, including alternative positions and large translations.
Frozen scientific fixtures and their expected results were not changed.

The profile changes deliberately reject all earlier-profile prepared facts,
including internally consistent old hashes. Adapters need a new store generation
prepared from sources; preserve the previous Core/store pair until transition
validation completes. The facts schema and output contracts remain unchanged.
This requirement applies when upgrading from a profile predating those corrections.
The later mixed-input and bounded negative-occupancy changes preserve this profile;
compatible successful facts do not need rebuilding. No automated migration is added.

## Earlier verification baseline

The published prepared-input revision `61888ec` passed 653 tests under Python
3.11 and 3.12/Linux, plus Ruff and the isolated installed-wheel check in
[CI](https://github.com/ElhabashyLab/PDB2Net/actions/runs/39248747446).
This includes the Windows source-label correction, exercised through Windows
path semantics on Linux rather than a complete Windows platform acceptance.
See the [validation summary](core-quality-audit.md).

## Completed

- Polymer-to-author chain mapping no longer consumes the 200,000-row embedded
  SIFTS segment budget. Structural mapping uses column views and a separate
  20-million-row ceiling (the existing atom-mapping bound); true segment limits
  and mapping semantics remain unchanged. Regression covers large polymer
  tables with and without embedded annotations. Parser/store and annotation
  fingerprints remain unchanged because previously successful inputs retain
  their facts and annotation results; previously rejected inputs have no
  successful prepared revision to invalidate. Local Python 3.12 verification
  passed 671 tests, Ruff and the isolated installed-wheel raw/prepared check.
  Independent review found no remaining blockers, including preservation of
  CIF token interpretation and existing tag-suffix case handling.
- Scientific regression uses frozen structure/reference fixtures and independent
  expected sequences, lengths, contacts and network projections. The real CLI
  tests for 1EHZ, 170D and 6M17 also check polymer lengths in the same runs.
- Polymer-role/type lengths exclude nonpolymers and include modified residues.
  Supported fully modified chains are retained; consistent polymer types fill
  otherwise unknown name-based classifications.
- BLAST alignment-span coverage is corrected, and readiness checks share the
  actual query-quality rule. Negative selection boundaries are tested.
- Identity-network verification accepts the intended spanning tree and rejects
  missing, extra or nonzero identity edges.
- CI includes installed-wheel `run` and the prepared-input API outside the
  checkout without the Cytoscape extra.
- Protein source labels use native path rules, including Windows drive and UNC
  paths, while preserving POSIX filenames and prepared-input source labels.

## Large assembly validation

A local comparison with the previous implementation on 1,000 inputs matched
the facts, native evidence and ordered contact digests for 999 structures
(9,903,306 rows). Both versions reported `NO_VALID_CHAINS` for the remaining
input. After correcting the pair budget for shared subsets, all 247 inputs
with multiple assemblies matched again.

For 5J7V, preparation covered the original coordinates and all four deposited
assemblies on one CPU. Writing the 31,245,233 contacts to a single gzip stream
took about 523 seconds including preparation. Peak process RSS including the
subsequent facts check was 211 MiB. Reading and validating every row reproduced
the SHA-256 digest of the previously computed reference stream. Raw geometric
counts for all four assemblies also matched their references for both 5J7V
and 8CTA. These measurements exclude annotation, layout and downstream storage
limits. Ruff and the isolated
installed-wheel raw/prepared check also passed.

## Automatic model and annotation validation

The automatic model policy changes the prepared geometry fingerprint.
Raw PDB, mmCIF and enriched mmCIF for 4CH1 selected the representative in
position 6 with 605 atom contacts. Explicit first retained 559 contacts.
A separate prepared run agreed with the automatic selection. Model positions
with nonconsecutive file numbers, ambiguous declarations, compressed files
and first-model cache rejection have regression coverage.

AlphaFold filenames retain version and fragment identity across formats.
A renamed PDB with conflicting UniProt DBREF now exercises real sequence
search. The assignment summary distinguishes annotation evidence from
assigned IDs. Chain nodes include decision and alignment evidence when
available. No reference data or generated outputs are distributed by these
changes.

## Remaining work

The prepared-input transition and mixed-input orchestration are implemented.
Adapters own persistence while the shared API prepares, validates, annotates and
exports. The earlier 653-test milestone resolved the pair-iteration memory issue;
iteration retains memory proportional to chains. Scientific fixtures and independent
expected values were preserved.

Existing real fixtures also passed a bounded preparation/streaming measurement,
including the 20-chain full 8ALY structure and its enriched counterpart. Those
results do not establish whole-archive capacity. Publication and deployment of the
current paired adapter/Core revisions require their own verification; the earlier
published baseline and its CI result are documented separately above.

| Item | Scope |
| --- | --- |
| Platform acceptance | Verify supported Windows/macOS installation, paths, external tools and cancellation. Linux checks do not establish those results. |

No full archive run or production deployment is part of this local transition.
This status file records work; it does not grant permission to perform it.
