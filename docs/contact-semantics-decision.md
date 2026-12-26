# Contact rules

PDB2Net reports direct geometric contacts between supported polymer chains in
the supplied coordinates. These rules define atom eligibility and counting;
[network projections](network-semantics-decision.md) define subsequent aggregation.

## Eligible atoms and chains

Protein, DNA and RNA polymer residues contribute their heavy atoms, including
modification atoms. Water, separate glycans, lipids, cofactors, ions and other
nonpolymer ligands are excluded. A blanket exclusion of HETATM records is not
appropriate: modified polymer residues can use those records.

Gemmi polymer roles and types supply the structural metadata. Hydrogen and
deuterium are removed. Explicit zero occupancy excludes a position; positive
occupancy and unknown occupancy retain it without weighting. Missing occupancy
does not produce a warning. Nonnumeric/nonfinite occupancy of a relevant contact
atom remains a file-content error.

Finite negative occupancy is counted during the existing atom-eligibility pass.
For each selected model, at most 2% of otherwise contact-relevant heavy-atom
positions may be negative; exactly 2% is accepted. The denominator includes
positive, unknown and negative occupancy, but excludes explicit zero occupancy,
H/D atoms, nonpolymers and unsupported polymer types. These are input position
counts before contact-site deduplication, not unique-site counts. Models never
subsidize one another. Exceeding the limit rejects the file with
`INVALID_ATOM_OCCUPANCY`.

After validation, negative positions are omitted by the shared contact filter
for counts and CSV. Original occupancy, coordinates, residue sequences and
polymer lengths remain intact. One `NEGATIVE_OCCUPANCY_ATOMS_SKIPPED` warning per
file reports the total excluded positions, largest selected-model fraction and
up to ten bounded atom identifiers, with the remaining count stated. The 2%
threshold is an acceptance guard, not a guarantee that omitted contacts are
scientifically negligible. There is no method-specific exception or user toggle.
Low-level contact views still reject negative values unless the structure-level
gate has completed; the internal validation marker is not part of saved facts.

A chain with no eligible contact atoms is omitted with a chain diagnostic. If
no usable chain remains, the raw-run file-exclusion rules apply. A retained chain
may legitimately have no contacts. Empty chain identifiers in selected models
are file errors; PDB2Net does not invent identifiers.

## Coordinate validity

Every eligible polymer heavy atom in a selected source model must have
three finite Cartesian coordinates. This includes modified residues and
every retained alternative, even in a chain with no neighbours. Validation
occurs before assembly expansion. A single invalid eligible position rejects
the file with `INVALID_ATOM_COORDINATES`. A partial contact set could change
both the presence and weight of an edge.

Zero and negative coordinates are valid. Missing coordinates cannot be
inferred from other atoms. In otherwise readable files, positions already
excluded by the polymer, element, occupancy or model rules do not trigger this
check. A structurally unreadable record can still cause a parser error.

## C-alpha selection

In mmCIF, including NextGen, a C-alpha position requires the exact atom
name `CA` in [`_atom_site.label_atom_id`](https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Items/_atom_site.label_atom_id.html).
That field identifies the atom in its chemical component. The
[author name](https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Items/_atom_site.auth_atom_id.html)
can differ. A chemical `CA` named `CX` by the author still qualifies.
A chemical `CB` named `CA` by the author does not.

If the chemical name is absent, null or blank, use the available author
name and report `MMCIF_ATOM_LABEL_FALLBACK` once per file. Classic PDB
has a single atom name and needs no fallback warning. The existing polymer,
occupancy and alternative-position rules apply throughout.

## Alternative positions and pair identity

All eligible alternative positions participate. A logical atom site is identified
within its structure, model and author chain by author residue number, insertion
code and atom name. Grouping and CSV use the author name when available,
otherwise the chemical name. Different altlocs or residue names at that site
do not multiply the contact count.

An atom-site pair contributes once if any eligible position pair is within the
cutoff. This is a union of possible contacts, not an assertion that all
alternative conformations occur simultaneously. Contacts are not restricted to
equal altloc letters across chains.

Distance cutoffs are inclusive and applied before rounding. Detailed CSV emits
one minimum-distance witness per logical pair. Ties use residue label, original
residue name, atom name, altloc and coordinates in deterministic order. Only the
CSV distance is rounded to two decimal places. Insertion codes remain part of
the residue label, for example `10A:ALA` or `1[2]:U`. The [CSV formatting
rules](../README.md#reading-csv-files) apply after witness selection.

At the numerical cutoff boundary, inclusion uses an exact squared-distance
comparison based on the shortest round-trip decimal representations of the
parsed source coordinates, assembly operators and radius. Operator products
are composed before conversion to floating-point search coordinates. For
example, a pair at 0.001 and 5.001 Å along one axis remains exactly 5 Å
apart after translating both atoms by 3 Å.

An identical translation and exactly orthogonal matrix on both partners
preserve the source distance. Core can reuse this measurement for the same
ordered atom selections in the same model at the same radius. Different
placements require a new measurement. Rounded matrices that are only
approximately orthogonal are applied as supplied.

The spatial search includes a numerical guard for both the coordinate scale
and placement arithmetic, including large offsets that cancel the source
coordinates. The guard selects candidates for checking. It never increases
the cutoff. Just-outside pairs stay excluded. Both counts and detailed
witnesses use this rule at both radii. Precision beyond the parsed source
numbers cannot be recovered.

If squaring differences between finite coordinates could overflow the
spatial index, the candidate search scales both coordinate sets and the
search radius by the same power of two. The final distance check and
reported distances use the original coordinates and units.
The same scaling applies to the bounding boxes used for pair budgets.
When an assembly operation could exceed the numerical range, Core checks
the selected placements before measuring contacts. A nonfinite result
excludes that input with `INVALID_ATOM_COORDINATES`.

## Skipping empty regions

The search skips two chains when their coordinate ranges on at least one
axis are separated by more than the guarded outer radius. For alternative
positions and detailed exports, a counts-only tree query identifies sites
with any possible neighbour. All positions of each retained site still enter
the original distance and tie checks. No table of candidate pairs is allocated.
The ordinary count path without alternative positions keeps its dual-tree
search. These changes leave the geometry profile, contact cutoffs, order of
witnesses and row budget unchanged.

## Interaction filters and models

With the default profile, protein pairs must have at least ten C-alpha pairs
within 12 Å and at least one heavy-atom pair within 5 Å. Protein–nucleic-acid and
nucleic-acid pairs require at least one heavy-atom pair within 5 Å. The raw CLI
supports configured thresholds and filters; the fixed prepared-input profile is described
in [Prepared structures](prepared_structures.md).

Contacts require different chains in the same model and assembly. The
negative-occupancy fraction is assessed on each selected source model before
subsetting or copying. Rigid transforms preserve unrounded coordinates until
contact selection. A chain subset can only share results with the very same
source selection. Each assembly selection uses
its own contact table, with model-qualified labels for numbered or all-model
selection. AlphaFold confidence filtering remains disabled. See the
[coordinate policy](network-semantics-decision.md).

## Observed polymer positions

Annotation sequences and displayed lengths use observed polymer positions
before contact occupancy filtering. Resolve each model, author chain and
polymer subchain independently. Subchains retain their order of first
appearance. Within a subchain use the mmCIF
[`label_seq_id`](https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Items/_atom_site.label_seq_id.html)
when every observed residue has a positive index and no index combines
different author numbers or insertion codes. Sort these indices numerically.
For PDB or incomplete or conflicting labels, group by author number and
insertion code in first-observed order. Skip gaps in both cases.
These rules operate on the residues returned by Gemmi. They cannot recover
distinct positions that the parser has already merged.

Residue alternatives at one position count once toward `aa_len` or `nt_len`.
Identical normalized names keep their letter. Different identities produce
one `X` and a file-level warning. A single unknown name still produces `X`
without an ambiguity warning. All original positions remain available to the
contact calculation, including the coordinates of both residue alternatives.
Protein sequences preserve canonical selenocysteine (`SEC` → `U`) and
pyrrolysine (`PYL` → `O`). Search preparation still masks `O` as `X` under its
existing policy; the stored structural sequence retains `O`.
See the [README](../README.md) and [architecture](architecture.md) for the
distinction between parsing, annotation, contact selection and compaction.

## Verification and compatibility

Small contact oracles independently check cutoffs, rigid transformations,
alternative-site unions, minimum-distance witnesses and insertion codes. The
frozen real-structure suite supplies independent expected contact counts; the
1BNA CSV is compared against every expected atom pair. See
[Development](development.md) and the [fixture provenance](../tests/fixtures/core_reference/README.md).

Parser and interaction fingerprints distinguish incompatible geometry rules.
Current version identifiers and rebuild requirements are maintained in
[Prepared structures](prepared_structures.md). A shared wrong result in raw and
prepared output is not, by itself, independent scientific validation.
