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

## Alternative positions and pair identity

All eligible alternative positions participate. A logical atom site is identified
within its structure, model and author chain by author residue number, insertion
code and atom name. Different altlocs or residue names at that site do not
multiply the contact count.

An atom-site pair contributes once if any eligible position pair is within the
cutoff. This is a union of possible contacts, not an assertion that all
alternative conformations occur simultaneously. Contacts are not restricted to
equal altloc letters across chains.

Distance cutoffs are inclusive and applied before rounding. Detailed CSV emits
one minimum-distance witness per logical pair. Ties use residue label, original
residue name, atom name, altloc and coordinates in deterministic order. Only the
CSV distance is rounded to two decimal places. Insertion codes remain part of
the residue label, for example `10A:ALA`.

At the numerical cutoff boundary, inclusion uses an exact squared-distance
comparison of the shortest round-trip decimal representations of the parsed
coordinates and radius. This prevents ordinary decimal boundary contacts from
disappearing through floating-point arithmetic. A coordinate-scale guard of eight
floating-point ULPs only selects candidates for that comparison; it does not
increase the scientific cutoff. Pairs just outside remain excluded. Original CIF
number tokens with precision beyond the parsed floats are not reconstructed.
The same decision applies to counts and detailed witnesses at both radii.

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
contact selection. Shared whole chains can reuse measured pairs and atom rows.
Partial chains and copies use their own geometry. Each assembly selection uses
its own contact table, with model-qualified labels for numbered or all-model
selection. AlphaFold confidence filtering remains disabled. See the
[coordinate policy](network-semantics-decision.md).

Annotation sequences and displayed polymer lengths use observed residue records,
not the occupancy-filtered contact view. Missing residues are not reconstructed.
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
