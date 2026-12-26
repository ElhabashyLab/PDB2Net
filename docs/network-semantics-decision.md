# Network projections

Network outputs are projections of already annotated chains and filtered
[contacts](contact-semantics-decision.md). Their weights count atom-site pairs;
they are not affinity, normalized interface size or independent evidence counts.

## Supplied coordinates and model policy

Choose assemblies and models independently. The defaults are
`structure_assembly_policy: "auto"` and `structure_model_policy: "auto"`.

| Assembly choice | Coordinates |
| --- | --- |
| `auto` | Deposited assembly 1, otherwise the first listed definition. Use supplied coordinates for NMR, recognized remapped assemblies and files without definitions. |
| `asymmetric_unit` | Supplied coordinates, including any transformations already applied by the file producer. |
| An exact ID such as `"2"` | Only this assembly. IDs are local to the source entry. |
| `all` | One result per deposited assembly. Combined outputs are incompatible with this choice. |

For example, 8CTA contains 16 chains in the asymmetric unit and four chains
in each of four biological assemblies. By default only A–D contribute to its
network. Graph connectivity alone cannot identify the intended complex.
A deposited assembly is a structural interpretation. Individual edges remain
geometric contacts.

PDB REMARK 350 and mmCIF assembly generators determine membership and copies.
mmCIF uses label asym IDs before projection onto author chains. Operator
products act right to left as specified by the [wwPDB dictionary](https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Items/_pdbx_struct_assembly_gen.oper_expression.html).
A copied chain retains its original annotation key. Additional copies get
distinct labels and expose their source and operator in the chain graph.
For files with only the placeholder `XXXX`, the identity uses the expanded
file digest. A readable filename prefix does not establish a PDB or UniProt ID.

The default model policy `auto` uses the declared NMR representative from
[mmCIF](https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Items/_pdbx_nmr_representative.conformer_id.html)
or the equivalent [PDB REMARK 210](https://mmcif.wwpdb.org/docs/pdb_to_pdbx_correspondences.html).
Exactly one valid positive model number must identify a unique position.
Missing, malformed, conflicting or unmatched declarations fall back to
position 1. Other experimental methods use position 1.

Model positions start at 1 in file order. Use `first`, one quoted position,
or `all` for separate chain networks. An ensemble contains alternative
coordinate sets. No geometric edges cross models or assemblies. Both protein
projections require a single model. Combined chains may still connect
different inputs by identity when selecting all models of one assembly.
Original model numbers and any uniquely identified NMR representative are
recorded in the run summary. Explicit selections override the default. Models without usable chains can leave gaps in the output.

Missing explicit selections and malformed operations fail with diagnostics.
Assembly processing allows up to 256 definitions and 50,000 chain instances
per input. A complete single-model identity operation reuses the original
coordinates. Independent expansions can place up to 50 million atom positions
in total, with the same ceiling on any one expansion. Above 2 million placed
positions or 2 million theoretical pairs, Core processes copies on demand.
The distinct source selections for those copies must fit within 2 million
atom positions. Repeated copies of the same selection count once toward
this source limit.

Large expansions must fit within 2 million candidate chain pairs after
a conservative spatial check. Shared original chains contribute a pair
only once within a model and only if a requested view contains both chains.
Independently transformed groups are checked separately against the shared
budget. The spatial check never decides whether two atoms are in contact.

If a limit applies, choose a smaller assembly or the original coordinates.
Prepared analysis requires matching facts and a model choice compatible
with the automatic position.

## Four output views

| Output | Nodes and edges |
| --- | --- |
| Chain per structure | Supported retained chains, including unassigned and zero-contact chains; measured interchain contacts |
| Protein per structure | Assigned UniProt proteins plus their contacting nucleic-acid chains; summed contacts between distinct protein IDs or between a protein and a nucleic-acid chain |
| Combined chain | Components linked across input structures by shared UniProt identities, together with measured contacts and their connected chain neighbors |
| Combined protein | UniProt proteins from those linked chain components; summed protein–protein contacts between distinct IDs |

Protein aggregation merges chains sharing a UniProt accession. Contacts between
different chains with the same accession do not become self-loops. Unassigned
protein chains and their contacts remain available in chain outputs but do not
receive artificial UniProt nodes. A missing UniProt ID does not prevent contact
calculation when the molecule type is known; an unknown molecule type is not an
accepted interaction class.

Per-structure protein outputs include only nucleic-acid chains directly contacting
an assigned protein. Combined protein outputs contain no nucleic-acid nodes.
Sums may increase when additional similar structures are supplied and cannot
recover individual chain contributions without the chain networks.

### Partial SIFTS mappings

The UniProt ID labels the entire chain in protein projections, identity links
and the `UniProt_A` and `UniProt_B` columns of the contact CSV. A protein edge
counts contacts anywhere on the participating chains. Even a high-confidence
assignment can cover only part of a chain.

For example, the frozen SIFTS table maps chain E of 1AO7 to P01850 over PDB
sequence positions 117–245. In assembly 1, the 105 atom pairs with chain A
and 119 with chain C involve positions 30, 94 and 96–102 on E. Both protein
edges retain their weights, although every one of those contacts lies
outside the reported segment.

Raw and prepared runs flag partial mappings in chain and protein tooltips.
The `PARTIAL_SIFTS_MAPPING` warning identifies a gap in the sequence ranges
of the selected, unambiguous assignment. Core checks external `RES_BEG` and
`RES_END` or the best embedded segments for a single label chain. A trailing
gap requires a chain length from the PDB SEQRES FASTA header. Author residue
numbers and observed chain lengths use different conventions. Segment
boundaries alone cannot establish residue-level correspondence, and the
absence of a warning does not guarantee complete coverage.

## Identity links

Identity links connect chains sharing a UniProt accession across distinct input
structures. For each accession present in at least two structures, the exporter
uses a deterministic cross-structure spanning tree: all participating chains are
connected, no same-structure identity edge is added, and the group has `n - 1`
identity edges. Combined outputs are these linked components, not a union of
every input structure.

Combined protein names, source chains/files, annotation evidence and tooltips
come only from chains in that linked component. An isolated chain outside it
does not contribute metadata merely because it shares a UniProt accession with
one of its nodes. Per-structure protein metadata still aggregates all relevant
chains in that structure. Correcting output provenance requires regenerating
outputs, not rebuilding structural facts.

Identity edges have `interaction_type: "identity"` and contact count zero.
They do not represent measured distances between files. Ordinary contact edges
remain positive. The Python layout uses a separate historical attraction strength
for identity edges, so their displayed contact count does not control layout
strength. Live Cytoscape may calculate a different layout.

Store entries contain within-structure contacts. Identity links are generated
during export. All entries must satisfy the current complete store profile,
even though changing identity-edge presentation alone does not change stored
geometry.

## Verification

Tests check all four projections with hand-counted weights and fixed real
structure expectations. Identity checks verify permissible partners, connectivity,
zero weights and spanning-tree size independently of the production builder.
Examples are available in `docs/examples/q02_network_examples.py`; the maintained
test workflow and fixture sources are in [Development](development.md).
