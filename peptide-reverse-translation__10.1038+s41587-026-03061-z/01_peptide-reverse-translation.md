# Peptide reverse translation

Zheng et al., *Single-molecule peptide sequencing through reverse translation of peptides into DNA*, Nature Biotechnology (2026), [published article](https://doi.org/10.1038/s41587-026-03061-z).

## Inspected published scope

🟢 Published Nature HTML identity, abstract, data availability and change history; published Supplementary Information materials/synthesis and Fig.4,6,13–17/Table7; original Supplementary Table2 workbook selected whole orderings. The published main chemistry body is behind the subscription preview. This capped three-original pass supports a private partial preparation, not a complete reaction audit or public base-by-base schematic.

The 25 March 2026 change history states that the initially incomplete Peer review information section was amended in HTML/PDF. This is the actual stated amendment; no chemical correction or complete version equivalence is inferred. The published 18 March article and its supplements govern this scope; its superseded preprint was not read or merged.

## Positive chemistry and physical boundaries

🟢 Modified Edman degradation releases successive N-terminal amino acids carrying originating-peptide DNA information. Antibody-associated proximity extension converts their identity into PCR-amplifiable DNA reporters, which are sequenced. Peptides and antibodies are proteins, not nucleotide strings. The graph retains the bead-associated shortened peptide separately from each released DNA/amino-acid fraction over the four Fig.5 cycles.

🟢 Table7 Fig.5 identifies FWFWGGGX with N30 UMI, GGGGGGX carrier, anti-PTC-F tag4 (TAT), and anti-PTC-W tag2 (ATA). These are specific to Fig.5; the other Table7 experiments use different assignments. The whole antibody-primer DNA orderings ODN-S33/S31 retain their source orientation, rather than silently replacing them with the reported barcode orientation. Exact reporter/read orientation is unassembled. N30 is a peptide molecule identifier; the staggered forward-primer N windows are not assigned UMI meaning.

🟢 Table2 provides modified anchor, UMI barcode, biotinylated DNA sequencing primer, splint, carrier anchors/primer, antibody-associated primers, two staggered forward-primer orders per cycle, and reverse primer. Antibody protein and DNA components are exposed from the same prepared conjugate stock; the graph does not add free tag oligos as a substitute for conjugated antibodies. The module preserves all nineteen selected whole orders verbatim, including `c7` deazapurines, `2-O3PO`, DBCO, TCO, Sp18, amino linker and internal BiodT. The displayed DNA base projection does not remove those physical modifications from the source declaration. ODN-S29 retains the physical biotinylated dT nucleotide before its two Sp18 linkers and DNA body. Its separate displayed DNA tracts belong to the same covalent oligo; they do not imply free fragments or a direct dT-to-body phosphodiester bond. The nucleotide index and linker boundaries are structured chemical metadata and have a polymer-position regression. Original workbook fixtures independently check every selected whole ordering.

🟢 SI Fig.6 describes truncated extension and A-tailed products as well as released DNA-tagged amino acids. The graph does not assert complete conversion. SI Fig.16 establishes bead-immobilized DNA-barcoded PTC substrates and off-target proximity extension; its crosstalk control is not imported as the Fig.5 preparation recipe. Fig.4 disulfide-mediated analytical release and Fig.3 polymerase screens likewise remain controls, not substituted production conditions.

## Explicit limits

🟡 Full bead-attachment chemistry/occupancy, selected extension enzyme/dose/modified nucleotide mixture, complete antibody conjugates, physical mixing versus separate use of staggered primers, PCR allocations/formulations/packaging and reagent stock counts, final Illumina construction, index/read orientation and run lengths remain unassembled in this pass. Reporter aliquots and stock remainders are separate; unknown amounts are not represented as whole-stock transfer. The coarse combined reporter endpoint is explicitly opaque, not a claim that all source intermediates are physically pooled with equal volumes.

The publisher attachment index identifies MOESM2 as the Reporting Summary.
The file's opening page agrees with that identification. MOESM1 contains
the supplementary procedures and figures. The defining full Methods
remain unavailable in the cached subscription preview.

The combined reporter node is a logical collection awaiting an unresolved finishing interface. It does not assert physical mixing of cycle aliquots. No sequencing plan or library-readiness endpoint is invented from the abstract; source-positive preparation status refers to the inspected four-cycle reporter-generation evidence.


## Computational reporter boundaries

The [authors’ pinned processing code](https://github.com/whulwzheng-source/smPeptideSeq/blob/f649781a8674df6d3936496b3046f59ca2f708f0/C%2B%2B%20Code/src/batched_tbb.cpp#L97)
locates the UMI between two sequence motifs and reads the next three
bases after the second motif as the amino-acid reporter. It searches for
the second motif after at least 25 intervening bases and rejects UMI
intervals longer than 32 bases. That interval is a software acceptance
window. Table 7 still specifies the nominal N30 design, separately
from the staggered forward-primer windows. The code establishes positions
relative to the two motifs. Acquired read-cycle positions, complete
physical library geometry and sample indexes remain open.

## Local forward-primer contact

Published Supplementary Table 2 (MOESM3, ODN-S41 and ODN-S46–S53)
shows an 18-base terminal contact shared by all eight Fig. 5
forward-primer orders and complementary to the ODN-S41 barcode terminus.
The private schematic shows the cycle-one ODN-S46 arm against that local
interval on a reporter that retains its base sequence. The contact view
leaves reporter modifications unassigned and preserves the whole modified
ODN-S41 order separately. The staggered segments, reporter
occupancy, reverse contact and full paired product remain open. The
contact reference does not determine whether the alternate staggered
primers went into one reaction or separate aliquots.

## Archive identity

Single-molecule BioProject PRJNA1423337 is a project-level lead. Abbreviated stage and undetermined archive titles do not identify the selected Fig. 5 reporter library. No raw reads. [Official archive](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1423337)
