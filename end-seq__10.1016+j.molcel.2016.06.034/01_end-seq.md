# END-seq — research notes

## Sources read

- 🟢 Canela et al. 2016, DOI [10.1016/j.molcel.2016.06.034](https://doi.org/10.1016/j.molcel.2016.06.034), PMC6299834, main text and Experimental Procedures.
- 🟢 Publisher Fig. 1A confirms both hairpin ligations, the biotin capture
  before distal end repair, and sequencing from the proximal end. The figure
  gives no individual reagents for the first in-plug end repair. [Original figure](https://ars.els-cdn.com/content/image/1-s2.0-S1097276516302921-gr1_lrg.jpg)
- 🟢 The recovered Cell Press Supplemental Information includes the Supplemental
  Experimental Procedures, Figs. S1–S7 and legends for Tables S1–S5. The
  relevant methods concern sample characterization and analysis after mapping.
  Final library oligo orders and index acquisition remain open. [Publisher supplement](https://ars.els-cdn.com/content/image/1-s2.0-S1097276516302921-mmc1.pdf)

## Molecular order

🟢 Cells are embedded in agarose before deproteinization. Native DNA ends are blunted,
dA-tailed and ligated in-plug to a biotinylated, USER-openable hairpin bearing the P5
side. DNA is recovered, sonicated to 150–200 bp and captured on streptavidin. The new
sonication end is repaired, dA-tailed and ligated to the P7 hairpin. USER opens both
hairpins. TruSeq index PCR makes the sequencing library, and the Methods report
PicoGreen or qPCR quantification before sequencing. Read 1 begins at the first
base of the blunted DSB end.

## Oligos

🟢 The Methods print both ordered hairpins, including 5-prime phosphate, the two
biotin-dT residues in adaptor 1 and terminal phosphorothioate bonds. The Python model
stores the base strings and biotin-dT coordinates; the page keeps the chemical
modifications in the research boundary rather than pretending they are ordinary bases.

The source-printed adaptor 1 is
`5′-Phos-GATCGGAAGAGCGTCGTGTAGGGAAAGAGTGUU[Biotin-dT]U[Biotin-dT]UUACACTCTTTCCCTACACGACGCTCTTCCGATC*T-3′`;
adaptor 2 is
`5′-Phos-GATCGGAAGAGCACACGTCUUUUUUUUAGACGTGTGCTCTTCCGATC*T-3′`.
Here `U` is the USER-cleavable deoxyuridine and `*` marks the terminal
phosphorothioate bond. Both have a 3′-T overhang for ligation to dA-tailed DNA.
The source names TruSeq index adapters for amplification but does not identify
the particular index oligo used in each library. The paper's control input
libraries use universal adapters in a separate branch; these do not replace the
END-seq hairpins.

## Source-supported PCR model

The 2016 paper reports USER digestion followed by 16 cycles of PCR with TruSeq
index adapters. The later study from the same authors gives both barcoded
TruSeq primer orders in its END-seq Methods and refers back to the original
method. The 2021 detailed protocol also shows two primer-added barcode windows
and a 16-cycle PCR after USER. The diagram applies the later, compatible
constant primer sequences as an inference for the original finishing route.
The 2021 protocol prints a variant adaptor 2. The graph retains the original
2016 hairpins. [2019 END-seq follow-up](https://pmc.ncbi.nlm.nih.gov/articles/PMC8170508/) ·
[2021 author's protocol, Table 1 and §3.5](https://ccr.cancer.gov/sites/default/files/2021-07/END-seq%20Protocol.pdf#page=7)

The later Methods reports these families. The bracketed windows carry the
study's sample indexes and the asterisks mark terminal phosphorothioate bonds.

- p5: `AATGATACGGCGACCACCGAGATCTACAC[i5]ACACTCTTTCCCTACACGACGCTCTTCCGATC*T`
- p7: `CAAGCAGAAGACGGCATACGAGA[i7]GTGACTGGAGTTCAGACGTGTGCTCTTCCGATC*T`

Each primer’s terminal T pairs to the adjacent dA on the founding template,
and the rest of the 3′ footprint pairs to the opposite USER-retained arm.
Reciprocal copying accounts for both final ends. The later paper's p7 string
and barcode-length description disagree, so the diagram uses an
unknown-length window. Original run-specific primer orders, index members and
index acquisition settings remain open. The genomic read starts after the proximal
adapter, leaving its outer flow-cell arm outside that read. The recovered supplement
adds downstream analysis context. The publisher PDF typography of the modified
orders was compared with the author manuscript on 2026-12-20 (section below).

## Interpretation boundary

🟢 End repair means END-seq maps the processed boundary but does not retain the original
overhang sequence or chemistry. Read 1 begins at the processed break boundary.
The compatible PCR model accounts for the two outer ends and leaves the
run-specific index values open.

## Bounded primary-source check (2026-10-16)

Inspected: Original PMC6299834 JATS152–164, especially159,161.

Added source-written modified hairpins, GELase plug recovery, 16-cycle END-seq PCR and alternative 50/75-base single-end runs. Canonical outer library is inferred; index acquisition unassigned. USER fragments remain unresolved rather than presumed discarded.

Deferred: Original NIHMS998981 Supplement1 PDF and Supplement2–6 tables; cited BLESS method; exact index assignment. This is a capped check, not a full source audit or confirmation of missing information.

## Source-owned validation migration (2026-10-18)

One original was re-read: defining PMC6299834 JATS Results61 and Experimental
Procedures159–161 (source hairpins/modifications, recovery, distal enzymes,
USER-before-PCR,16cycles and alternative50/75base single-end runs). Mandatory
bundle-scraper hits were verified directly. The adapter1 bracketed `[Biotin-dT]`
notation splits the scraper’s whole-strand extraction; a documented exemption is
paired with direct full modified-sequence and biotin-position transcription tests.
No supplement, Figure1A original, exact index-primer sheet or further vendor
revision was followed in this bounded pass.

The local endpoint now derives the retained adaptor1 Read1 arm and adaptor2 arm
from the actual source hairpins after USER, with PCR-added outer/index ends
unassigned. No generic dual-index TruSeq shell, eight-position index defaults or
arbitrary42-position insert remains. The Read1 reference exactly matches the
retained source adaptor1 arm. Actual physical sequencing reagent, index architecture,
member/width and acquired index cycles remain unassigned;50base HiSeq2500 and75base
NextSeq500 are source alternative runs.

Both modified hairpin inputs and their known folded stem relations are explicit.
Each ligation geometry uses the actual dA-prepared preceding material. PCR uses
actual USER-opened retained-arm DNA, with its complete complementary ends and
physical PCR primers unresolved, rather than the expected final product. Distal
T4DNApolymerase/Klenow/PNK, Klenow-exo-minus tailing, QuickLigation,150–200bp Covaris
and MyOneC1 enrichment labels follow the original. The in-plug repair and
dA-tailing steps are now confirmed in publisher Fig. 1A. Their individual
enzyme identities remain open.
USER loop products retain an unresolved physical fate; cleavage is not a discard.

Legacy fallback workflow and source-selecting `end_capture` drawing shortcuts were
removed; the explicit-parameter `UserHairpin` record remains a neutral container.
This pass does not accept absence claims or constitute a full chemistry review.

## Paired USER-opened DNA

The two reported hairpins retain opposite arms after USER opens their
uridine-containing loops. Pairing those arms on the end-prepared genomic
duplex locates the four adapter–insert bonds and both dA junctions in the
representative precursor. Those strands and the dA junctions support the candidate
PCR primer footprints described above. [USER enzyme mechanism](https://www.neb.com/en-us/products/m5505-user-enzyme)

## Duplex geometry at the two prepared ends

Figure 1A and the Experimental Procedures put blunting and dA tailing
before the proximal hairpin ligation. The same source describes distal
end repair and dA tailing after streptavidin capture. Both preparation
stages now show a paired genomic region, with a flush end after repair
and a single 3′ dA overhang at the ligation-ready end. The opposing
end lies outside each regional view. Figure 1A gives the order and
geometry of the proximal preparation, while individual in-plug enzyme
assignments remain open for the 2016 preparation.
[Published article, Figure 1A and Experimental Procedures](https://ccr.cancer.gov/sites/default/files/2021-07/Mol%20Cell%20END-seq%20Paper.pdf)

## (2026-12-20) recovered source: publisher version of record, p. 909

Read: the Cell Press version-of-record PDF (Molecular Cell 63, 898–911; cached as
`1-s2.0-S1097276516302921-mmc7.pdf`, 30 pp), PDF page 13 = printed p. 909,
Experimental Procedures "END-Seq", left column. The page was rendered at 400 dpi and
compared character by character with the PDF word boxes and PMC6299834 JATS line 159.

- 🟢 Printed adaptor 1 (line breaks unhyphenated, shown here as `/`):
  `5′-Phos-GATCGGAA / GAGCGTCGTGTAGGGAAAGAGTGUU[Biotin-dT]U[Biotin-dT]UUACACTCTTT / CCCTACACGACGCTCTTCCGATC*T-3′ [*phosphorothioate bond]`.
- 🟢 Printed adaptor 2:
  `5′-Phos-GATCGGAAGAGCACACGTCUUUUUUU / UAGACGTGTGCTCTTCCGATC*T-3′ [*phosphorothioate bond]`.
- 🟢 The printed letters agree exactly with the author manuscript and with the model
  strings: the 5′ phosphate (`Phos`), two biotin-dT at zero-based positions 33 and 35 of
  adaptor 1, eight consecutive U in adaptor 2 and one phosphorothioate bond before the
  3′-terminal T of each hairpin. No other modification is printed.
- 🟡 The text representations differ only by extraction artefacts. The PDF text layer
  renders the prime as `0` (`50 -Phos`, `-30`), and the JATS carries a line-wrap space
  inside `CTCTTT CCC`. Neither is a published discrepancy, and the model is unchanged.
- 🟢 The same page repeats the in-plug blunting and A-tailing without naming enzymes.
  It also gives the distal T4 DNA polymerase, Klenow and T4 PNK repair, Klenow exo−
  tailing, NEB Quick ligation, USER opening, 16-cycle TruSeq index PCR and HiSeq2500
  50 bp or NextSeq500 75 bp single-end runs. These agree with the current graph.

Still open: in-plug enzyme identities, the exact TruSeq index primers and members used
per library, and index acquisition. The gated NIHMS998981 supplements 2–6 remain unread.
