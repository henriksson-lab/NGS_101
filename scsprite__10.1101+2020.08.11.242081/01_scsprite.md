# scSPRITE — research notes

## Sources read

- 🟢 Authority: Arrastia et al., *Nature Biotechnology* 40:64–73 (2022), DOI
  [10.1038/s41587-021-00998-1](https://doi.org/10.1038/s41587-021-00998-1), PMC11588347 author
  manuscript JATS (text twin lines 147–207: crosslinking, nuclei preparation, in-nuclei barcoding,
  sonication, NHS coupling, spatial barcoding, library preparation, data generation, pipeline).
  Published supplements: MOESM1 Supplementary Notes (analysis notes), MOESM2 Reporting Summary,
  MOESM3 analysis tables — none carries library oligos or reaction conditions.
- The catalogue directory is named for the superseded preprint
  [10.1101/2020.08.11.242081](https://doi.org/10.1101/2020.08.11.242081); it is not used for active claims.

## Published reaction order (Methods)

🟢 Cells: 2 mM DSG 45 min RT, glycine; 1% formaldehyde 10 min RT, glycine. Lysis buffers #1/#2,
1.2× CutSmart, 0.3% SDS 37 °C 60 min, Triton X-100 quench 60 min. In-nuclei HpyCH4V digestion
(4 h 37 °C; blunt cutter at TGCA, chosen because it "eliminated the need to perform any additional
DNA strand repair steps"; mean 823 bp). NEBNext dA-Tailing Module (Klenow fragment) 37 °C 90 min.
Three in-nucleus split-pool ligations (2.4 µl of 45 µM tag per well; Instant Sticky-end Ligase
Master Mix + Quick Ligase Buffer + 1,2-propanediol; 20 °C 3 h; EDTA/EGTA stop; pool). 10 µm mesh
filtration; lysis buffer #3 washes; 1,500 nuclei withdrawn; Covaris M220 sonication 2 min. NHS
magnetic-bead coupling overnight 4 °C, Tris quench, RLT2+/M2 washes. Three on-bead ligations
(4.5 µM tags, 60 min). Proteinase K in MyK 60 °C overnight; Zymo Clean & Concentrator-5; Q5 Hot
Start + EvaGreen with 25 µM indexed Illumina primers, 14 cycles; 1% E-gel 300–1,000 bp excision;
Zymo gel purification. 🟢 Read 1 is trimmed to 100 bp before alignment (computational).

Model correction (2026-10-17): the graph previously had a generic "DNA end-repair" step; the
published Methods instead use blunt HpyCH4V digestion with no repair. The graph now follows the
Methods, including filtration, column cleanup and gel size selection.

## Molecular order

🟢 Intact permeabilized nuclei receive DPM, Odd and Even tags in three 96-well
split-pool ligations. These three parts identify a cell. Filtered nuclei are then lysed;
crosslinked chromatin complexes are sonicated, coupled to beads and receive Odd, Even and
Y-even tags in three more rounds. The complete six-part identifier defines a spatial
cluster while its first three parts still define the cell.

🟢 The published article specifies at least 120 bases of Read 1 and 95 of Read 2
for genomic and tag information. These are source-stated minima; a fixed
acquired cycle count is not assigned in this model. Biological tag order
is distinct from the author parser's READ2 pattern, Y–Even–Odd–Even–Odd–DPM. Only complete six-tag molecules were
retained by the published analysis.

## Protocol boundary

This is not bulk SPRITE with a cell label added afterward. The first barcoding phase is
performed while nuclei are intact, and the second phase occurs after selecting nuclei and
isolating spatial complexes. It therefore has its own page and source identity.

## Oligo source review

🟢 The preprint's Methods and published article specify the six-tag order as
DPM–Odd–Even–Odd–Even–Y-even. The first three tags identify a cell; all six
identify a spatial complex. The original 2018 SPRITE Supplementary Table S5,
recovered from the authors' Caltech archive, prints the complete DPM, Odd,
Even and Terminal oligos. The [scSPRITE author parser](https://github.com/caltech-bioinformatics-resource-center/Guttman_Ismagilov_Labs)
lists 96 read-barcode strings each for DPM, Odd, Even and Y; its 96 Y strings
exactly match the 2018 Table S5 Terminal Bottom barcode column. 🟡 A match in
read-barcode strings does not prove that scSPRITE used the 2018 full Terminal
duplex for its Y-even ligation. The scSPRITE-specific Y-even ordering oligo,
end geometry and exact library PCR primer pair remain unresolved.

🟢 The parser's Odd read strings are the Table S5 Odd Bottom barcodes without
their first base. Its Even strings are likewise the Table S5 Even Bottom
barcodes without the first base, although the 96 entries are ordered
differently in the two files. Its DPM strings are the reverse complements of
the Table S5 DPM Top eight-base barcodes followed by `TT`. These are read
parsing relationships, not evidence for a complete ligation-ready duplex.
The adjacent author parser configuration uses the same Y, Odd and Even read
strings but prepends a constant {{= len(scsprite.PARSER_PREFIX) }}-base motif to every DPM read string. The
author pipeline snapshot at commit
`2aeb96e7641fd90f1e7c00bab38f05a418977c7c` selects this second configuration
in `config.yaml`; its `Snakefile` forwards that setting to the barcode matcher.
That positively identifies the configuration in this code snapshot, without
assigning it to every historical library. The Java matcher consumes actual
input reads left to right; its matching order does not establish physical
ligation-adapter junctions or sequencing-primer sites.

## Corrected model boundary

The former endpoint helper added a TruSeq adapter shell, fixed 9/17-base tag
widths and computed read-cycle spans without a source-specific scSPRITE
amplicon declaration. Those were repository modelling assumptions. The endpoint
now shows genomic payload plus the logical six-part identifier with unspecified
physical lengths; the page retains the source-reported Read 1/2 minima and leaves
sequencing-primer sites and exact cycle coordinates unresolved. This does not
claim that a physical oligo or primer is absent from published sources.

The earlier audit text called the alternate parser prefix 17 bases. Direct
comparison of the original configurations shows the prefix
`{{= scsprite.PARSER_PREFIX }}` has {{= len(scsprite.PARSER_PREFIX) }} bases.
This is a repository counting correction, not a publication discrepancy.

## Linked author pipeline and layout figure

🟢 The original article's Code Availability links the author repository. At the
pinned commit above, `config.yaml` selects `config_dpm6_y-stag_scSPRITE2.txt`
and trims Read 1 to 100 bases before alignment. `Snakefile` passes the selected
configuration and paired input reads directly to the barcode-identification
program. `BarcodeIdentification.java`, `checkRead` and `checkReadForTag`,
consumes the selected input read left to right while matching the supplied
patterns. These are analysis declarations rather than ordered oligo designs.

🟢 The embedded `images/tag_layout.png` depicts Read 1 pointing through DPM
into DNA and Read 2 pointing toward a chain labeled DPM reverse complement,
Odd, Even, Odd and Y. This is a five-part identifier illustration within the
reused pipeline; the article instead specifies a six-part scSPRITE identifier
and explicitly assigns DPM to Read 1 and the remaining five tags to Read 2
(Methods, “scSPRITE data generation” and “Sequencing analysis pipeline”).
The page follows that explicit scSPRITE method. The generic embedded image
is not used to infer an extra physical adapter or omit a scSPRITE tag. The
figure's historical experimental scope is not established by its location
in the repository.

The README describes this folder as work in progress. Downstream alignment,
cluster, contact-map and cell-selection settings in `config.yaml` operate on
identified reads and do not establish additional library oligos. The
new original pipeline files and figure have two independently attributed
readings in the source review. A fresh independent linked-inventory closure
is still pending; no publication-absence claim is accepted.

## Local ligation audit

The published Methods, “In-nuclei DNA barcoding” and
“Spatial barcoding/complex-specific barcoding” (PMC11588347 text lines
157–185), establish the sequence of operations and cite the original SPRITE
tags. The representative Plate6-A1/DPM6bot1, Odd2Top1/Odd2Bo1 and
Even2Top1/Even2Bo1 ordering rows in SPRITE Supplementary Table S5 establish
the tips. The authors’ 2018 SPRITE guide §3.1–3.2 establishes end orientation
and the DPM 3′ spacer. The guide prose calls the genomic dA end 5′, while its
diagram and ligation description place the DPM dT at 3′. For scSPRITE the
published Methods specify the dA-tailing reaction. The local view uses 3′
genomic dA inferred from that reaction and the complementary DPM 3′ dT.
The site checks pair those bases and the complementary seven-base tips
at the DPM→Odd, Odd→Even and Even→Odd joins. Selected single-strand product
windows mark the derived bonds. The DPM spacer blocks the opposing bond
at DPM→Odd.

The 2018 guide describes two classes of terminal tag and draws the one
that joins Odd (§3.3). The scSPRITE Y-even read strings identify a barcode
set. The final ligation shows the representative Odd–Even product from
the preceding round beside the named Y-even stock. The physical Y-even
ordering strands, sealed junction and library PCR sites remain open.

## PCR contact on the inherited DPM reference

The scSPRITE library Methods names indexed Illumina primers. The original SPRITE design guide (§3.1 and §3.4) identifies its first primer's site on the DPM adapter. The companion diagram checks the 21-base pairing of that primer on the DPM Plate 6 A1 top strand printed in original SPRITE Table S5 and shows the strand's terminal C3 spacer. It represents the inherited DPM reference. The physical scSPRITE PCR pair, initial copies, final Y-even ordering strand and sequencing landings remain unresolved.

The final ligation now shows the exposed 5′-phosphorylated distal tip of
the representative Even2Bo1 strand from SPRITE Table S5. The 2018 SPRITE
guide §3.2 establishes the overhang orientation. Its §3.3 describes
separate terminal tags that accept Odd and Even, and the drawing shows
the Odd-compatible version. The Y-even ordering strands and sealed
junction remain open. After the final round, the scSPRITE Methods
specify stopping and pooling the reactions, washing the beads, and
resuspending the tagged complexes in MyK before reversing crosslinks.
The schematic shows that physical handoff.
[Published scSPRITE Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11588347/)
[Original SPRITE protocol](https://doi.org/10.1016/j.cell.2018.05.024)


## Later SPRITE guide and the Y-even boundary

The later SPRITE protocol describes separate terminal adaptors designed to
pair with the bottom-strand 5′ overhang of either Odd or Even. This
supports the design principle behind the representative distal Even end
above. The guide illustrates a bulk SPRITE run that ends after Odd and
describes length-variable terminal tags. Its bulk reaction does not
identify the ordered Y-even strands used in the published six-round
scSPRITE workflow. The scSPRITE author parser identifies read motifs,
while the original study’s spatial-barcoding Methods identify the stock
by name. The exact study stock and sealed junction remain open.
[Later SPRITE protocol, adaptor design and Fig. 2](https://doi.org/10.1038/s41596-021-00633-y)
[scSPRITE spatial-barcoding Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11588347/)

## NHS bead preparation, coupling and quench

The published NHS bead coupling Methods specify preparing the magnetic beads
with HCl and PBS washes, then resuspending them in PBS/SDS before coupling
the released complexes. The graph follows covalent coupling, magnetic
removal of the coupling flow-through, Tris quenching of residual NHS groups
and the RLT2+/M2 washes. Only the washed bead-associated material continues
to the spatial barcode ligations. The coupled proteins and site occupancy,
and the molecular composition of the discarded liquids, remain open.

The sequencing-library Methods place EvaGreen and Q5 master mix in the 14-cycle amplification. Qubit and TapeStation assess separate aliquots. Their concentration and fragment-size measurements yield an analytical molarity estimate used to estimate the number of unique library molecules. The retained library goes to the reported paired-end run. Read 1 supplies the DPM and genomic information, and Read 2 supplies the other five tags.

## Source follow-up

The published scSPRITE Library preparation Methods (PMC11588347 JATS line 189) specify fourfold dilution of amplified libraries before running the E-gel. Library DNA now passes through an explicit concentration adjustment before preparative selection and recovery. Dilution volumes are open.


Library preparation now shows transfer of the reversal liquid from magnet-held beads, a separate water rinse, and recombination of liquids from the same tube before column purification. The recovered material retains the six-tag DNA class with its unresolved terminal junction.

The practical PCR product view separates a representative six-tag
duplex from original template and off-size classes. The 300–1,000 bp
gel selection carries the representative duplex into the column eluate,
QC transfer and sequencing input. The older SPRITE primer check remains
a conditional comparison while the study-specific index-PCR sites and
individual molecular recoveries are unresolved.

## Carrying the nuclear tags into the spatial rounds

The retained-route diagrams follow the same three nuclear tag intervals
through selection, sonication and bead coupling. The two on-bead internal
tag ligations extend that strand toward its 5′ end. The examples use
SPRITE Table S5 bottom orders DPM6bot1, Odd2Bo1 and Even2Bo1, the cited July
2018 SPRITE guide and the scSPRITE Methods. The drawn strand follows a
selected barcode-bearing genomic interval after sonication. The
DPM–genomic junction, full Y-even ordering strand and sequencing and PCR
contacts remain open.
[Published scSPRITE Methods](https://doi.org/10.1038/s41587-021-00998-1) · [SPRITE predecessor](https://doi.org/10.1016/j.cell.2018.05.024)
