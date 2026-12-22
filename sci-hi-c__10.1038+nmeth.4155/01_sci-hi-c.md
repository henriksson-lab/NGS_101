# sci-Hi-C

## 1. What it is

Ramani et al.'s combinatorial-indexing Hi-C method, in which the intersection of two plate barcodes identifies a nucleus without physical isolation into one well at the start.

## 2. Sources and evidence

- 🟢 Ramani et al., *Nature Methods* 2017, DOI [10.1038/nmeth.4155](https://doi.org/10.1038/nmeth.4155); full text [PMC5330809](https://pmc.ncbi.nlm.nih.gov/articles/PMC5330809/).
- 🟢 DpnII-digested nuclei receive biotinylated indexed bridge adaptors in the first 96-well plate.
- 🟢 Nuclei are pooled, proximity-ligated, redistributed, and receive a second index through custom Illumina Y adaptors before streptavidin enrichment and PCR.
- 🟢 The detailed Supplementary Methods, steps 6–12 (`nmeth.4155_41592_2017_BFnmeth4155_MOESM254_ESM.pdf.txt`, lines 585–761), reverse-crosslink after second-well dilution, clean with AMPure, digest with **MseI + HaeIII** in the wells, end-repair, dA-tail, ligate the indexed Y adaptors, then pool and perform biotin pull-down.
- 🟡 The main-text overview (`nmeth.4155_PMC5330809.xml.txt`, line 62) instead lists pooling, streptavidin purification, then restriction digestion. That order conflicts with the detailed steps. The public graph follows the Supplementary Methods and its page states both source locations; whether the overview compresses or reverses the actual laboratory order is unresolved.
- 🟢 Supplementary Data print the bridge-adapter oligos and all 96 Y-adapter pairs. The
  model uses A1 representatives for both rounds: BC1 `GAGCTCGA` in the
  `GATC–BC1–GAATT` biotinylated bridge strand, and BC2 `TGACCTTG` in the SeqShort HI/LO
  Y adapter. The published internal biotin-dT, 5′ phosphate, terminal phosphorothioate,
  DpnII-compatible end, EcoRI overhang and dA/dT ligation end are retained.

## 3. Distinguishing chemistry

The first barcode is internal to the contact molecule. BC2 is the first eight bases of
both genomic reads (followed by three fixed bases), not an Illumina index read. Both
barcode rounds are required, so they are never collapsed into a generic dual-index library.

## 4. Bounded source pass — 2026-10-17

Read published article archived manuscript PMC5330809 JATS overview60–64,
Online Methods86–122 (fixation, sciHi-C, barcode design, processing). Read
published Springer supplement `MOESM254_ESM.pdf.txt` protocol sections2–5
(text435–590), amplification/cleanup and primer table755–846; inspected
rendered original PDF p22 to verify the reverse-primer text. Read published
Supplementary Spreadsheet1 representative bridge rows3/101 and Y-adapter
rows198/294, with worksheet headings. The manifest identifies the workbook
as the publisher/PMC duplicate. The superseded 065052 preprint was excluded.
Ran the bundle scraper; used hits were checked at original passages.

🟢 Supplementary protocol section4 requires PNK phosphorylation after pooling
and washing the first indexed nuclei and before in-situ ligation. The graph
now includes that step, names the T4 ligases and KAPA Hi-Fi PCR mix, and
records two 250-base reads from protocol13.10 and the main overview. BC2's
opposite-end feature no longer includes the adjacent fixed CGT-derived bases.

🟢 The final amplification uses Illumina F
`AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT`
and Barcoded Illumina R
`CAAGCAGAAGACGGCATACGAGAT[10 bp barcode]TGACTGGAGTTCAGACGTGTGCT`.
The ten-base PCR barcode is separate from BC1 and BC2; its placeholder is
now represented as a sample index. No acquired index read is inferred from
its presence. The graph gives Illumina F its source-derived exact input state.

🟢/🟡 Right-arm PCR junction (2026-12-20 pass). The printed Barcoded Illumina R
3′ arm `TGACTGGAGTTCAGACGTGTGCT` (rendered supplement p22) is the reverse
complement of the SeqShort_BC1_LO interval `AGCACACGTCTGAACTCCAGTCA`
(Supplementary Spreadsheet 1); the LO 3′-terminal C has no partner in the
primer. The model now uses this printed pair directly: the PCR product carries
the LO sequence `{{= scihic.R2_ARM_FROM_PRIMER }}` immediately before the
ten-base PCR barcode, and the graph checks both primer contacts (13 bases of
Illumina F on the LO stem, 23 bases of Barcoded Illumina R on the LO tail). A
standard TruSeq Read 2 primer lands with its 5′-terminal G unpaired. This is a
difference from the canonical TruSeq index-adapter arm, not a conflict between
two sources; whether the authors intended a `GTGACTGG...` arm is not stated,
so it is not entered in the published-discrepancy register. The individual
ten-base PCR barcodes are not printed in the article, supplement or workbook
(sheets checked: bridge forward/reverse and Illumina Y adaptor), and no index
read is reported. The main-overview versus detailed-protocol digestion-order
conflict is now a graph `SourceDiscrepancy` and appears in the central register.

Deferred: protocol sections6–12 outside this pass; complete barcode families
and author code barcode-list originals; Protocol Exchange identity/version and
predecessor/vendor originals; internal biotin geometry and phosphorylation
propagation; carrier plasmid, wash and final recovery/QC states; sample-specific ten-base index members/acquisition. This is one
capped pass, not complete molecular validation or accepted source absence.

## Conserved ligating ends across the two index families

The published supplementary protocol, steps 2–3 and 9–11, identifies the
DpnII and dA-tailed substrates. Supplementary Spreadsheet 1 contains 96 pairs
of bridge oligos and 96 pairs of Y-adapter oligos. The written paired cores and
ligating tips were checked for every pair in the three oligo sheets. All MKVII
bridges have the same 5′ GATC tip, and all SeqShort HI strands end in 3′ dT.
The model pairs each conserved tip to its corresponding recipient and shows
A1 as the complete adapter example. It leaves individual barcode sequences
outside the cropped view. The downstream PCR-arm discrepancy discussed
above remains open.

The published supplementary protocol, steps 13.1–13.10, performs three
library PCR reactions, pools their products, and repeatedly cleans the
pool with AMPure before final EB elution. The graph follows one modeled
PCR product and the other two contributions into the purified sequencing
pool. The right-arm primer junction now follows the printed oligos (see above); QC allocation remains open.
[Published supplementary protocol](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnmeth.4155/MediaObjects/41592_2017_BFnmeth4155_MOESM254_ESM.pdf)

### Purification before library PCR

Supplementary Protocol §§12.1–12.16 collects the second-round wells by
column, precipitates the twelve pools separately, and combines the
recovered pellets before AMPure cleanup. The cleaned DNA then binds
M-280 streptavidin beads, which are washed and resuspended in EB.
Section 13.1 identifies those beads as the PCR input. The workflow
follows the pellet and bead fractions while accounting for the removed
precipitation, AMPure and streptavidin liquids.
[Published supplementary protocol](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnmeth.4155/MediaObjects/41592_2017_BFnmeth4155_MOESM254_ESM.pdf)

Section 14 describes a separate aliquot for EcoRI-HF digestion and a no-enzyme control. Both are compared on a 6% TBE-PAGE gel. The diagram keeps this cleavage and comparison off the pooled sequencing path. [Published supplementary protocol, §14](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnmeth.4155/MediaObjects/41592_2017_BFnmeth4155_MOESM254_ESM.pdf)
