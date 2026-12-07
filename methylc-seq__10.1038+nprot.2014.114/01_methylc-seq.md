# MethylC-seq / conventional WGBS — research notes

## 1. What it is

MethylC-seq is ligation-first whole-genome bisulfite sequencing: completed, protected
adapter-tagged genomic fragments undergo sodium-bisulfite conversion and limited PCR.

## 2. Sources read

- 🟢 Urich et al. 2015, DOI [10.1038/nprot.2014.114](https://doi.org/10.1038/nprot.2014.114),
  complete protocol text (PMC4465251).
- 🟢 Bioo Scientific / NEXTflex product documentation for Bisulfite-Seq Barcodes,
  including the single 6-nt index architecture and matching PCR-primer sequences.
- 🟢 Illumina Adapter Sequences, document 1000000002694, for the canonical sequencing
  primer sequences used to identify the compatible sites computationally.

## 3. Molecular order

🟢 Genomic DNA is sonicated to about 200 bp, end-repaired and 5′ phosphorylated, given 3′
dAMP overhangs, and ligated to adapters in which every cytosine is methylated. 🟢 The
library is denatured; bisulfite converts unprotected C to U and leaves 5mC as C. The two
converted strands are no longer complementary. A uracil-tolerant polymerase restores a
duplex library during limited PCR.

## 4. Evidence boundary

🟢 The protocol specifies **NEXTflex Bisulfite-Seq Barcodes–12, Bioo Scientific cat.
no. 511912**, including the corresponding PCR primers. The product is a methylated,
single-index Illumina library with a 6-nt i7 barcode. Its final construct contains the
standard TruSeq-compatible Read 1, Index 1 and Read 2 primer sites; it has no i5 index.

The vendor name matters here: the amplification oligos were the matching **NEXTflex PCR
primers**, not an Illumina-branded TruSeq kit. At the sequence/flow-cell level, however,
the resulting endpoint uses the ordinary TruSeq primer geometry, so standard TruSeq
sequencing primers are the correct ones to draw.

## Bounded curation round 2 (2026-10-16)

Inspected: Original PMC4465251 JATS326–381, Steps31–37.

Named KAPA HiFi uracil+ and four-cycle library PCR. Source confirms adapter ligation before conversion and two cleanups of ligated DNA; current graph summarizes those recoveries.

Deferred: Earlier exact adapter-table evidence and vendor NEXTflex originals; full source steps outside inspected PCR/conversion section; read/index acquisition. This capped pass does not establish a complete source review or publication-wide absence.

## Bounded NEXTflex ligation review — 2026-12-03

The original Fig. 1 and ligation steps specify a paired DNA insert with
opposite 3′ dA tails and methylated Y adapters. The historical Bioo
Bisulfite-Seq manual, printed pp. 7–8 Step D1, gives the same adapter
ligation step for 511911 and 511912. Aligning the printed 511911 examples
in Appendix A, p. 25, leaves a single 3′ dT at the ligating end. This
supports an inferred 3′ dT donor end for the 511912 workflow, alongside
the source-defined insert end. The ligated drawing marks both local
junctions and leaves the adapter arms schematic. The exact 511912 lot,
full adapter order, and terminal chemical modifications remain unresolved.
[Original protocol](https://pmc.ncbi.nlm.nih.gov/articles/PMC4465251/)
[Historical Bioo manual](https://search.cosmobio.co.jp/cosmo_search_p/search_gate2/docs/BIO_/511911.20120924.pdf)

## Adapter-ligation cleanup and conversion allocation

Procedure steps 28–34 dilute the ligation, recover adapter-ligated DNA
through two separate AMPure XP cleanups, then measure concentration on a
1 µL Qubit aliquot. The final eluate from the cleanup is the stock from
which DNA is selected for conversion, up to 450 ng or 20 µL, whichever is
less. The concentration measurement informs the allocation and the spent
assay material remains outside the library. Each cleanup has its own
excluded fraction. Exact material retained by fragment class and any
untransferred library stock remain unassigned.

### Final purification and Qubit allocation

The defining procedure (Steps 38–41) uses a 1:1 AMPure XP cleanup after
library PCR, washes the retained beads and elutes the library in 16 µL
of Tris-Cl. It then reserves 1 µL of eluate for Qubit. The schematic
follows the indexed DNA through bead recovery and elution, then carries
the remaining library into sequencing. Exact recovery of individual
library molecules remains unassigned.

The representative PCR library carries the insert-derived dA from the converted
ligation junction into the read-facing adapter interval. The commercial
primer footprints and exact occupied index membership remain open.
