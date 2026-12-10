# scG2P: associated-manuscript RNA/DNA co-capture

Defining DOI10.1158/2159-8290.CD-24-0853, *Genotype-to-Phenotype Mapping of Somatic Clonal Mosaicism via Single-Cell Co-Capture of DNA Mutations and mRNA Transcripts*. Current source is NIHMS2135808/PMC12874418.1, an associated author manuscript. Its body is not verified equivalent to the final published article. Registration year is not recipe-version equivalence.

🟢 Methods189–217 defines a physical preparation beyond changing a mutation panel: first Tapestri v2 encapsulation carries lysis/targeted reverse transcription; second encapsulation adds shared cell barcodes and targeted DNA/RNA amplification. RNA targets cross exon junctions; RNA-derived and genomic-DNA amplicons are then enriched into distinct fractions using a biotinylated handle probe.

🟢 RNA forward handle: `GTACTCGCAGTAGTC`; reverse handle: `GTGATACACGACTATGAGCGCTA`. These are partial primer handles, not complete target primers. Whole capture oligo is `/5BioTinTEG/GTGATACACGACTATGAGCGCTA/3C6/`; literal terminal chemistry is retained. A local reverse-complement binding candidate is inferred from primer-handle incorporation, not a complete amplicon proof. SourceResults105 explicitly states noUMIs.

🟢 Original cell/nucleus wash stock already contains1%BSA with DPBS/RNaseinhibitor/DTT; this is co-present input carrier, not a new BSA addition. First-emulsion stocks include10U/ulSSIV,0.5mM EACH dNTP,14.6uM RNA reverse pool, ProteinaseK0.04mg/ml plus stated buffer/detergent. Incubation50°C60min/80°C10min precedes second encapsulation/UVbarcode-primer release and10+12target-PCRcycles. Repeated paragraphs205/207 describe the same second encapsulation, not two repetitions. Emulsion break uses15ul extraction agent; cleanup enzyme37°C60min; two0.72xAMPure cleanups follow.

🟢 Capture oligo0.7uM is annealed99°C5min→ice5min; M270streptavidin capture30minRT separates fractions. Here 'RNA fraction' means RNA-derived DNA amplicons, not an RNA polymer fraction. The source prints10MTris-HCl in binding buffer; this literal is preserved without an asserted correction. DNA fraction gets0.72xcleanup. Each entire recovered fraction enters its own15cycle indexPCR with LibraryMix/kitDNA or customRNAindices. Both are sequenced paired150bp onNovaSeq6000; unreported pooling is not invented.

🟡 Kit molecular components, full target/index primers, barcode identities, whole products/read landings and final-version equivalence remain unassembled. Actual supplemental workbook link is gated/TDM; no claim of sequence absence follows. Companion bulkRNA/Visium/PTA workflows remain separate.

## Selected sources and review scope

- 2159-8290.CD-24-0853_PMC12874418.xml: Associated NIHMS2135808/PMC12874418.1 Methods189–217/Results97/105; author-manuscript identity explicitly retained, final-body equivalence unverified.

This capped pass is not a complete source, linked-information, chemistry or absence audit.


The private RNA-derived library preview now draws the biotin probe paired
to a representative copied handle before magnetic separation. It carries
that local duplex into the bead-bound fraction. The complementary segment
is inferred from the source handle, and the drawing represents one local
contact within the mixed PCR preparation. Complete target and indexing
sequences remain open.

## Separate indexing PCRs and paired-end sequencing

The associated author manuscript (PMC12874418, Methods lines 213–217)
places each entire recovered fraction into its own library PCR. The
private graph retains the cleaned genomic-DNA fraction with Mission Bio
kit indexes and the captured RNA-derived DNA fraction with custom index
primers. Both reactions use Mission Bio Library Mix and run for 15 cycles.
Each sequencing plan records 150 bases in both reads on the reported
NovaSeq 6000 run. Complete index primer stocks and binding sites on the
two precursors remain unassigned.
[Associated author manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC12874418/)

## Host RNA read handling

The associated manuscript’s “RNA Sequencing Reads Filtering” and patient
RNA analysis sections describe a fragment-level computational criterion.
Either acquired mate may provide evidence of an exon–exon junction for
inclusion in the corrected RNA counts. The model keeps this after paired-end
acquisition and leaves the physical primer and index geometry unresolved.
The linked supplementary workbook remained inaccessible through the
PMC routes checked here. No reads were sampled.
[Associated author manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC12874418/)


## RNA-derived DNA captured in the cell-line mixture

The recovered mixed PCR products carry defined RNA-primer handles. The
private preview follows the primer-bounded interval of a representative
RNA-derived duplex. The printed biotinylated probe matches the reverse
primer handle, so the supported contact is with its copied complement on
one strand of that duplex. This contact and the retained local interval
are inferred from the associated manuscript’s “RNA panel design” and
“scG2P RNA+DNA protocol” sections. The exact target interval, outer
sequences, cell barcode placement and index-primer contacts remain open.
The separate genomic DNA library comes from the capture supernatant.
[Associated author manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC12874418/)

The final published Methods remain
unverified. The EGA study lists controlled sequencing datasets. Those
records do not yield an open, matched estimate of the stored mate lengths
for the illustrated cell-line mixture. The preview uses the associated
manuscript’s reported 150 bases per mate on NovaSeq 6000.
[EGA study](https://www.ega-archive.org/studies/EGAS50000001429)

## Recovered NIHMS supplementary workbook

The associated NIHMS2135808 workbook contains 14 numbered tables.
Table 1 reports DNA panel coordinates, Table 3 gives RNA primer intervals
and names, and Table 6 records RNA cell-line mixing metadata. The
private view continues to use the printed common handles from the
manuscript for its local amplicon and capture contact. The coordinate
tables leave the full ordered reagent bodies and occupied native read
contacts open. This record remains scoped to the associated manuscript.
[Original NIHMS workbook](https://www.ebi.ac.uk/biostudies/files/S-EPMC12874418/NIHMS2135808-supplement-1.xlsx)
