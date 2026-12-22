# HiCoP

Zhang et al., *HiCoP, a simple and robust method for detecting interactions of regulatory regions*, Epigenetics & Chromatin 13, 27 (2020), [10.1186/s13072-020-00348-6](https://doi.org/10.1186/s13072-020-00348-6).

## Selected evidence

🟢 Published main PMC7329539 XML Methods 141–143, Results 67–71, original Figure 1 PDF page 2 and Figure 3 page 5; published supplementary DOCX Figure S1–S3 captions/role map. The original cited Rao protocol was checked for the delegated end preparation in the subsequent PCR precursor audit. The original bundle has no scraper hits, which only describes the extraction.

## Preparation boundary

🟢 The defining article distinguishes OCEAN-C's FAIRE enrichment from HiCoP's silica-column selection of protein-free fragments after contact preparation. This is a physical selection boundary, not a different cell type, sequencer or loop-calling algorithm. Its CoP-only accessibility assay is a related branch in this same lead, not an additional registered method. The original OCEAN-C Methods identify an organic extraction and a different biotin-affinity workup. They serve as a comparison for the selection step.

## Selected physical trace

🟢 Start with 10^7 source-prepared crosslinked K562 cells. The HiCoP paragraph does not assign a complete executed fixation/lysis recipe to this allocation; the CoP-only 2% recipe and separate mouse 1% fixation description are not silently merged into it.

🟢 MboI digestion, biotin-dCTP fill-in and T4-ligase contact joining precede washing. Known enzyme/nucleotide contributors are explicit; exact occupied end sequences and joining yield remain unassembled. Biotin is a capture label, not a sample barcode/UMI. No exact biotin attachment atom or inherited Hi-C whole junction is invented. HiCoP is described as "a modification of the HiC procedure [17]" (Rao et al. 2014). 🟡 The polymerase (Klenow fragment) and the unlabelled dATP/dGTP/dTTP are inferred from Rao's Extended Experimental Procedures step 14 fill-in master mix, with the biotin label moved from Rao's biotin-14-dATP to dCTP as Zhang et al. state. Zhang et al. do not give the biotin-dCTP catalogue product or linker length.

🟢 After washing, resuspend in 400 µl cold TE and sonicate 20 minutes, 15 s on/25 s off at 60% amplitude. Spare 40 µl as input; column-select the remaining 360 µl and elute in 40 µl EB. The input is a separate saved contribution, not pooled into the selected library. Column-bound protein-free DNA is recovered; excluded material is physical waste without a perfect accessibility/specificity claim.

🟢 Add 1 µl RNase A 100 mg/ml, 37°C 30 minutes; add 5 µl proteinase K 10 mg/ml, 55°C 30 minutes then 65°C overnight. Purify DNA and elute 50 µl EB. Qubit consumes an actual unspecified QC allocation; subsequent binding volume is not normalized to a fictitious precisely unchanged stock.

🟢 Prepare 5 µl C1 beads at 10 mg/ml: wash once with 200 µl TWB, resuspend 50 µl 2× binding buffer, and add to HiCoP DNA, RT 15 minutes rotation. Wash with 200 µl TWB at 55°C 2 minutes, reclaim beads and discard supernatant; repeat. Retain bead-associated DNA for source end repair/dA tailing and adapter addition. No source-unwritten elution before library finishing is assumed.

🟢 End repair/dA tailing is delegated to the cited in-situ Hi-C protocol. Rao's steps 42–51 specify T4 PNK, T4 DNA polymerase and Klenow for end repair, then Klenow exo-minus and dATP for dA tailing. The workflow draws a representative contact fragment with opposing 3′ dA termini. Source PCR uses Illumina primers for 13–19 cycles. Read-through in the selected K562 run supports an inferred single-index library. Zhang et al. do not name the adapter kit or print the PCR primers ("Illumina primers"), so the reads cannot show whether the TGACCA index came from the adapter or from a PCR primer. Size-select with 0.55–0.75× VAHTS DNA Clean beads; Qubit QC and actual loading allocation precede NovaSeq paired-end 150-base sequencing. Residual loading stock and QC remain distinct; no physical sample pooling is invented.

## Scope limits

The generic preceding NGS section describes CoP-seq alternatives including Tn5 and five-cycle/qPCR finishing; these are not automatically HiCoP's actual finishing recipe. No Tn5 branch, qPCR aliquot or HiSeq endpoint is imported. Full occupied genomic contacts and side products remain open. The ligation view shows the intended 3′ dA termini and a compatible TruSeq donor window. Mate read-through supports the amplified library's configuration. The complete input adapter and PCR orders remain open.

## Public preparation page

The source-qualified page now has a validated protocol graph with explicit source inventories and correctly typed QC allocations. It shows the source-supported preparation, both inferred final arms and the two read contacts for K562-HiCoP2. Full workflow fractions and chemistry limitations remain visible in an expandable section. The publication gate does not establish a complete molecular reconstruction or an absence audit.


## Visible molecular walkthrough — 16 November 2026

🟢 Re-read published HiCoP Methods143 and the main silica-selection rationale. The visible walkthrough now places the CoP column before RNase/proteinaseK/crosslink reversal, retains the distinct40µl input versus360µl selected allocation, and distinguishes subsequent biotin-affinity capture from accessibility selection. Source RNaseA concentration and selected NovaSeqPE150/13–19PCRcycles/VAHTS details remain literal.

🟡 Fully filled local MboI end/junction classes are computed from the canonical recognition/cut definition, with no imported Hi-C nucleotide formulation or occupied genomic molecule. Source biotin-dCTP choice remains local. Exact ends/biotin incorporation, whole adapters/primers and final read landing remain unassembled; the cropped A-tail view does not imply loss of the internal contact junction. No full source/chemistry review or exclusive regulatory-contact selection is claimed.

## Delegated end preparation and PCR

The HiCoP Methods direct readers to in-situ Hi-C for end repair and dA tailing.
The [cited original](https://web.stanford.edu/class/gene211/pdfs/Rao-3D-map-human-genome-cell-2014-extended.pdf),
Extended Experimental Procedures pp. S32–S33, steps 42–51, verifies the enzymes
and their order on bead-associated DNA. Rao's steps 52–59 then describe an
Illumina indexed adapter, and step 60 uses 4–12 cycles with a further reference
to Illumina's 2007 *Preparing Samples for Sequencing Genomic DNA Using the
Genomic DNA Sample Prep Oligo Only Kit* (Part #1003492, Rev. A). Zhang describes adapters and Illumina primers generically
and uses 13–19 cycles and C1 beads. The graph follows the explicit end-repair
delegation and the HiCoP PCR conditions. This citation scope leaves the HiCoP stock and PCR primer orders open. The selected
run supplies independent evidence for the final library.

## Retained DNA in library finishing

The representative end views now travel with the retained DNA through the
end-repair and dA-tail washes. The dA-tailed bead-associated state
enters adapter ligation. The exact HiCoP adapters and sealed junction
remain unresolved.

The open adapter-ligation and PCR views follow the same contact-bearing
interval. The inferred library preserves the dA-derived bases at both joins.
Read-through supports both terminal arms and primer contacts, with the
index-read acquisition still open.

The published HiCoP Methods place VAHTS DNA Clean bead size selection
after the 13–19-cycle library PCR. The schematic separates the retained
library from the excluded fraction at this step, then allocates
analytical material for Qubit before sequencing. The paired 150-base
reads are recorded separately. Exact fragment recovery and index
acquisition remain open.
[Published HiCoP Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC7329539/)

The published HiCoP Methods place sonication before silica-column
selection and overnight crosslink reversal after the proteinase K
treatment. These are now typed as fragmentation and deproteinization
in the graph. The contact fragment breakpoints and completeness of
reversal remain open. [Published HiCoP Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC7329539/)

The original HiCoP Methods (PMC7329539, line 143) washes the captured
C1 bead preparation in TWB, retrieves the beads magnetically and discards
the supernatant, then repeats the wash before end repair. The graph shows
both physical recoveries and follows the supported bead-associated DNA
through the two washes. The composition of either removed fraction
remains unassigned.

### Contact ligation after MboI fill-in

The defining HiCoP Methods (PMC7329539, JATS line 143) place MboI
digestion and biotin-dCTP fill-in before T4 ligation. The graph now
routes two representative fully filled genomic ends from the same
preparation into a proximity-ligation step. The marked local GATCGATC
product is derived from the MboI cut definition and is retained through
the wash before sonication. The actual partner sequences, fill-in
occupancy and biotin attachment remain unresolved.

The final size-selected library now has a separate Qubit concentration measurement. This measurement is independent of the earlier recovered-DNA measurement before streptavidin capture. The retained library continues to NovaSeq loading without passing through the final assay. [Published Methods, HiCoP](https://pmc.ncbi.nlm.nih.gov/articles/PMC7329539/)

### Matched archive example

The K562-HiCoP2 record identifies genomic DNA from the HiCoP preparation and specifies the NovaSeq 6000. Its HiCoP-specific Methods reiterate C1 capture, in situ Hi-C end preparation, adapter addition and 13–19 cycles with Illumina primers. The archive describes fastp filtering before contact analysis and labels the HIC files as processed data. The subsequent bounded read-through check used the linked run and recovered internal and distal adapter intervals. [GEO GSM4287674, SRA experiment SRX7644676](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4287674)


### K562-HiCoP2 library boundaries from paired reads

The matching K562-HiCoP2 deposit (GSM4287674, SRX7644676, SRR10982079)
reports 260,235,856 paired 300-base spots on NovaSeq 6000. The sample
record describes fastp processing before contact analysis. The ENA paired FASTQs
in the checked prefix retain adapter read-through past short inserts.
I read the first 12 MiB of each compressed FASTQ using HTTP range requests,
then paired the first 187,594 complete records by read ID. All sampled mates
were 150 bases. A read-through candidate started at a zero-based offset of
25 to 130, and the two mate prefixes of that length agreed as reverse
complements with at most two differences.
[Original GEO sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4287674) · [ENA run](https://www.ebi.ac.uk/ena/browser/view/SRR10982079)

Read 1 crossed into the complete opposite Read 2 binding interval in 24,176
eligible mates. Read 2 crossed into the complete opposite Read 1 binding
interval in 8,107 eligible mates. In 18,860 Read 1 mates, the next six
bases after the opposite primer interval were `TGACCA`. This register and
sequence match the manufacturer's index 4 arm. There were 606 exact full
P5-side observations across 599 distinct insert prefixes. Only one
matched pair reproduced the entire P7-side arm without differences.
Twenty-eight pairs had an exact P5-side arm and no more than three
differences across the 24-base P7 region. Eight of these had at most
two differences. Many later Read 1 cycles had excess G calls; the exact
P7 observation and the repeated near-matches support a scoped inference
with the printed reference.
[Illumina TruSeq Single Indexes, index 4](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/SingleIndexes.htm)

The proposed product for this run preserves the inferred MboI contact
interval, carries both observed proximal adapter regions and displays the
inferred P5 and P7 ends after amplification and size selection. The
`TGACCA` interval is represented in the physical library; the archive
sample does not establish the index-read acquisition. The full stock
adapter chemistry, PCR primer orders, and the reaction that supplies the
index remain open.
