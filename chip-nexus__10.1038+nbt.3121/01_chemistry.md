# ChIP-nexus: published detailed protocol scope

He, Johnston and Zeitlinger2015, *ChIP-nexus enables improved detection of in vivo transcription factor binding footprints*, DOI10.1038/nbt.3121.

## Versions and originals

🟢 PublishedMOESM434 SupplementaryProtocol1, datedDecember2014, PartsC–E and oligos-table originalp17 inspected; associatedAMNIHMS647911/PMC4390430 Methods qualified comparison only. The publishedXLSMOESM435 header identifies sample/sequencing results, not an adapter source; only header scope inspected. These are the three originals within cap. Mandatory scraper20candidates/4convertedfiles; source table rendered when checking modifications. No current2019/2021 updated protocol substituted.

PublishedSI controls this preparation: dATP37°C tailing,95°C5min initial denaturation before CircLigase,95°C1min cut-oligo anneal,15–18cyclePCR. AssociatedAM prints ATP for the tailing reaction,95°C5min cut-oligo anneal,80% postcutethanolwash and18cyclePCR; the publishedSI uses cold70% wash. it is not merged into the operative publishedSI recipe or asserted to be a published erratum. Published Supplementary Protocol 1, Part E, p. 12 independently specifies HiSeq single-end 50 cycles and a five-base UMI followed by CTGA in Read 1.

## Source components

🟢 AdapterU `/5Phos/GATCGGAAGAGCACACGTCTGGATCCACGACGCTCTTCC`; adapterB `/5Phos/TCAGNNNNNAGATCGGAAGAGCGTCGTGGATCCAGACGTGTGCTCTTCCGATCT`; cut oligo `GAAGAGCGTCGTGGATCCAGACGTG`. Source5randomUMI bases and fixedTCAG are separate; the Scene derives their paired core and actual3′T ligating end. The fixed5′extension is filled before lambda digestion. Read orientation of the selected copied class yields reverse-complementUMI thenCTGA; the entire9nt prefix is not a9ntUMI.

🟢 UniversalPCR primer `AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATC*T`; B01 `CAAGCAGAAGACGGCATACGAGATCGTGATGTGACTGGAGTTCAGACGTGTGCTCTTCCGATC*T`. The terminalT remains a nucleotide and the terminal phosphorothioate is an internucleotide bond, not a3′extension blocker. B01 is an explicit published component, not an assigned study sample; physical primer indexCGTGAT is reverse-complement of table barcodeATCACG. No sample-sheet orientation or full index-read geometry is assumed.

## Operations and physical fates

🟢 Enter crosslinked chromatin already immunoprecipitated onDynabeads; sourcePartA/B full cell/antibody branches are outside selected scope. WashA–D/Tris, endrepairT4polymerase/Klenow/PNK12°C30min, wash, Klenowexo−/dATP37°C30min, wash, adapterligation25°C60min, wash, Klenowfill37°C30min, wash, T4polymeraseendtrim12°C5min, wash, lambda37°C60min, wash, RecJf37°C60min and threeRIPAwashes. Digestion fragments persist until these actual washes.

🟢 Elute65°C20min and collectsupernatant; reversecrosslinks65°C6h; RNaseA37°C2h; PK55°C2h; phenol/phenolchloroform extraction and ethanol precipitation. Split12µl into1µl analyticalqPCR and11µl library. Denature95°C5min/ice, CircLigase60°C1h, annealcutoligo95°C1min→25°C30min, BamHI37°C30min and ethanol precipitate. Circle/relinearization are selected physical classes, not perfect yields; originalDNA, uncutcircles, cutoligo fragments and enzymes are retained until source workup. Phusion15–18cycles,2%gel/MinElute (gel dissolved atRT), Bioanalyzer analyticalallocation and published HiSeq single-end 50-cycle readout follow. Computational9nt trimming/deduplication does not remove physicalDNA.

### Product before fill-in

🟢 Published Supplementary Protocol 1, Part C p. 6, places the Nexus adapter
ligation and wash before 5′ overhang fill-in. The printed U and B oligos in
the supplementary oligo table define the adapter duplex used in that order.

🟡 The selected ligation product now shows the two genomic–adapter strands
at one end, including the paired genomic A and adapter T at the junction.
The source B 5′ extension still overhangs the U strand. Its five-base UMI
and fixed sequences persist in the wash output and are copied only in the
next reaction. The native insert and other occupied products remain open.

## Boundaries and lineage

PublishedSI PartC explicitly invokes Rhee/Pugh2012 detailedChIP-exo (reference1), while the main also cites original2011ChIP-exo; exact detailed-version scope remains a component ancestry target, not proven complete2011recipe equality. PartE explicitly derives initial library preparation from iCLIP2010 (reference2): ssDNA self-circularization/cut-oligo strategy only, **no RNA or RT substrate inherited**. The schematic starts at the bead-bound chromatin handoff into Part C and uses the published Parts C–E through Read 1. Native genomic ends, alternative occupied molecules, index acquisition and the full Part C predecessor comparison remain open.

The original iCLIP Supplementary Methods pp. 3–4 were checked for the
sequence of events: CircLigase II closes the strand, an oligo anneals
across the BamHI site, and BamHI reopens the circle before PCR. This
supports the strategy in ChIP-nexus Part E. Its strand sequence and
readout come from ChIP-nexus's own supplementary protocol.
[iCLIP Supplementary Methods](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnsmb.1838/MediaObjects/41594_2010_BFnsmb1838_MOESM21_ESM.pdf)

## Representative closure, cleavage and first PCR copy

🟡 The regional model follows the U-derived strand of one filled adapter-bearing
fragment. Its copied 5′ adapter overhang retains the five-base UMI and fixed
anchor. CircLigase joins the selected strand's ends. The printed cut oligo pairs
to a window spanning the complete BamHI site. Cleavage rotates the entire
selected circular strand into the PCR precursor without dropping sequence or
the UMI. The derived first B01 copy uses a 22-base footprint, including an
inferred retained dA. The reciprocal universal primer uses a 19-base footprint.
The checks apply to this representative species. The published PCR-primer
product places the canonical TruSeq Read 1 landing immediately before the
five-base UMI and CTGA. The diagram shows one illustrative insert span.
Exact native genomic ends and other occupied species remain open.

## 5′ overhang fill and wash

Part C of published Supplementary Protocol 1 separates adapter ligation,
Klenow fill-in with dNTPs, and bead washing. The workflow now shows the
representative filled strand at that reaction and preserves its copied
adapter region, including the UMI, into the wash output. The molecular
view follows the same selected class that later enters circularization.
It leaves full population occupancy and subsequent competing nuclease
products open.

### End preparation before adapter ligation

Part C separates end repair, a wash, dA-tailing and a second wash.
The diagram follows one inferred genomic duplex through those steps,
showing blunt ends after repair and opposite 3′ dA overhangs before
adapter ligation. The genomic sequence, actual end distribution and
occupied products remain open.

## The retained exonuclease boundary

Part C applies lambda exonuclease and then RecJf as distinct reactions
with washes between them. The named enzymes distinguish 5′-to-3′
resection of eligible duplex DNA from digestion of accessible
single-stranded DNA. The selected strand follows Figure 1a's
crosslink-limited stop base through elution, purification and
circularization. Its unknown base remains next to the fixed barcode
after BamHI reopening and amplification, at Read 1 cycle 10 on the
representative construct. The actual endpoint and recovery of alternative
molecules remain open. [Published protocol and Figure 1a](https://doi.org/10.1038/nbt.3121) · [NEB exonuclease reference](https://www.neb.com/en/tools-and-resources/selection-charts/properties-of-exonucleases-and-nonspecific-endonucleases)

## Recovery from the preparative gel

Part E of Supplementary Protocol 1 gives the local MinElute procedure.
The schematic now follows the excised slice through room-temperature
dissolution, column binding, washing and recovery in Buffer EB
before Bioanalyzer QC. The selected library geometry is carried
through the workup, with column flowthrough and wash fractions
shown separately.
[Published article and Supplementary Protocol 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC4390430/),
[QIAGEN MinElute Handbook, June 2004, pp. 19–20](https://www.patellab.net/wp-content/uploads/2014/02/QIAGEN-MinElute.pdf)

## Reported read setting and stored K562 reads

Supplementary Protocol 1 specifies a single 50-cycle HiSeq read. GEO
identifies GSM1333891 and GSM1333892 as the native K562 TBP ChIP-nexus
replicates. Their original SRA experiment records report one populated
read per spot for SRR1175702 and SRR1175703. Each has a mean length of
51 bases and zero standard deviation. This is the stored length for
those experiments. The cause of the one-base difference and the
instrument index mask remain open. The read orientation and the UMI,
CTGA and genomic intervals on the representative B01 library are
unchanged. No reads were sampled.
[GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE55306)
[SRA TBP replicate 1](https://www.ncbi.nlm.nih.gov/sra/SRX475444)
[SRA TBP replicate 2](https://www.ncbi.nlm.nih.gov/sra/SRX475445)

## Circle opening and the first B01 contact

Part E circularizes the retained single strand and anneals the cut
oligo at the BamHI window. The public route now shows the circle
before opening and checks that opening rotates the same bases and
identifier positions. The supporting primer view shows the B01
footprint on the reopened strand before extension. The modeled
footprint includes the inferred genomic-side dA. B01 remains a
representative component, with no assigned K562 TBP run index.
[Published Supplementary Protocol 1, Part E](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnbt.3121/MediaObjects/41587_2015_BFnbt3121_MOESM434_ESM.pdf)
