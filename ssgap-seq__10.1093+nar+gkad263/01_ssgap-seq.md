# ssGap-seq

[Published defining article](https://doi.org/10.1093/nar/gkad263), *RecA and SSB genome-wide distribution in ssDNA gaps and ends in Escherichia coli* (2023).

🟢 Two originals: publishedPMC10287960 Methods59–85 and publishedSI FigS1workflow. Mandatory scraper returns genomicmotifs, not adopted as library primers. Mutant/protein/dose branches remain one defining method; no automatic extra protocols.

## Preparation and chemical meaning

🟢 Formaldehyde1%10minRT then125mMglycine10min, twiceTBSwash/store−80°C. Selected non-UV branch uses a crosslinked pellet from40mlOD~.5,2mlChIPlysisbuffer andCovarisS2 8×60s. Main says200–300bp whereas SI FigS1 says300–500bp; both are retained, with main selected for this graph. Clarify16000g5min4°C; select250µllysate plus250µlbuffer and5µlantibody overnight4°C, retaining remaining clarifiedstock.

🟢 Chicken antiRecA orantiSSB uses100µlPrecipHen2hRT; rabbitantiRecA has a distinctProteinGDynabead branch. Selected graph uses chicken antiRecA, without treating these binding proteins as DNA covalent tags or inheriting another ChIP recipe. Wash2×eachlysis/highsalt/LiCl/TE buffers. Elute twice250µl0.1MNaHCO3/1%SDS5min, pool actual500µl eluates. Amicon10kTE×3 thenBioSpinP6 bufferexchange gives~40–50µl eluted chromatin.

🟢 Add460µlfresh5Mbisulfite/20mMhydroquinone and incubate37°C18h under non-denaturing conditions BEFORE reversecrosslinking. Fourwaterwashes,0.3MNaOH20minRTdesulphonation, fourTEwashes andBioSpinP6. Source claims substantiallygreater conversion ofssDNA than dsDNA; do not assert perfect binary conversion. ChemicalC→U remains distinct from Treportedbysequencing and opposite-strandG→A computationalcalls.

🟢 Add1µl10µg/µlRNaseA37°C10min; finalreversecrosslinkreaction200µl withProteinaseK.25mg/ml/1%SDS65°C4h. SI FigS1 instead labelsRNaseA.2mg/ml; maindose per200µl implies.05mg/ml ifallvolumeisassignedthere, so preserve separate sourceamounts. Do not silently average or treat the supplement as automatically overriding main. MonarchPCR/DNAcleanup elutes20µlEB; select10µl forxGenMethyl-SeqAdaptase library with16PCRcycles, leaving remainingIPDNAstock. No secondbisulfite step is inferred from the kit name. TwoSPRI rounds, actualQubit/qPCRQC aliquots, MiniSeqPE150MidOutput300cycles. Computationaldedup/BSmapping/windowfilters are not physical molecular discard.

## Limits

🟡 Whole adapter/orderings, historical kit formulation, full molecular products/read landing and cited predecessor protocols remain unassembled. This capped pass is not publicationabsence or full molecular validation.

## Adaptase PCR substrate

The visible route follows one illustrative exposed cytosine through the Methods’ non-denaturing conversion. After desulphonation the retained input carries uracil. The amplified DNA records the corresponding thymine and its adenine partner. The illustrated context represents the base change, with native flanking bases and site identity open.

The Methods put bisulfite-treated single-stranded DNA into the xGen Methyl-Seq workflow. The private model follows the representative R2-adapted original and the complementary DNA copy with its R1 arm into indexing PCR. The vendor workflow supplies this regional orientation. Historical adapter and primer orders remain open. [IDT xGen Figure 1](https://ensemble.idtdna.com/pages/products/next-generation-sequencing/workflow/xgen-ngs-library-preparation/methyl-seq-dna-library-kit)

### Monarch column handoff to Adaptase

The published Methods, “Reverse crosslinking and purification of IP DNA”
and “Illumina library preparation and genome sequencing,” recover the treated
IP DNA in 20 µl EB and allocate 10 µl to Adaptase. The Monarch T1030
manual supports the named kit family's silica capture, wash and separate
eluate recovery in both DNA cleanup variants. The graph retains the
eluate through the aliquot split and keeps the nonretained fractions
separate. The exact kit lot, binding recipe and selected standard versus
oligonucleotide workflow remain open. No vendor example setting is
assigned to the study.
[Published article](https://pmc.ncbi.nlm.nih.gov/articles/PMC10287960/)
[Monarch T1030 manual, pp. 2 and 5–7](https://www.neb.com/en/-/media/nebus/files/manuals/manualt1030.pdf?rev=3a38f156896540df9191eef0f51eed72)

### Adaptase tail at the Read 2 boundary

The study’s “Illumina library preparation and genome sequencing”
Methods (JATS line 85) specify MiniSeq paired-end 2 × 150 acquisition.
The named kit’s April 2022 IDT technical note (RUO22-0691_001, p. 3,
Fig. 1A) places the synthetic Adaptase tail at the beginning of raw
Read 2. The model now preserves the tail between the biological DNA
and the R2 adapter, and its copied interval on the opposing strand.
This is inferred from the kit workflow. Exact historical tail bases,
lengths, adapters, primer contacts, index reads and the study’s
trimming interval remain open. No reads were sampled.
[IDT technical note](https://sfvideo.blob.core.windows.net/sitefinity/docs/default-source/technical-report/tail-trimming-for-better-data-technical-note.pdf#page=3)

## Separate xGen library operations before indexing

The [IDT xGen Methyl-Seq DNA Library Prep Kit, Figure 1](https://sfvideo.blob.core.windows.net/sitefinity/docs/default-source/protocol/xgen-methyl-seq-dna-library-prep-kit-protocol.pdf#page=6)
separates Adaptase tailing plus R2 attachment, complementary strand
extension, and addition of R1 to the copied strand. The private
K-12 analytical library graph follows those three stages separately.
The figure establishes the kit-family order without identifying the
historical study's oligos, exact contacts or product distributions.
The input is already converted.

## Paired extension intermediate

In the conditional xGen reference, the uracil-free extension strand is
paired with the Adaptase-treated parent. The schematic carries this duplex
through extension cleanup and shows R1 Stubby on the copied strand after
ligation. The drawing leaves historical oligo sequences, terminal chemistry,
and the selected study indexes open.

## Retained native interval and sequencing readout

The selected archive run is a native MG1655 log-phase RecA IP. ENA
records a paired MiniSeq run with approximately 301 deposited bases
per spot across 1,215,362 spots. The published Methods specify
2 × 150 acquisition and downstream CLC trimming of 25 nt from the 5′
end and 20 nt from the 3′ end before retaining reads 101–105 nt long.
The archive metadata leave the antibody host and index acquisition
open. The trim offsets do not assign adapter junctions or individual
raw mate lengths. No reads were sampled while the directly cited IP
and bisulfite procedures and historical xGen revision remain open.
[Published article, Library preparation and Data analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC10287960/)
[ENA SRR21953825](https://www.ebi.ac.uk/ena/browser/view/SRR21953825)

The Immunoprecipitation and Non-denaturing bisulfite treatment sections
each put an Amicon filtration before a separate Bio-Spin P6 exchange.
The graph retains the resulting preparation across both boundaries.
After desulphonation, a representative converted strand remains visible
through RNase treatment, protein removal and DNA purification. Its
unknown interval continues into the original R2-adapted strand and
its complementary copy. Chemical uracil and the sequencing base calls
remain distinct. Supplementary Figure S1 gives a different sonication
range and states the RNase A quantity as a concentration. The figure
and Methods are shown with their original quantities because the
incubation volume is unresolved.
[Published article and Supplementary Figure S1](https://pmc.ncbi.nlm.nih.gov/articles/PMC10287960/)

### Indexed library and read-through in the native sample

The named xGen kit’s [vendor protocol](https://sfvideo.blob.core.windows.net/sitefinity/docs/default-source/protocol/xgen-methyl-seq-dna-library-prep-kit-protocol.pdf) (RUO21-0492_004, July 2023) gives fixed complete-library adapter regions in Appendix C, p. 21. The inferred final duplex retains those intervals and the variable Adaptase tail next to the Read 2 end. The [cited predecessor’s published library and read analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC8789085/) use the legacy Swift kit and a distinct amplification setup. Its matching CLC trim and length filter are downstream analysis.

The archive’s native log-phase K-12 MG1655 RecA sample, [SRR21953825](https://www.ncbi.nlm.nih.gov/sra/SRR21953825), identifies paired MiniSeq acquisition. The 1,215,362 spots have mean mate lengths of 150.64 and 150.68 bases with nonzero variation. The published Methods report nominal 150-base mates.

In the first 2,000 deposited spots, exact prefixes of the expected vendor read-through intervals were present at 20 or more bases in the second halves of 164 Read 1 records and 124 Read 2 records. Both motifs appeared at the same offset in 104 of those spots. The Read 1 prefix was `AGATCGGAAGAGCACACGTC` and the Read 2 prefix was `AGATCGGAAGAGCGTCGTGT`. This directly supports the proximal adapter intervals in the selected sample. Historical Stubby and primer orders, exact precursor contacts, and index sequences remain open.

## xGen adapters and publication-hold review (2026-12-21)

IDT's xGen Methyl-Seq guide (RUO21-0492_004, Appendix C) prints the completed
library adapters. They are standard TruSeq-type sequences: P5, the i5 index,
`ACACTCTTTCCCTACACGACGCTCTTCCGATCT`, the insert,
`GATCGGAAGAGCACACGTCTGAACTCCAGTCAC`, the i7 index and the P7 complement. Under
the 2026-12-20 standard-vendor rule, the schematic now draws 🟡 inferred R2 and
R1 Stubby adapters as the Read 2 and Read 1 sites. The UDI indexing primers are
drawn as P5/P7 plus an index window plus the read site, and the final library
carries TruSeq read primers. The Adaptase tail is a low-complexity tail of about
8 bases at the start of Read 2. IDT does not disclose its bases, so it stays a
placeholder, and the Read 2 primer's 3′ T is marked as lying opposite an
undisclosed tail base. The study does not report its Stubby truncation lengths
or index members. The open workflow starts from the converted IP DNA. The
non-denaturing bisulfite steps remain in the full-graph disclosure, because a
schematic genomic interval has no known bases to display.
