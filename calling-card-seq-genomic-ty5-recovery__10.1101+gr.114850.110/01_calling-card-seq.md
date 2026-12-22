# Calling Card-seq (genomic Ty5 recovery)

[Defining 2011article](https://doi.org/10.1101/gr.114850.110), *Calling Cards enable multiplexed identification of the genomic targets of DNA-binding proteins*.

The selected published source is the genomicTy5recovery method, not laterRNA-basedself-reportingCallingCards. Its discovery boundary remains provisional chemistry here: no validated defining original was recovered in this pass, so no moleculargraph or chemistrycollectioncount is assigned.

Standardfetch/declaredexactPMC3083092fallback produced no accepted source: EPMCfullXMLHTTP500, PMCdownloadhostcooldown respected, publicPMCCloud returnedno usableoriginal. A final standardfallback through the actualprimarypublisherURL `https://genome.cshlp.org/content/21/5/748` failed withcurlerror47(redirectlimit). No challengeworkaround, guessedPDF/SIURL or alternativeblocked-host retry was used. Mandatory scraper ontheemptyvalidatedbundle returnedzero; this is not evidence of sequence/reagent absence.

The actualfullpublishedmain and its linkedchemistry supplements remain needed; exactsupplementidentity is unassigned. No inversePCRenzymes, plasmid/tagmentationconstructor, primerorderings orTF/genomicbarcode meaning are inherited from reviews, the2007predecessor, RNAcallingcards or name similarity. Zero original documents were acquired/read. This is source-blockedidentityonly, not a completeprotocol or acceptedmissing-information audit.

## Yeast background sequencing readout

The published multiplex experiment assigns the first mate to the yeast
genomic flank and the second to the protein-assignment barcode. Results
describe a five-base identifier. The Methods map-back section describes
an eight-base barcode check. The exact relationship between those windows
remains open.

GEO GSE27381 identifies GSM677083 as the independently sequenced
*S. cerevisiae* background library. Its Illumina Genome Analyzer II run
SRX043819 / SRR107274 declares forward and reverse application reads with
start positions 1 and 37 in a 72-base spot. A separate field declares a
nominal paired length of 79. The entry supplies no per-read statistics,
so actual stored lengths remain open. The multiplex protein assignments
apply to the multiplex libraries.
[Published article, multiplex Results and paired-end sequence map back](https://genome.cshlp.org/content/21/5/748)
[Official GEO sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM677083)
[Official SRA run](https://www.ncbi.nlm.nih.gov/sra/SRR107274)

## Defining article retrieved (2026-12-21)

The PMC full-text page (PMC3083092) is now cached and its Methods were read.
🟢 The donor pBM5249 carries a 34-bp cassette (partial Illumina sequencing
primer 2, a 5-bp barcode and Hinp1I, HpaII and TaqI sites) between the 3′ LTR
and HIS3. Genomic DNA from the pooled His⁺ FOAʳ colonies is split three ways,
digested with Hinp1I, HpaII or TaqI, self-ligated in dilute solution and used
for inverse PCR with OM8714
`AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCTAATTCACTACGTCAACA`
and OM8827 `CAAGCAGAAGACGGCATACGAGATCGGTCTCGGCATTCCTGCTGAACCGCTCTTCCGATC`. The
products are QIAquick-purified, normalized to 10 nM, pooled per sample and
sequenced paired-end on a GAII. Read 1 must start with 17 LTR bases; Read 2
must carry the 8-bp barcode and restriction-site sequence. The cassette bases,
barcode sequences and site order are not printed. No page module has been
written yet. The publisher supplement (HTTP 403, not in PMC) and the Wang et
al. 2008 Nature Protocols predecessor (no PMC copy) remain unavailable.
