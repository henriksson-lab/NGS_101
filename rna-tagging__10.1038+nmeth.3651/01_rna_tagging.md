# RNA Tagging

Lapointe et al. (2015), *Protein-RNA networks revealed through covalent RNA marks*. DOI https://doi.org/10.1038/nmeth.3651 .

## Sources and scope

🟢 Associated accepted-manuscript PMC4707952 identity and Methods119–181 were read, plus manuscript supplement Figure1–2 captions and published Figure1E calibration workbook. The main is an author manuscript, not the final published original. Its operational values remain explicitly version-qualified. Published-main full procedure and complete published supplementary applicability remain pending. Standard retrieval was stopped while publisher supplements were throttled; partial external manifest/files are preserved. That interruption does not establish an access barrier or absent information. Mandatory bundle scraper inspected actual oligo contexts; no absence conclusion.

## Physical chemistry

The RBP–PUP2 fusion adds 3′ RNA uridines in vivo. This terminal addition is not an internal UMI, RNA base substitution, universal binding predictor or measured U-tag length for every molecule. The local constructor receives an explicit original RNA, U count and G/I tail, retains riboinosine as I and rejects DNA T as a G/I tail residue. The selected U-select register requires an explicitly supplied nine-residue G/I tail and at least three terminal U residues. Primer C9 and AAA cover those G/I9 and U3 positions; they are primer-derived, not reverse-transcribed tail residues. The firstDNA contains the actual source U-select primer plus a complementary copy only of upstream RNA. No priming register or efficiency is predicted.

The active transcriptome-wide route is distinct from targeted Terminator/RT-PCR/Sanger assays and separate comparison transcriptome profiling. Source yeast harvest/SDS/PCA/glass-bead lysis precedes actual bead/aqueous workup and ethanol recovery. TURBO DNase1h37°C creates DNA digestion products; GeneJetRNA cleanup follows. PolyA selection (Dynabeads mRNA) precedes yeast RiboZeroGold depletion. Historical kit internals and companion fates remain opaque, with no guessed bead/capture mechanism or immediate molecular discard.

Source G/I tailing uses yeastPAP1200U, GTP0.5mM, ITP0.15mM90min37°C, then another1200U30min37°C. PCA/chloroform/ethanol recovery precedes U-select SSIII50°C60min and85°C5min. RNaseH20min37°C retains digestion fragments until GeneJetPCR purification. Exonuclease-minus Klenow37°C30min uses an adapter-tailed random hexamer for second-strand synthesis; random priming is not a UMI. Two1:1RNA CleanXP cleanups precede GoTaqPCR, approximately nine pooled reactions, then twice0.8:1bead size selection.

## Original oligos and readout

🟢 Associated main137: U-select `GCCTTGGCACCCGAGAATTCCACCCCCCCCCAAA`; main163: second-strand `GTTCAGAGTTCTACAGTCCGACGATCNNNNNN`; main167: RP1 `AATGATACGGCGACCACCGAGATCTACACGTTCAGAGTTCTACAGTCCGA`; indexed PCR primer `CAAGCAGAAGACGGCATACGAGATXXXXXXGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA`. XXXXXX is a supplied six-base sample index, not a made-up study value. Structured sample-index identity is attached in the parameterized primer constructor.

Main187 prints the trimming string `TTTGGGGGGGGGTGGAATTCTCGGGTGCCAAGG`. Preserve this written analysis string separately from main137's operational primer; it is not used to silently repair the primer. Final-VOR reconciliation and original primer-to-trimming applicability remain open, rather than an established published error.

Main181 states HiSeq2500 PE50; R1 assigns genes and R2 measures terminal sequence. Three A residues supplied by the U-select primer are not independent observed RNA U-tag evidence. Full random-priming boundaries, index membership, duplex/end geometry and sequencing-primer landings remain unassembled; no finished schematic. Synthetic U-tag standard gel recovery is not imported into biological-library bead cleanup.

## Component ancestry and limits

The main G/I-tail method cites a G-tailing predecessor, explicitly adapted with inosines; the precursor was not followed in this capped pass, and no recipe import occurs. No catalogue parent edge is asserted from common Illumina primers. Target RBP changes and synthetic controls remain branches of one protocol. No second-reader absence audit or accepted missing-information claim.

## Bounded public-page review, 2026-10-30

Rechecked one associated author manuscript, PMC4707952: identity1–3, G/I tailing131–133, selective RT135–137, distinct targeted assays139–145 and transcriptome-wide151–177. The mandatory scraper completed26hits/2files and actual primer contexts were read. No final-publication equivalence or new source acquisition is claimed.

The graph now represents an explicitly illustrative allocation count (default nine) for the source's “approximately9” individual PCR reactions. Independent5µl template allocations from the source50µl dsDNA eluate are amplified separately and only then pooled. The count is not an asserted exact experiment, and a zero-volume remainder is never constructed. Actual per-reaction RP1/indexed-primer/master-mix/water contributions are explicit. Polymerase, nucleotide and other component views derive from the same actual GoTaqGreen aliquot; they are not extra doses. No study-specific index value is invented.

In-vivo PUP2/nucleotides are already in the input cells; the model no longer adds a fresh free-enzyme aliquot to them. Initial GTP/ITP and the two separate1200U yeastPAP additions are physical contributions, with no extra nucleotide dose inferred at the second addition. Source selective-RT and second-strand dNTP inputs are explicit. The U-select register, RNA inosine and distinction from synthetic-standard preparations remain unchanged.

The original `pending` hold was discharged on 2026-12-20 (see the hold review below). A literal selected source inventory does not claim unread kit internals. No source-absence claim is made.

### Hold review (2026-12-20)

- 🟢 Published Nature Methods supplements were fetched and read: MOESM552 (Supplementary Figures 1–15, captions only) and the MOESM535–558 source-data, GO and per-gene workbooks. Supplementary Figure 2a describes the same synthetic U-tag standards as the associated manuscript. No published supplement contains a procedure or oligo table, so none changes the drawn route (graph item `published_supplements`, not applicable).
- 🟡 Historical kit editions (TruSeq small-RNA adapter arms, P5/P7, RiboZero Gold, GeneJET, Dynabeads, GoTaq Green, RNA Clean XP) are discharged under the 2026-12-20 standard-vendor-chemistry rule. Every drawn oligo is printed in the associated manuscript (graph item `standard_vendor_reagents`, not applicable).
- 🟢 Version-of-record Online Methods (Nature Methods 12(12), 1163ff, December 2015) were read in full. The publisher PDF was downloaded through institutional access with an article-page session cookie; the generic `pdf:` fetcher receives an HTML page. The transcriptome-wide sections agree with accepted manuscript lines 119–181 on every drawn oligo, amount and step: poly(A) selection and 28 µL elution, RiboZero Gold, G-I tailing with the second PAP addition, selective RT, RNase H, GeneJET cDNA cleanup, the Klenow second strand with `GTTCAGAGTTCTACAGTCCGACGATCNNNNNN`, two 1:1 RNA Clean XP cleanups, RP1 and the barcoded primer (“Standard Illumina barcodes were inserted at the XXXXXX position”), about nine pooled PCRs, two 0.8:1 size selections, HiSeq 2500 2 × 50 bp, and the same read processing. A text guard in the self-test checks the version of record. Graph item `pending` is modelled at `size_kept`.
- 🟡 The readout now shows two inferred sequencing-primer footprints. Read 1 uses the RA5 site rebuilt by RP1 and the second-strand primer tail. Read 2 uses the complement of the RA3 copy carried by the U-select primer, reading into its C9 tract, as the Read 2 processing requires. The source does not name the loaded sequencing oligos, the sample-index member, or whether an index read was acquired.

## Representative second strand and PCR input

The Methods print the adapter-tailed random primer used with Klenow. A
representative paired product retains the copied U-select tract and shows
the adapter tail on the second strand. The common 3′ arm of the indexed
reverse primer pairs with that copied tract. Each illustrated PCR aliquot
receives the same precursor class. The randomer register, selected index
and complete later PCR geometry remain open.

## RP1 contact on the first PCR copy

The associated manuscript’s second-strand synthesis and PCR sections
(Methods 161–167) specify the adapter-tailed Klenow primer and RP1.
The conditional reference derives a copy from the common indexed
reverse-primer arm and checks RP1’s terminal 20 bases on the resulting
complement of the installed adapter tail. The model omits the
unassigned reverse index tail from this local reference. Actual randomer
registers, occupied contacts and full amplicon geometry remain open.

The associated manuscript's transcriptome-wide second-strand Methods
(PMC4707952, line 163) specifies two consecutive RNA Clean XP purifications
at 1:1 bead-to-reaction volume, with the final DNA eluted in 50 µL water.
The graph carries the retained DNA from the first purification into the
second before any PCR aliquot is taken. Intermediate eluate volume and the
composition of each removed fraction remain unassigned.

## First-strand cDNA and acquisition

The private workflow shows the printed U-select primer at the 5′ end
of representative first-strand cDNA. It follows that strand through
RNase H treatment and cDNA recovery. The copied RNA sequence and extent
vary. The associated author manuscript specifies two 50-base reads on
a HiSeq 2500. The sample index and exact primer landing remain open.
[Associated author manuscript, Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4707952/)

## Pooled-library size selection

The associated manuscript’s transcriptome-wide PCR Methods (PMC4707952,
line 167) specifies two consecutive RNA Clean XP size selections at a 0.8:1
bead-to-reaction volume ratio. The graph now passes the retained pooled
library from the first selection into the second and records the final
elution in about 20 µL of water. The intermediate recovery volume and
partition of individual species remain open. The synthetic standards
follow a separate gel recovery.

Figure 1b places the G/I extension after the in vivo U-tag. The workflow
now carries that order through both PAP additions and recovery into U-select
reverse transcription. The G/I tract is symbolic because the sequence and
length of the selected tail are unassigned.
[RNA Tagging, Fig. 1b and Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4707952/)

The associated manuscript’s “Polymerase chain reactions” section designates the 20 µL water eluate after the second RNA Clean XP purification as the recovered sequencing library. The graph types that material as the library entering HiSeq paired-end acquisition. The exact product arms and final-version applicability remain open.

### Conditional product through final library recovery

The associated manuscript specifies pooled PCR followed by two RNA Clean XP selections. The checked RP1 contact yields a representative copied strand that the diagram now carries through both workups. The source-version, selected index, opposite endpoint and entire native amplicon remain open. The publisher's final Methods route could not be inspected in this pass. [Associated manuscript, transcriptome-wide library preparation](https://pmc.ncbi.nlm.nih.gov/articles/PMC4707952/).

The associated high-throughput sequencing Methods name SRP063022 and HiSeq
2500 paired-end 50 bp. The original XML for the budding yeast experiment
SRX1175942 confirms two fixed 51-base reads in both paired biological
replicates SRR2225549 and SRR2225550. Index acquisition remains open.
The illustrative library traces the upstream tag-derived bases through
both DNA copies. Three additional uridines under the primer contact are
represented by primer-derived bases. No reads were sampled.

[NCBI experiment SRX1175942](https://www.ncbi.nlm.nih.gov/sra/SRX1175942)

The authors’ later RNA Tagging protocol, §3.6 steps 22–25, corroborates recovery of the selected second-strand DNA by carrying the beads into the final water elution, then transferring the cleared eluate. The earlier associated manuscript supplies the 50 µL volume and approximately nine PCR reactions. The later chapter uses eight, so its amplification setup remains a separate comparator. The publisher page exposes the article identity and figures while the full original Methods remain under institutional access.

[Authors’ later procedural chapter](https://wickenslab.biochem.wisc.edu/wp-content/uploads/sites/1534/2020/12/2017_Lapointe_Wickens.pdf)

The named Dynabeads mRNA Purification kit uses oligo(dT) bead capture.
The preview separates retention and wash from the study-reported 28 µL
water elution. The eluted RNA then enters the independent yeast
RiboZeroGold depletion. Exact kit revision and RNA recovery remain open.
[Dynabeads kit protocol](https://www.thermofisher.com/us/en/home/references/protocols/nucleic-acid-purification-and-analysis/mrna-protocols/dynabeads-mrna-purification-kit.html)

The associated methods at lines 123, 133, 151 and 155 account for
the graph’s RNA lysis and extraction, DNase digestion, GeneJET recovery,
rRNA depletion, and the extraction and ethanol recovery after G/I tailing.
The later authors’ chapter corroborates the order of those operations.
The published Methods comparison and exact kit revisions remain open.
[Associated manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC4707952/) ·
[Authors’ later procedural chapter](https://wickenslab.biochem.wisc.edu/wp-content/uploads/sites/1534/2020/12/2017_Lapointe_Wickens.pdf)

### How the mapped reads identify the terminus

The associated manuscript’s FASTQ processing first uses Read 1 to identify the
yeast transcript after trimming primer and poly(A) tracts. For Read 2 it removes
the adapter and second-strand hexamer, takes the reverse complement, removes
matching U-select sequence, and compares the remaining terminal A–U sequence
with the yeast reference. The called tag is the non-genomic tail from this
analysis. The illustration marks three terminal U positions opposite DNA supplied
by the RT primer and separately shows the upstream bases copied from RNA.
[Associated manuscript, FASTQ file manipulations and Definition of Tagged RNAs](https://pmc.ncbi.nlm.nih.gov/articles/PMC4707952/)

## 2026-12-21 user-supplied publisher files

The user supplied the Nature Methods publisher PDF and Supplementary Information
(browser download 2026-12-21, `user_nmeth.3651.pdf`, `user_rna_tagging_*_MOESM552_ESM.pdf`). Both are
byte-identical to the version-of-record files read on 2026-12-20 (`nmeth.3651_vor.pdf`, MOESM552), so
the published Online Methods comparison above stands and the publisher-page review entries are now
recorded as read. No value changed.
