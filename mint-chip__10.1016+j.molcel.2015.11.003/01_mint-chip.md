# Mint-ChIP — bounded source notes

Defining DOI: https://doi.org/10.1016/j.molcel.2015.11.003

Associated author manuscript PMC4707994 main70–86/134–170; one original. Published-final equivalence not established.

🟢 Native cells are lysed/digested at separately calibrated MNase concentrations; low- and high-MNase samples form separate pools. Production uses20ul cellsPBS+20ul2xlysis, ice20min/37°C10min. Carrier cells are digested concurrently, up to400000 perChIP, and receive water/EGTA/butyrate instead of T7adapter ligation mix.

🟢 Double-stranded T7 adapters contain T7promoter/SBS3/sample index#1 and a5′C3 spacer preventing self-ligation (main72). C3 is a non-nucleotide block, not three cytosines. Main146 cites actual TableS2 for whole sequences; gated supplement is not an inspected oligo table. Stock500uM/annealed250uM/frozen−20°C; source ligation descriptor4ulannealed adapter(12.5uM), 30mMEGTA/5mMbutyrate/1xkitbuffer/1.5mMATP/1xNTPmix/1.6ulEndRepairmix/1.6ulFastLink per80ul; RT2h then80ul dilutionbuffer. The printed NTPmix is retained without guessing sugar composition.

🟢 Pool indexed chromatin at the same MNase concentration, add unlabeled carrier, split four ChIPs: H3(5ulAbcam1791), H3K4me3(1ulMillipore07-473), H3K27ac(2ulActiveMotif39133), H3K27me3(5ulMillipore07-449). Overnight4°C then25ulProteinG2–4h4°C, five200ul washes(2RIPA/1highsalt360mMNaCl/1LiCl250mM/1TE), elute62°C1h with.25mgmlPK;1xSPRI>100bp.

🟢 HiScribeT7Quick IVT37°C2–16h;1ulDNase37°C15min thenSilaneRNAcleanup. RNA amplification does not imply perfect loss of every untagged carrier molecule. SSIII/50uMRTprimer(randomhexamer+SBS12) then1xSPRI>100bp. Randomhexamer is a priming class, not a UMI.

🟢 PCR1 forward1/reverse1 .2uM each/PfuUltraIIFusionHS,up to12cycles(usually6);1xSPRI>100bp. Select2–40ng intoPCR2 forward2/reverse2 .2uM, up to12cycles(usually8), reverse2 has assay index#2. DoubleSPRI.6x/.95x200–700bp; analyticalQubit/BioAnalyzer/KAPAquant aliquots; paired-endNextSeq500/HiSeq2500. Sample index#1 and antibody-assay index#2 differ in meaning. Exact runmask/whole primer landing unassembled.

🟡 Local private partial graph preserves actual independent carrier factory, source same-MNase pool, four assay allocations, IVT→DNase→RNAcleanup→RT order, actualPCR2/QC allocations, per-assay selected pool contributions and untransferred library-stock remainders, then actual assay-library pool. Whole duplex geometry, closed nucleotide/catalyst inventories, exact adapter junctions and complete final molecules remain unassembled. No predecessor recipe or confirmed absence is asserted.

Source investigation closed within the selected three-original ceiling before model construction. This capped positive read is not a complete source/reaction/absence audit. Missing-information claims are empty.

Deferred originals and applicability questions:

- Historical EndIt/FastLink/HiScribe/SSIII/PfuUltra original vendor recipes unread at bounded limit; kit names do not authorize whole component inheritance.

## Reaction-type follow-up

Experimental Procedures and Figure 1A establish MNase fragmentation of
sample and carrier chromatin, Proteinase K treatment before DNA recovery,
and T7 transcription before DNase treatment. The graph now uses these
reaction types directly. The transcription output retains the DNA template
and carrier DNA until the downstream DNase step.

The published article directs readers to Table S2 for the adapter and primer
sequences. The supplement could not be inspected through the cached PMC route
or the publisher PDF route. The author's resource page points to a separately
versioned Mint-ChIP3 protocol. Its contents cannot establish the oligo set
used in the 2016 paper without evidence connecting the versions.
[Published article](https://doi.org/10.1016/j.molcel.2015.11.003) ·
[Author's resources](https://vangalenlab.org/resources.html#mint-chip)


## Published Table S2 recovery, 2026-12-04

The journal-hosted Molecular Cell Volume 61 supplement for *A Multiplexed System for Quantitative Comparisons of Chromatin Landscapes* was recovered. Table S2 lists the actual Mint-ChIP stock sequences and index families (external text twin lines 386–428). Earlier download failures in this note describe the associated manuscript mirror. Table S3 lists genomic variant validation primers for Figure S3 and supplies no library primers. [Published Supplemental Information](https://ars.els-cdn.com/content/image/1-s2.0-S1097276515008631-mmc1.pdf)

🟢 Table S2 prints the 5′→3′ adapter example as `/5SpC3/GAATTTAATACGACTCACTATAGGGTACACGACGCTCTTCCGATCTCGATGT` and `ACATCGAGATCGGAAGAGCGTCGTGTACCCTATAGTGAGTCGTATTAAATTC`. The two 52-base stocks pair throughout, with a non-nucleotide C3 spacer on the sense strand's 5′ end. The final six sense bases are the documented CGATGT index example. The example verifies the adapter stock pairing and preserves the sample-index identity. The named End-It kit (ER81050) produces blunt chromatin ends with a 5′
phosphate. Figure 1A and the “T7-adapter ligation” Methods put end repair and
ligation in the same reaction. The ligation view shows the blunt, repaired
intermediate with the Table S2 adapter end adjacent to the index. The selected
product follows the orientation that places genomic sequence downstream of
the T7 promoter and marks the inferred sense-strand seal between the adapter
3′ hydroxyl and chromatin 5′ phosphate. The opposite backbone and the prevalence
of this product remain unassigned.
[Epicentre End-It and Fast-Link kit catalogue, DNA End Repair and Ligation](https://www.genetargetsolutions.com.au/wp-content/uploads/2014/06/Epicentre-Enzymes-and-Kits-for-Molecular-Biology.pdf)

🟢 The published RT stock is `AGACGTGTGCTCTTCCGATCTNNNNNN`. Its terminal N6 is a random priming tract. The two PCR primer pairs are listed in Table S2, with a separate 8-base PCR2 index family for the ChIP assays. Their complete binding geometry, the captured chromatin junction and the exact run mask remain open. No public sequencing reads were sampled.

### Conditional first-copy contact in PCR1

The associated manuscript's “Reverse transcription” and “Library
construction” steps carry the recovered first-strand cDNA into PCR1.
The published Table S2 prints both PCR1 primers and the RT primer. The
diagram shows a conditional PCR1 forward contact on the copied SBS3
region if T7 transcription retained that adapter arm and RT copied it.
The reverse primer's 3′ sequence matches the RT-primer arm in the same
orientation, so it needs the complementary strand created by extension.
The PCR uses the cleaned cDNA state and assigns neither contact to all
library molecules. Adapter installation, occupied contacts, full PCR
products and read geometry remain open.

```
{{scene: chem.pcr1_forward_contact()}}
```

### PCR2 primer inputs and paired-end acquisition

The associated manuscript’s “Library construction” section assigns the
post-PCR1 aliquot to a second PCR. Its two structural primer inputs now
use the SBS3 and SBS12 arms from published Table S2. The reverse primer
drawing shows the table’s CTACCAGG index example. The actual index
assigned to each assay, PCR1 duplex architecture and PCR2 landing sites
remain open. The paired-end sequencing plan records that the first six
bases of Read 1 carry the T7-adapter sample barcode, as stated in the
original data-processing Methods. Full read lengths and index acquisition
cycles remain unresolved.
[Published Supplemental Information](https://ars.els-cdn.com/content/image/1-s2.0-S1097276515008631-mmc1.pdf)
[Associated manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC4707994/)

### Representative PCR2 product with both indices

The conditional PCR1 substrate below assumes a full copy with both Table
S2 priming arms and the sample-index region retained from the T7 adapter.
Copying from the Table S2 PCR2 reverse and forward primers in succession
places the assay index beside P7 and leaves the T7 sample index next to
SBS3. The genomic insert stays unknown. The two displayed index sequences
are examples from Table S2. Actual per-library index pairing, occupied
sites and sequencing-primer placement remain open.
[Published Supplemental Information, Table S2](https://ars.els-cdn.com/content/image/1-s2.0-S1097276515008631-mmc1.pdf)

```
{{scene: chem.indexed_library_reference()}}
```

### PCR1 reverse primer contact

The published Table S2 reverse primer ends with the RT-primer arm.
The private schematic checks its 20-base match to the complementary
arm on the daughter produced by conditional forward extension.
The reference assumes that the initial cDNA retained the SBS3-derived
contact and that extension copied through to the RT-primer arm.
The actual occupancy and full PCR1 product remain open.
[Published Supplemental Information, Table S2](https://ars.els-cdn.com/content/image/1-s2.0-S1097276515008631-mmc1.pdf)

### First-strand synthesis handoff

The associated Mint-ChIP methods §6 delegate reverse transcription to
SuperScript III First-Strand Synthesis SuperMix 18080-400 and specify
the custom Table S2 random-hexamer primer. The corresponding
manufacturer sheet MAN0001347 Rev. A.0, p. 2, shows a distinct
primer-annealing setup, addition of first-strand reaction and enzyme
mixes, and heat termination. All four assay branches preserve the
primed IVT RNA through synthesis and route the heat-terminated
preparation into the study's 1× SPRI cleanup. The historical guide
revision, primer occupancy, actual copy lengths and exact run
configuration remain unresolved.
[SuperScript III First-Strand Synthesis SuperMix instructions](https://documents.thermofisher.com/TFS-Assets/LSG/manuals/superscript_firststrandsupermix_man.pdf#page=2)

Table S2 of the published supplement specifies the SBS3 and SBS12 arms of
PCR2. The private graph now checks both primer contacts on complementary
full-length PCR1 reference products. The P5 tail and the P7/index 2 tail
remain outside their annealed contacts. These views use conditional
complete PCR1 strands and the printed example index. Actual PCR2 occupancy
and the index assigned to each antibody assay are unresolved.

[Published Supplemental Information, Table S2](https://ars.els-cdn.com/content/image/1-s2.0-S1097276515008631-mmc1.pdf)

Published Table S2 gives the T7 adapter example, and the Methods identify
HiScribe E2050S as the transcription kit. The kit's standard promoter
reference places initiation at the first G after the promoter. The
private transcription step now shows the resulting conditional RNA leader
and transcribed sample index. This retains the index identity while
leaving the native initiation distribution, transcript extent and actual
sample allocation unresolved.

[NEB HiScribe reference](https://www.neb.com/en-gb/protocols/standard-rna-synthesis-with-hiscribe-t7-quick-high-yield-rna-synthesis-kit-neb-e2050)

### Two-stage post-PCR2 cleanup

The associated manuscript's Library construction section describes double SPRI cleanup at 0.6× and 0.95× to recover 200–700 bp products. The inferred workup separates the excluded large-DNA bead fraction at the first ratio, carries the liquid to the second ratio, and recovers the retained library for QC. The paper does not establish exact molecular partition at either cutoff. [Library construction Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4707994/).

## Source follow-up

Published Library construction Methods state that libraries were quantified with Qubit, Agilent Bioanalyzer and/or KAPA KK4835. The graph shows the selected assay material consumed by an analytical step, with the instrument choice and assay amount left open for each library. Indexed production DNA stays on the pooling path.

### Checkpoint 3880 source follow-up

The defining T7-adapter ligation Methods state that the adapter is annealed and stored in frozen aliquots, then supplied as a measured contribution to the end-repair and ligation reaction. The graph now separates the selected adapter aliquot from the reserve while preserving the printed Table S2 index example and C3 block. The published per-assay index allocation and native sequencing contacts remain open. [Library construction Methods and Table S2](https://pmc.ncbi.nlm.nih.gov/articles/PMC4707994/)

### Checkpoint 4000 source follow-up

Agilent 600850 is a formulated PCR master mix. The polymerase, nucleotides and buffer now enter each of the two MINT-ChIP PCRs as components of its separate allocation. The individual concentrations and native primer contacts remain open. [Agilent 600850 manual](https://www.agilent.com/cs/library/usermanuals/public/600850.pdf#page=1)

The RNA isolation after post-IVT DNase now consumes the named Silane bead stock. The RNA eluate and unretained cleanup fractions are separate, and the recovered transcript preparation feeds reverse transcription. [Published Methods §5](https://pmc.ncbi.nlm.nih.gov/articles/PMC4707994/)

The End-It enzyme mix and Fast-Link ligase are distinct supplies added to
the same repair-and-ligation reaction. The defining Methods allow the
buffer from either kit and leave the selected buffer unassigned.
[Fast-Link manufacturer guide](https://arb-ls.com/download/epi_protocol/search/pdf/MA086E-Fast-Link-Kits.pdf)

### Matched archive example

The low-input K562 record assigns the NextSeq 500 and describes paired-end alignment. The submitter states that the provided FASTQs were already demultiplexed by adapter barcode and trimmed. Their first reported base therefore cannot independently verify the original six-base inline barcode boundary or reconstruct the assay index. [GEO GSM1918629, SRA experiment SRX1383875](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1918629)

## Conditional assay-index read contact

Table S2 and Figure S4B distinguish the six-base sample barcode at the
start of Read 1 from the eight-base PCR assay index on P7. The folded
reference checks the legacy Illumina multiplexing index primer on the
representative H3K27me3 PCR2 strand. It pairs along the SBS12 interval
and points into the unknown assay barcode. This placement leaves the
actual assay member, loaded primer and index cycle schedule open. The
default workflow starts from recovered H3K27me3 assay RNA. The full
four-assay preparation is expandable. No reads were sampled.
[Published Table S2 and Figure S4B](https://ars.els-cdn.com/content/image/1-s2.0-S1097276515008631-mmc1.pdf) · [Illumina Adapter Sequences, p. 30](https://dnatech.ucdavis.edu/sites/g/files/dgvnsk15531/files/inline-files/illumina-adapter-sequences_1000000002694-00.pdf#page=30)

## Exact Exp004-2 H3K27me3 archive match

GSM1918596 identifies the 500-cell, four-unit MNase K562 H3K27me3 sample from Exp004-2. The submitter labels its T7 adapter `Ad_BC05` and lists NextSeq 500. NCBI RunInfo maps the experiment SRX1383842 to paired run SRR2817285. The ENA descriptor gives a fixed 72-base deposited spot with application reads starting at 1 and 33. Those positions establish deposited 32-base and 40-base mates. GEO describes the FASTQs as already demultiplexed and trimmed, so the deposited layout leaves physical cycles, the assay index member and its index-read settings unresolved. Table S2 lists the possible T7 adapter barcodes without an explicit assignment to the `Ad_BC05` label. The separate Exp015-2 example above describes a different sample design. [GEO GSM1918596](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1918596) [NCBI RunInfo](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRX1383842) [ENA run descriptor](https://www.ebi.ac.uk/ena/browser/api/xml/SRR2817285)

## Continuous Read 1 and assay-index geometry

The selected IVT RNA includes the partial SBS3 interval upstream of the
six-base sample barcode. The inferred first-strand view retains both
copied intervals when RT reaches that arm. PCR1 forward primer pairing
is checked on that retained cDNA interval. The reverse primer pairs
after the first copy supplies the complementary RT primer arm.
PCR2 is derived from the retained PCR1 reference and the printed Table S2
primer arms. It puts the inline sample barcode directly after SBS3, as
specified by Figure S4B, and carries the separate assay index next to the
P7 end. The illustrated Read 2 register enters the random priming tract
before genomic sequence. Native occupied fractions, the exact sample
and assay barcode members and acquisition cycles remain open.
The native H3K27me3 archive material is already demultiplexed and
trimmed. No reads were sampled.
[Published Table S2 and Figure S4B](https://ars.els-cdn.com/content/image/1-s2.0-S1097276515008631-mmc1.pdf)
[Selected archive sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1918596)

## The two indexes in the retained assay library

Published Figure S4B identifies the T7 adapter barcode at the start
of Read 1 and the PCR assay barcode in a separate Illumina index read.
Table S2 supplies example adapter and indexing orders. The private
view now follows the six-base sample barcode from its attachment to
chromatin through transcription and reverse transcription. The
PCR2 product shows the independent eight-base assay index. The
matched H3K27me3 archive sample already has demultiplexed, trimmed
mates. Its deposited lengths and label do not assign the barcode
sequences or physical cycle masks for the selected preparation.

## Identifier scope review — 2026-12-20

🟢 Published Supplemental Information Table S2 (footnotes a and b) prints the
12 T7-adapter sample barcodes and 16 PCR assay barcodes used in the study.
The Figure S4 legend places the T7 barcode at the start of Read 1 and the PCR
barcode in the standard Illumina index read.

🟡 The ENA descriptor for SRR2817285 labels the matched H3K27me3 library
`Ad_BC05`. The reviewed sources do not say which listed member that label
denotes. A bounded sample of the first 20,000 records of each SRR2817285 mate
(32 and 40 bases) shows no dominant Table S2 barcode at the start of Read 1,
so the deposit has the inline barcode removed and cannot assign it. The
schematic therefore draws both identifiers as placeholders from their printed
families. Which member each library used is an open study-specific value, not
a claim that the information is absent. The index read uses standard Illumina
chemistry, drawn from the vendor reference as inferred. Untrimmed reads or an
author sample sheet would resolve the members.
[Published Table S2](https://ars.els-cdn.com/content/image/1-s2.0-S1097276515008631-mmc1.pdf) ·
[SRR2817285](https://www.ebi.ac.uk/ena/browser/view/SRR2817285)
