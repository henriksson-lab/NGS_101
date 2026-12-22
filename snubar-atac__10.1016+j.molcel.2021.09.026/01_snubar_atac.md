# SNuBar-ATAC — research notes

Defining source: Wang *et al.*, [10.1016/j.molcel.2021.09.026](https://doi.org/10.1016/j.molcel.2021.09.026).

## Evidence used

- 🟢 Each sample is first tagmented with Illumina TDE1 and then receives an SBO oligo before nuclei are pooled for 10x single-cell ATAC (original STAR Methods, JATS lines 185–191).
- 🟢 The oligo contains a sequence complementary to the transposome universal tail, a sample barcode, UMI and PCR handle.
- 🟢 The sample tag is molecularly distinct from the later 10x droplet cell barcode.
- 🟢 The [open author manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC8611914/) identifies the SNuBar-ATAC barcode oligo (`SBO`) as a CST arm complementary to the Tn5 transposome universal tail, a sample barcode plus UMI, and a PCR handle. Its separate ATAC and RNA co-assay oligo (`SBOC`) adds a poly(A) capture tail; that tail is not evidence for the ATAC-only SBO.
- 🟢 The original article's STAR Methods (JATS lines 187–193) print the ATAC-only SBO family as `CCTTGGCACCCGAGAATTCCANNNNNNNN-(N)18-CTACTCTGCGTTGATACCAGACGCTGCCGACGA`: an eight-base UMI, eighteen-base sample-barcode window and source-known CST arm. They also print the TruSeq RPIX barcode-library primer `CAAGCAGAAGACGGCATACGAGATNNNNNNGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA`, P5 primer `AATGATACGGCGACCACCGAGATCTACAC`, custom Read 1 and i5 primers. The oligo family and two PCR primers are displayed on the public page.
- 🟢 After GEM cleanup the ATAC and SBO barcode templates are separated, PCR-amplified as distinct libraries, and mixed 8:2 for sequencing (JATS lines 191–193). The public final-library panel shows the ATAC branch; the reaction graph also shows the separate SBO library.
- 🟢 Table S1 and Methods S1 are gated on the PMC download route but were obtained from the publisher (Document S1, see the 2026-10-17 follow-up below). Table S1 lists 96 individual eighteen-base sample barcodes; the generic model keeps the N18 window. The author code repository is for demultiplexing and does not itself establish synthesis modifications.

## Bounded pass 2026-10-17 (round breadth-first-19)

Inspected: PMC8611914 JATS Results line 85 (SBO parts, delivery), STAR Methods lines 185–193 (tagmentation/SBO, 10x loading, AMPure separation, ATAC and barcode PCRs, 8:2 mix, spiked primers), line 205 (FASTQ layout), key resources lines 769–777.

- 🟢 Barcode-library reads (line 205): the 16-bp cell barcode comes from the Index 2 FASTQ; the first 18 bp of Read 1 are the sample barcode, followed by the 8-bp UMI. The ATAC library uses a single "Chromium i7 Sample Index N, Set A" with SI-PCR Primer B (line 193).
- 🟢 Templates are separated by 1.2X AMPure after Dynabead cleanup: ATAC template on beads, barcode supernatant raised to 1.8X (line 191).
- 🟡 Model correction: both final libraries were previously generic shells — the ATAC branch had an invented 8-nt i5 sample index with the cell barcode inside the insert, and the SBO branch a TruSeq Read 1/dA/Read 2 dual-index library. The SBO library is now assembled from the printed oligos: P5 – 16-bp cell barcode – CST complement (`TCGTCGGCAGCGTCTGGTATCAACGCAGAGTAG`, printed as the spiked custom Read 1 primer, line 193) – N18 sample barcode – N8 UMI – handle complement – RPIX arm – 6-nt i7 – P7. The spiked I5 index primer equals the SBO CST arm, so it reads the cell barcode. The ATAC branch places the cell barcode in the i5 position.
- 🟡 Derived: only the 3′-terminal 14 nt of the CST arm ({{= nextera.S5_RC }}) are complementary to the Nextera S5 tail carried by TDE1/Tn5-ME-Ap; the remaining CST bases are not complementary to the printed transposome adapters. The article's "complementary to the transposome universal tail" therefore refers to that 14-nt overlap.
- 🟡 Inferred, not inspected: the cell-barcode junctions with P5 and S5/CST (10x gel-bead oligo, guides CG000168 Rev A / CG000209 Rev D) and the ATAC i7 index length. Not found in the inspected Methods: the SBO library's Index 1 primer and acquired cycle counts. *(Superseded by the follow-up below: junctions, i7 length and run lengths are now source-stated; the RPIX arm carried a transcription error.)*

## Bounded follow-up 2026-10-17 (round deferred-followup-02)

Obtained from the Cell Press CDN (the article is free to read at the publisher):
Document S1 `1-s2.0-S1097276521007954-mmc1.pdf` (Figures S1–S5, Tables S1–S2,
Methods S1), Document S2 `…-mmc3.pdf` (version of record plus supplements) and Table S3
`…-mmc2.csv` (chromVAR motif results; no chemistry). Inspected: Document S1 Figure S1A
(text lines 28–88), Table S1 (lines 1896–2295), Methods S1 SNuBar-ATAC (lines
2561–2777); Document S2 STAR Methods lines 1672–1698 and 1750–1751.

- 🟢 Figure S1A prints the 10x cell-barcode primer as
  `AATGATACGGCGACCACCGAGATCTACAC-N16-TCGTCGGCAGCGTC`, the ATAC i7 primer as
  `CAAGCAGAAGACGGCATACGAGAT-I8-GTCTCGTGGGCTCGG` ("-I8-: 8bp index") and the RPIX primer
  with `-I6-`. The cell-barcode junctions and the 8-bp ATAC i7 index are therefore no
  longer drawn as inferred; the 10x guides themselves remain unread.
- 🟢 Methods S1 step 10: libraries mixed 4:1–20:1 (STAR Methods: 8:2) for NextSeq; custom
  Read 1 and I5 index primers spiked; "Read 1: 50bp, Read 2: 50bp, Index 1: 8bp, Index 2:
  16bp" — now the page's declared run lengths. Step 7: ATAC SI-PCR 9–12 cycles then
  0.4X/1.2X; barcode PCR with KAPA HiFi HotStart ReadyMix, RPIX and P5, 8–10 cycles, then
  1.5X SPRIselect. GEM incubation: 72 °C 5 min, 98 °C 30 s, 12 cycles of 98/59/72 °C.
- 🟢 Table S1 caption: each SBO is a 21-bp P7-PCR handle, 8-bp UMI, 18-bp sample barcode,
  19-bp universal sequence and 14-bp CST. All 96 printed rows have that 80-nt layout. The
  14-bp CST is the reverse complement of the Nextera S5 tail ({{= nextera.S5 }}), which
  settles the earlier derived 14-nt overlap; the model now splits the tail accordingly.
- 🟡 Model correction: the RPIX inner arm was transcribed with an extra C
  (`GTGACTGGAGTTC` before the handle); the printed primer has `GTGACTGGAGTT`
  (JATS line 771, Methods S1, Document S2 line 1694). The arm is now derived from the
  printed primer by construction.
- 🟢/🟡 Published discrepancy, shown on the page: Figure S1A's final barcode library
  prints `…CCAAGGTTGAGGTCAGTG-I6-…`, the 12 bases after the handle written in reverse
  relative to the RPIX primer printed in the same figure, STAR Methods and Methods S1
  (which give `…CCAAGGAACTCCAGTCAC-I6-…` on that strand). The model uses the primer.
- 🔴 Not named in Methods S1: an Index 1 or Read 2 primer for the SBO library (its RPIX
  index is 6 nt while Index 1 runs 8 cycles).
- 🟡 2026-12-20: the RPIX arm plus SBO handle equals the Illumina TruSeq Small RNA PCR arm
  (`{{= illumina.TRUSEQ_SMALL_RNA_PCR_ARM }}`, checked in `chem.py`). The page now draws the
  TruSeq Small RNA index-read and Read 2 sites as inferred standard-primer contacts: 10x
  CG000477 Rev E (p. 72) sequences Small RNA Read 2 libraries on NextSeq 500/550 with standard
  primers. Index 1 reads the six RPIX bases and then two P7 bases; Read 2 reads the UMI, then
  the sample barcode. Whether the authors used those SBO reads is not stated.
- Deferred: 10x CG000168 Rev A / CG000209 Rev D, SNuBar-ARC branch, author code, a second
  independent pass on Documents S1/S2.

## Protocol boundary

SNuBar-ATAC adds pre-pooling sample identity to the standard 10x ATAC library; the parent 10x chemistry remains separately documented.

## Local chemistry ownership migration — 2026-10-18

Re-read published Document S1 Figure S1A (rendered original, PDF page 3; text lines
28–88) and ATAC Methods S1 steps 3–10 (lines 2617–2777), plus the original STAR
Methods in PMC8611914 (lines 185–193). The bundle primer scraper was run and its
ATAC primer/SBO hits checked against those passages. Two originals were inspected.

The local graph now owns both PCR reactions, their printed primers and separate
read plans. Figure S1A step 3 supplies the actual pre-PCR templates, before the
RPIX or indexed P7 tails are installed; exact PCR geometry checks inward primer
landing on these substrates. P5/CB16/S5 is already installed by GEM amplification.
The figure's ATAC forward primer is distinct from the longer P5 SBO-library
primer. A source test checks the figure's P7-I8-S7 ATAC reverse-primer notation,
which cannot match the shared guard's literal N8 sequence. Its narrow exception
does not cover any other oligo or assign an individual Set A index.

The graph now draws SBO hybridization through the 14-base CST/S5 complement with
the remaining SBO tail unpaired. It preserves the source's separate genomic and
SBO molecules; annealing does not covalently insert the SBO into genomic DNA.
Gap fill and single-primer linear amplification in GEMs precede template
separation and the two exponential PCRs, as in Figure S1A steps 2–4. Explicit
post-PCR SPRI selections expose their removed fractions. Other tagmentation
outcomes and ambiguous droplets have unresolved physical fates; computational
barcode exclusion does not establish a physical discard step.

ATAC read lengths remain 50/8/16/50. The SBO read plan now carries 50-cycle Read 1
and 16-cycle Index 2 itself, with the mixed run's acquired Index 1 and Read 2
shown as unplaced reads whose SBO primers/sites remain unresolved. The six-base
RPIX index is not expanded to eight bases. The existing public discrepancy
notice for Figure S1A's reversed RPIX final-library arm is preserved. Unknown
molecular regions no longer receive a shared 18-base placeholder length.

The historical 10x guide revisions, individual Set A index assignments, the ARC
variant and a full linked-source audit remain deferred. Ownership migration and
computed primer pairing do not establish enzyme outcomes or an accepted
missing-information conclusion.

## Post-GEM cleanup and the two PCR inputs

The SILANE cleanup feeds the first SPRI split. The first bead fraction supplies the ATAC PCR. The transferred supernatant goes through a separate SPRI capture and elution before the SBO PCR. The model follows Methods S1 step 6d, which assigns Buffer EB to the ATAC bead eluate and water to the SBO eluate. STAR Methods lists the buffers in the reverse order for those branch names. The detailed steps tie each buffer to a specific physical fraction. Capture and wash efficiency remain unresolved. [Published STAR Methods and Methods S1](https://doi.org/10.1016/j.molcel.2021.09.026)

### SBO library recovery before acquisition

Methods S1 step 9 retains the amplified SBO library on SPRIselect beads
while removing the supernatant, follows with two ethanol washes, and
transfers 30 µl after elution in 30.5 µl water. The schematic now shows
those transfers separately. The study leaves residual DNA and any
quantitation aliquot unassigned.

## Genomic and sample-tag templates in the droplet

Figure S1A shows the SBO’s 14-base contact on the tagmented genomic
end. The gap-filled genomic duplex and the intact SBO then appear as
separate molecules. The first-copy views pair each copied region to
its own input template. For the SBO, the inferred first copy retains
the sample barcode and molecular identifier, with the P5 and
cell-barcode overhang supplied by the GEM primer. Later amplification
and composition of the retained collection are shown separately.
The original CG000209 Rev D guide remains open. The SBO i7 and Read 2
contacts are drawn as inferred TruSeq Small RNA standard-primer sites.
[Published Supplementary Figure S1A and Methods S1](https://doi.org/10.1016/j.molcel.2021.09.026)
