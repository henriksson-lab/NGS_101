# PicoPLEX DNA-seq

## Defining source

🟢 Rubicon Genomics, *PicoPLEX™ DNA-seq Instruction Manual — Single Cell Library Preparation for Illumina® NGS Platforms*, QAM-106-002 (Cat# R300381, 48 reactions). The PDF is hosted by Takara Bio, which acquired Rubicon (file name `PicoPLEX-DNA-seq-Manual-QAM-106-002-updated(RB3381).pdf`), but every page of the manual is footed QAM-106-002 and carries Rubicon branding. SurePlex is a related commercial WGA implementation and is not merged into this page.

Sections read (2026-10-17, text twin plus rendered pp. 3, 7 and 17): Product Description, Kit Contents, Principle and Figure 1, Workflow, Getting Started, Starting Material, Dual Index Plate and Figure 4, Cell Lysis, Pre-Amplification and Library Amplification protocols, Library Processing (pooling, AMPure XP), Library Quantification, Sequencing Recommendations, Analysis of the Sequencing Reads, and Appendix 2 with Figure 7. The oligo scraper found no hits because the only printed sequences are 8-nt indexes.

## Supported adapter footprints

QAM-106-002 recommends the KAPA Library Quantification Kit on the
purified PicoPLEX pool and describes that assay as measuring molecules
with Illumina adapter sequence on both ends. The matching KAPA primer
pair targets these P5- and P7-side intervals, written 5′→3′ as ordered.

| KAPA primer | Sequence |
|---|---|
| Primer 1 | `AATGATACGGCGACCACCGA` |
| Primer 2 | `CAAGCAGAAGACGGCATACGA` |

The inferred A1 product carries those intervals alongside the
D501/D701 index pair. The selected aliquot is checked by separate qPCR
after pooling and bead cleanup. The manual elutes DNA from the washed
beads in TE and transfers the cleared eluate to a fresh tube before
quantification. The 2013 TruSeq pooling guide identifies
the matching CD index names. The current Illumina CD table establishes
strand convention for Illumina’s own products. These references do not
assign a complete R300381 production primer, the physical extent
beyond each qPCR footprint, or a full Read 1 or Read 2 primer-binding
site. The boundaries between those footprints and the index intervals
remain unassigned. The plate’s physical indexes and instrument’s acquired
index reads are separate claims.
[QAM-106-002, pp. 7 and 14–15](https://takara.co.kr/file/manual/pdf/PicoPLEX-DNA-seq-Manual-QAM-106-002-updated%28RB3381%29.pdf)
[KAPA KR0405 v8.17, Product Description](https://rochesequencingstore.com/wp-content/uploads/2017/10/KAPA-Library-Quantification-Kit-for-Illumina.pdf)
[TruSeq Pooling Guide, 15042173 Rev A](https://content.protocols.io/4cfjcke.pdf)
[Illumina TruSeq CD indexes](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/CDIndexes.htm)

### Matched human library evidence

The GM12878.QRP benchmark states that its human nuclei libraries used
R300381 and the supplied indexing primers. The ENA record for SRR4012089
(SRX2005591, NextSeq 500) labels the deposited run SINGLE. I checked the
first 50,000 complete reads in a four-megabyte compressed range from the
ENA FASTQ. The records were 50 or 60 bases long. Ten 60-base reads had
the shared 12-base Illumina motif `AGATCGGAAGAG` near their ends. The
longest exact match to the tested TruSeq Read 2-side adapter was 17 bases.
There was no 20-base match to that arm or complete read-through to a
terminal P5/P7 sequence. The short shared interval supports a potential
read-through motif and does not assign a physical order, opposite mate,
index cycles or full termini.
[SCI-seq original, Standard Single Cell Library Construction](https://pmc.ncbi.nlm.nih.gov/articles/PMC5908213/)
[ENA experiment SRX2005591](https://www.ebi.ac.uk/ena/browser/view/SRX2005591)

🟡 **Read-backed quasi-random interval and Read 2-side arm (2026-12-20).** A second
bounded check took the first 8,000,001 bytes of the ENA FASTQ (424,717 complete
reads; data and manifest under `$CHEM_DATA/read_samples/picoplex_SRR4012089/`).
119 reads contain `AGATCGGAAG`. At each of the ten positions −11 to −2 before it,
at least 95% of reads have A or C; position −1 is mixed (all four bases); the
position −12 and beyond are genomic. Six of eight read-throughs of 16 or more
bases continue as the TruSeq Read 2-side adapter, the longest as
`AGATCGGAAGAGCACACG`. On the primer strand this is a quasi-random 3′ end of
one N followed by ten K (G/T), i.e. {{= picoplex_dna_seq.QUASI_RANDOM_CYCLES }}
bases, matching the manual's {{= picoplex_dna_seq.QUASI_RANDOM_CYCLES }}
quasi-random cycles, and a common tail whose 3′ end is
`{{= picoplex_dna_seq.COMMON_TAIL_3PRIME }}`. Because the index PCR primer anneals
within the tail, the bases next to the quasi-random interval are the tail's own
3′ bases. The schematic therefore draws the library as TruSeq HT sequence
(P5 arm, Read 1 site, Read 2-side adapter, P7 arm; the period Rubicon quick
protocol identifies the plate indexes as TruSeq HT words) with N + 10 K and its
copied complement, all marked inferred. Not established: the 5′ bases of the
common tail, whether the same tail is used at the Read 1 end (Figure 1 suggests
so, and the TruSeq Read 1 site ends in the same 13 bases `GCTCTTCCGATCT`), and
which arm bases come from the tail rather than the indexing primers. The single-read
deposit with 15 dark cycles cannot show the Read 1 junction. Rubicon prints
neither the quasi-random primers nor the indexing primers.

## Molecular workflow

🟢 **Lysis.** One to ten cells (no more than 2.5 µL of carry-over PBS), or 6–60 pg of purified DNA, are made up to 5 µL with Cell Extraction Buffer. 5 µL of Extraction Enzyme Dilution Buffer/Cell Extraction Enzyme master mix is added, and the reaction is incubated at 75 °C for 10 min, 95 °C for 4 min, then held at 22 °C. The positive control is 15 pg of reference DNA; the negative control is 2.5 µL of PBS or TE.

🟢 **Pre-amplification**, in the same tube. 5 µL of Pre-Amp Buffer/Enzyme master mix is added (15 µL total). Cycling: 95 °C for 2 min, then 12 cycles of 95 °C 15 s, 15 °C 50 s, 25 °C 40 s, 35 °C 30 s, 65 °C 40 s and 75 °C 40 s, then a 4 °C hold. The manual says that "proprietary quasi-random primers bind to selective sites on the gDNA and, through a linear amplification, create a highly reproducible library". Figure 1 draws primers with a common tail, and an "accumulating hairpin library".

🟡 The manual does not name the Pre-Amp Enzyme or say that it displaces strands. The catalogue description "displacement DOP-PCR" therefore does not come from this manual, and earlier versions of this note were wrong to mark it 🟢.

🟢 **Library amplification**, in the same tube. 30 µL of Amplification Buffer/Enzyme master mix is added, with EvaGreen/fluorescein if amplification is monitored, followed by 5 µL from one well of the Dual Index Plate (50 µL total). Cycling: 95 °C for 4 min; 4 cycles of 95 °C 20 s, 63 °C 25 s and 72 °C 40 s; 7 cycles of 95 °C 20 s and 72 °C 55 s (fluorescence is read during these cycles); then a 4 °C hold.

🟢 **Dual Index Plate** (Figure 4 on p. 7, repeated as Figure 7 on p. 17; checked against the rendered figure). Rows A–H hold i5 D501–D508 and columns 1–6 hold i7 D701–D706, giving 48 pairs; wells A7–H12 are blank. The sequences below are transcribed in `picoplex_dna_seq.I5_INDEXES` / `I7_INDEXES`, and the self-test checks them against the source text:

- i5: {{= ", ".join(f"{k} {v}" for k, v in picoplex_dna_seq.I5_INDEXES.items()) }}
- i7: {{= ", ".join(f"{k} {v}" for k, v in picoplex_dna_seq.I7_INDEXES.items()) }}

The original Rubicon plate map and both rendered tables in the Takara 112917
manual agree on the 14 index words, including D501/D701 in well A1. The map
identifies each index combination on the reagent plate. The production primer
bodies and their footprints on the DNA remain open.
[Rubicon QAM-113-001 plate map](https://www.takara.co.kr/file/manual/pdf/Dual-Index-Plate-Map-FINAL.pdf)

🟡 The period Rubicon QAM-111-002 quick protocol §C.6 explicitly identifies the printed eight-base indexes as TruSeq HT. The amplification step shows the well A1 D501/D701 example with inferred strand placement using the matching TruSeq CD index convention. The KAPA quantification assay supports P5-side and P7-side footprints on the retained library. Their origins in the production primers, full primer orders and binding sites remain open. [Rubicon QAM-111-002 quick protocol](https://www.moldiag.in/wp-content/uploads/2016/06/QAM-111-002-PicoPLEX-DNA-seq-Kit-Quick-Protocol-final.pdf#page=1)

🟢 **Pooling and cleanup.** Equal-volume aliquots are pooled, typically 10 µL from each library. The manual gives −20 °C as an option for storing the remainder of each library. A 100 µL aliquot of the pool is purified with 100 µL of AMPure XP (1:1 in the example). The beads are washed twice with 300 µL of 80% ethanol, dried at 37 °C and eluted in 50 µL of TE. The manual warns against QIAquick and other silica columns because they leave primers behind. Libraries are quantified by KAPA qPCR, calculated at 300 bp, or on a Bioanalyzer high-sensitivity chip.

## Final library and reads

The kit manual instructs the reader to dilute the separate KAPA qPCR aliquot
50,000- to 500,000-fold. The result estimates the amount of clusterable
library using a 300 bp reference size. After quantification the recommended
MiSeq v3 example combines the retained pool with PhiX for diversity. The
16 pM starting concentration assumes a 300 bp average library, and the
manual warns that shorter fragments in a broad distribution tend to cluster
more efficiently. The diagram carries the same A1 sequence window through
the loading mixture into a representative strand in a flow-cell cluster.
Surface attachment and primer contacts remain open. These recommendations
describe the generic kit example.
[Rubicon QAM-106-002, Library Quantification and Sequencing Recommendations, pp. 14–15](https://takara.co.kr/file/manual/pdf/PicoPLEX-DNA-seq-Manual-QAM-106-002-updated%28RB3381%29.pdf)

🟢 The library spans "~300 to 1000 bp total size (~200 to 900 bp insert size)". Sequencing uses standard Illumina reagents for multiplexed libraries; a suggested starting load is 16 pM on MiSeq v3 with at least 5% PhiX. The manual sets no read lengths. Indexes are 8 nt.

🟢 The manual describes quasi-random bases in the first {{= picoplex_dna_seq.QUASI_RANDOM_CYCLES }} cycles and recommends trimming the first {{= picoplex_dna_seq.TRIM_BASES }} bases for alignment or starting acquisition at base 15. The first number describes the early read composition. The larger value is the recommended analysis exclusion. The exact length of the physical primer-derived segment remains open. The separate input-range wording discrepancy is still retained.

Rubicon does not print the quasi-random primers or the complete amplification oligos. The read-backed interval above supplies the quasi-random 3′ end (N + 10 K) and the 12-base 3′ end of the common tail; the tail's 5′ bases and the primer-arm boundary are not disclosed.

## Open questions

- Pre-Amp Enzyme identity and mechanism, including whether it displaces strands (not stated in the manual).
- Common-tail 5′ bases and whether the Read 1 end carries the same tail (the read-backed 3′ end `CTCTTCCGATCT` is shared by the TruSeq Read 1 and Read 2 sites). A paired-end PicoPLEX deposit without dark cycles would show the Read 1 junction.
- Independent confirmation of index strand placement in the Rubicon kit and assignment of full primer and adapter orders.

## Procedural source review

- The cited Illumina *TruSeq Sample Preparation Pooling Guide* 15042173 Rev. A, May 2013, covers indexed adapter sequences and compatible dual-index wells. Its pp. 5–9 identify the matching TruSeq names and the A1 pair. [Pooling guide](https://content.protocols.io/4cfjcke.pdf#page=5)
- Illumina *Adapter Sequences* 1000000002694 v22, TruSeq DNA and RNA CD Indexes, describes its i5 and i7 adapter strand and the platform-dependent i5 sample-sheet orientation. This is the basis for the inferred PicoPLEX index display. The source describes its own products; only its index strand convention is used for PicoPLEX. [Illumina Adapter Sequences](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/CDIndexes.htm)
- The kit manual back page cites US Patent 8,206,913 as patent coverage. Example 30 describes PicoPlex whole-genome amplification with a separate unindexed final amplification. Table VII gives example oligos for single-genome amplification. Neither establishes the complete revision-specific R300381 NGS primer orders. [US8206913B1](https://patents.google.com/patent/US8206913B1/en)

### Preserve the selected member through pooling

In the manual’s well A1 example, D501 and D701 occupy separate index
windows with inferred strand placement. The pool and cleanup views now
follow that same example alongside libraries with other index pairs.
An individual member's recovery is schematic. The common primer
handles and complete acquisition settings remain open. The separated KAPA
qPCR contacts provide independent evidence for the depicted outer-region footprints.

### Reported human GM12878.QRP sequencing program

The published Vitak et al. Methods identify the GM12878 QRP comparator as
isolated single nuclei amplified with Rubicon R300381 and its supplied
index primers. The authors monitored amplification with SYBR Green and
stopped it in mid-exponential phase. The kit drawing follows the Rubicon
manual’s example A1 pair. The study-selected wells and full primer orders
remain open. [Published SCI-seq Methods, Standard single cell library construction](https://link.springer.com/content/pdf/10.1038/nmeth.4154.pdf)

For the QRP libraries the original Methods describe standard Illumina
sequencing primers on a NextSeq 500. The authors skipped a G-enriched
prefix with 15 dark Read 1 cycles, then imaged 50 Read 1 cycles and 10
cycles for each index. The matched GM12878 run SRR4012089 is deposited as
single-read. The earlier bounded FASTQ check found a mixture of deposited
lengths and a short shared adapter motif. The instrument cycle schedule
comes from the original Methods. The two physical library termini are
drawn 🟡 inferred at the first base of the KAPA P5 footprint and the last base of the
KAPA P7 footprint (the termini of a standard P5/P7 library, supported by the
read-through motif above; extra outer bases are not excluded). The positions of the eight-base indexes within the ten imaged cycles
remain open. [Published SCI-seq Methods,
Library quantification and sequencing](https://link.springer.com/content/pdf/10.1038/nmeth.4154.pdf) ·
[ENA SRR4012089](https://www.ebi.ac.uk/ena/browser/view/SRR4012089)

NCBI SRA lists `GM12878.QRP.bam` as the original submission and separate
normalized SRA and SRA Lite objects for SRR4012089. The run carries the
GRCh37 assembly and 152,249,128 stored spots. This metadata distinguishes
the submitted BAM from the ENA FASTQ previously checked. It gives no
adapter clipping procedure or quality-filtering settings. No sequence
payload was opened in this pass.
[NCBI SRA experiment package](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=2881664&retmode=xml)

The SCI-seq inventor grant repeats the R300381 and supplied production
primer assignments, the modified amplification stop, and the NextSeq
QRP cycle program in Example 1. Its sequencing primer order table
belongs to the separate Example 2. That table leaves the GM12878.QRP
primer orders and physical library ends unassigned.
[SCI-seq inventor grant, Example 1](https://patentimages.storage.googleapis.com/17/e9/19/23cb7be5771996/US11535883.pdf#page=70)

The independently verified Takara R300381 manual printed 112917 preserves
the A1 index pair, the 11-cycle compositional guidance and the 14-base
trim recommendation. Its Figure 4 and corresponding text keep the
proprietary kit primer stock distinct from compatible Illumina index
names. This later manual supplies a same-catalogue comparison. The exact
native stock orders and physical termini remain open. No reads were
sampled during this follow-up. [Takara SMARTer PicoPLEX DNA-seq Kit User Manual, pp. 10 and 17](https://www.ys-bio.cn/app/wp-content/uploads/2019/03/SMARTer-PicoPLEX-DNA-seq-Kit.pdf)
