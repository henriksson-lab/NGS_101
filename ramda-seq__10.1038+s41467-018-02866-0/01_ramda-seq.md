# RamDA-seq — source notes

Defining paper: Hayashi et al., *Nature Communications* 2018, [doi:10.1038/s41467-018-02866-0](https://doi.org/10.1038/s41467-018-02866-0).

## Sources read

- 🟢 PMC5809388 full-text XML, Methods “RT-RamDA”, “Not-so-random primers”, “RamDA-seq”, and “Sequencing library information”.
- 🟢 Supplementary Note 1 and Supplementary Figure 1 in the paper's main supplementary PDF.
- 🟢 Supplementary Data 3 (`s41467-018-02866-0_supp_41467_2018_2866_MOESM6_ESM.xlsx`),
  the complete first- and second-strand mouse NSR ordering lists.

## Evidence trail

- 🟢 The first-strand pool contains 408 individually synthesized mouse NSR hexamers chosen to exclude exact rRNA matches; oligo(dT)18 is also present.
- 🟢 A representative matched pair is `1st_MmNSR_1` = `AAAGCA` and
  `2nd_MmNSR_1` = `TGCTTT`; the latter is the reverse complement in the published
  Supplementary Data 3 table. The page shows this pair as an ordering example,
  not as a replacement for the 408-member pools.
- 🟢 DNase I nicks cDNA in the RNA/cDNA hybrid. RNase-H-minus PrimeScript extends from nicked 3′ ends and displaces downstream cDNA; T4 gene 32 protein promotes displacement and protects displaced products.
- 🟢 Complementary second-strand NSRs and Klenow Fragment (3′→5′ exo−) make double-stranded cDNA.
- 🟢 Scaled Nextera XT tagmentation and 13 PCR cycles produce the original library; the advanced method uses 14 cycles.
- 🟢 Defining datasets used 76-cycle single-read NextSeq 500 sequencing. The protocol has neither cellular barcodes nor UMIs; the authors explicitly identify strand-displacement amplification as preventing their addition.

The 408+408 individual NSR sequences are supplied in Supplementary Data 3; the
full pool is not reproduced as an ordering list here.

## Bounded curation round 4 (2026-10-16)

Inspected: Published PMC5809388 JATS180–204, standard/advanced/C1 RamDA preparation and sequencing.

Added initial DNase I genomic-DNA digestion before RT and explicit unresolved fragments. Specified 13-cycle standard versus 14-cycle advanced library PCR; candidate Tn5 products no longer presumed discarded. Confirmed single-read76 acquisition.

Deferred: Original NSR tables, pre-/post-tagmentation cleanup, concurrent nicking/RT representation; C1 variant is separate and its JATS 130°C wording needs PDF verification before interpretation. This pass does not establish a complete source review or publication-wide absence.

## Native graph migration (2026-10-18, batch04)

Inspected three published originals: PMC5809388 JATS Methods175–204 (standard,
advanced, C1 context and sequencing), original MOESM1 Supplementary Note1 pp.1–2
(coupled RT/nicking/displacement), and original MOESM6 Supplementary Data3
`Mouse NSR` rows1/410 (representative complementary ordering pair). The bundle
scraper returned251 hits in3hit-files; hits are reading pointers, not facts.
The full408-member pool was not independently transcribed in this pass.

The graph selects the standard plate13cycle method. DNaseI digestion and ERCC
spike-in precede a coupled RT-RamDA reaction with retainedDNaseI, PrimeScript and
gp32, not separate reagent additions for completedRT then nicking. SampleRNA,
ERCCRNA, nickedDNA and displacedssDNA are independent populations. Klenow makes
a role-level duplex beside carriedRNA/fragments. Source15µlAMPure recovery and
direct6µlTagmentDNA Buffer elution precede scaledXT tagmentation. Actual native
transferred strand/gap classes enter13cyclePCR, then1.2×AMPure/24µlTE recovery.
Nonamplifiable products have unresolved physical fates. IndividualRNA/hydrolysis
partition through beads is unassigned; the retained cDNA drawing is not a claim
of complete removal of those species.

The old canonical XT shell/index widths and exact primer set were model assumptions.
Native ends/index features now have unknown encoding/width; positive single-read76
is retained without guessed index acquisition. Source-linked exact historicalXT
manual/loadedstrands, completeNSRpools, advanced andC1 reconstruction remain deferred.
No originalPDF resolution of C1's printed130°C wording was attempted. Two prior
constant-equals-itself tests were replaced by source transcription checks for the
representative complementaryNSRs; missing external tables skip those tests.

## Standard plate tagmentation

The defining Methods delegate tagmentation to Nextera XT with a reduced
reaction volume, followed by 13 PCR cycles. The period Illumina Nextera
XT guide 15031942 v03, pp. 12–13 and 21, distinguishes tagged DNA before
PCR from the dual-indexed PCR product. Illumina's February 2016 sequence
reference 1000000002694 v01 p. 12 prints the two different transposase
adapter arms and both indexing-primer frameworks. In the inferred mixed-arm
example, the opening extension hold produces a filled duplex. Each constant
3′ index-primer handle pairs to its corresponding copied adapter arm. The
amplified example retains those handles and the mosaic ends and shows the
index intervals symbolically. The same-ended and incompletely filled
classes remain outside this particular duplex view. Core cDNA bases,
study kit lot, exact index members and index acquisition remain open.
The standard Nextera XT Read 1 primer has a full computed contact across
the S5 arm and mosaic end of the retained library diagram. This inference
places read entry into the cDNA interval. 🟡 (2026-12-20) The standard Nextera
Index 1 and Index 2 (reverse-complement workflow) read primers are also declared
and land on the inferred library; the transposome input now carries the standard
S5/S7 transferred strands and mosaic-end complement (Adapter Sequences v01), marked
inferred. 🔴 Hayashi et al. report only a 76-cycle single read and do not print the
Nextera XT index member used in each well or the index-read cycles, so index windows
stay symbolic and the index roles stay unacquired in the plan. No public sequencing reads were examined.
Oligonucleotide sequences © 2016 Illumina, Inc. All rights reserved.
[Illumina Nextera XT guide v03](https://genome.med.harvard.edu/documents/libraryPrep/IlluminaNexteraXTProtocol.pdf)
[Illumina Adapter Sequences v01](https://github.com/NCBI-Hackathons/OnlineAdapterDatabase/blob/master/datasources/illumina-adapter-sequences_1000000002694-01.txt)

The published sequencing Methods use a MultiNA estimate to allocate
individual Nextera XT libraries to the pool. The pooled material is
then sampled for Bioanalyzer sizing and KAPA quantification before
the remaining pool goes to NextSeq. The schematic now shows the
physical contributions and analytical branches separately.
[Published sequencing Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC5809388/)


The standard plate method delegates the Nextera XT workup to the
manufacturer. The regional adapter-bearing strand and other tagged
classes remain in that mixture through neutralization and into PCR.
Study-specific end occupancy and individual fragment recovery are
unassigned.

The standard plate procedure follows the Nextera XT kit with its stated
13 amplification cycles. The guide's initial extension hold receives
the neutralized tagmentation material and the indexing stocks. The
diagram carries this mixture into cycling in the same tube. The selected filled fragment has both checked local contacts. Population-wide
occupancy and exact native stock orders remain open.


### Representative first- and second-strand sequence

The two NSR orders come from the mouse table in Supplementary Data 3.
The first exact oligo pairs to a compatible RNA window with physical
uridines. The retained regional first-copy example preserves its 5′ primer
and a distinct downstream site compatible with the second NSR. Klenow can
extend from that site toward the first copy's 5′ end. This illustrates one
productive local pairing and shows its duplex through bead recovery. It
does not assign either register to a particular transcript or assert that
the independent nicked, displaced, or unextended products share that
geometry. All 408 first-strand mouse NSRs match Ozsolak Supplemental
Table S3 by row number. In Supplementary Data 3, each second-strand
member is the reverse complement of the first-strand member of the same
number. Armour supplies the paired pool design precedent. Its older
amplification tails do not appear in the RamDA orders.
[Defining Methods and Supplementary Data 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC5809388/) ·
[Ozsolak et al.](https://doi.org/10.1101/gr.102129.109) ·
[Armour et al.](https://doi.org/10.1038/nmeth.1360)

The zero-hour mouse ES sample RamDA_00h_G03 links GEO GSM2608694 to the
single-end NextSeq 500 run SRR5516758. In biological spot rows 1–4,096,
the archived reads span 35–76 bases. Exact searches for the reverse-
complement mosaic end and the first 25 bases of each reverse-complemented
Nextera read-primer region found no matches in either 2,048-spot block.
The source reports 76 acquisition cycles and describes analysis-time adapter
trimming and length filtering. Pre-deposit handling and native adapter
identity remain open.
[GEO sample GSM2608694](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2608694) ·
[ENA run SRR5516758](https://www.ebi.ac.uk/ena/browser/view/SRR5516758)
