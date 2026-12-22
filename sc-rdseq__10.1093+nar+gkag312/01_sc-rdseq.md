# sc-rDSeq

[Sun et al., sc-rDSeq: a robust and cost-effective full-length total RNA sequencing method for single cells reveals multilayered heterogeneity in drug-resistant lung cancer cells](https://doi.org/10.1093/nar/gkag312), Nucleic Acids Research2026.

## Conditional two-primer library from the second RT

Supplementary Figure S1 and Table S1 give the anchor and round-1 donor
PE1 region. The reverse complement of the printed round-1 PE1 segment
agrees with the last 24 bases of the anchor and extends it by six
bases. A selected aRNA fragment retaining that region can yield a
second-RT cDNA with a 30-base 3′ footprint for the PE1 indexing primer.
The complementary PE1-founded DNA then supplies the 21-base PE2
contact derived from the PE2-linked random RT primer. The displayed
conditional duplex preserves both sample-index positions. Its exact
cell barcode, UMI arrangement and native occupancy remain unassigned.

The single-cell NovaSeq layout is 50, 70, 8 and 8 cycles. Read 1 supplies
cell and molecular barcodes for filtering and deduplication. Read 2
supplies the transcript-derived sequence. The post-fragmentation Methods
still list 10 µL of eluate and 12 µL entering second RT. The selected
diagram preserves the fragment class while leaving the transfer and
the complete inherited upstream production route open. No reads were
sampled. [Published Methods, Library preparation and Sequencing](https://pmc.ncbi.nlm.nih.gov/articles/PMC13076218/)
[Supplementary Figure S1 and Table S1](https://doi.org/10.1093/nar/gkag312)

🟢 Closed three-original source pass: published PMC13076218 Introduction70–76/Methods98–142; published supplementary_data.pdf, actual FigureS1p2 and TableS1p20; published nested SupplementaryFile2 barcode-primer archive member `rDS_220.xlsx`, first-sheet header/rows1–6 only. Its first ordering is rDS1 `TGC GCA NNN`, with printed complement `NNN TGC GCA`. Other barcode XLS files, cost workbook, later Biomethods protocol, vendor and predecessor originals were not opened. Mandatory bundle-scraper pointers were verified against the selected originals. This is a private partial model.

## Preparation boundary

🟢 The defining article explicitly builds on inDrops, modifying capture-primer design and preparation. A selected220-member rDS pool and polyT5C8N are installed at4:1 onto three-round split-pool hydrogel primers. Two barcode rounds precede mixed capture-primer extension; UV release and ramped droplet RT capture RNA beyond poly(A) termini. Source IVT amplification feeds fragmented-aRNA/random-primed second RT and indexed PCR. This physical capture/factory/library boundary supports a distinct method beyond the lung-cancer application. The complete inDrops route between first RT and IVT remains delegated and unassembled. Main reference18 (lines416–420) identifies Zilionis et al.2017, [Single-cell barcoding and sequencing using droplet microfluidics](https://doi.org/10.1038/nprot.2016.154), locally registered as inDrop v2. This is a source-documented method-development/delegated-stage relationship only; no complete primer factory, readout or molecular constructor is inherited.

🟢 TableS1 gives acrydite primer `/5ACryd/iSpPC/CGATGACGTAATACGACTCACTATAGGGATACCACCATGGCTCTTTCCCTACACGACGCTCTTC`. Acrydite supplies hydrogel attachment and iSpPC is the photocleavable spacer; neither is an appended DNA nucleotide. FigureS1 shows T7-promoter/PE1 regions and three extension rounds. Star notation means **reverse complement**, not phosphorothioate. Main4:1 agrees with FigureS1's80%/20%. Complete barcode assignments and assembled bead molecules remain unassembled.

## Hydrogel primer factory

🟢 Begin with polymerized acrydite-primer hydrogels, prepared by cited methods, kept dark/UV-filtered. For each of the first two rounds, distribute6µl bead mixture with2.5×isothermal buffer/0.85mM dNTP into384 wells, approximately40,000beads/well. Add9µl50µM unique BC1 or BC2 primer;85°C2min/60°C20min. Add5µl extension mix carrying1.8U DNA polymerase/0.3mM dNTP in1×buffer;60°C60min. Add20µl stop buffer (100mMKCl/10mMTris8/50mMEDTA/0.1%Tween), room temperature10min. Before washing each round, save0.5µl beads in9.5µl water for QC. Collect/wash for single-stranded material as delegated, then perform the next split-pool round. Third-round priming uses the common50µM rDS/polyT5C8N mixture4:1 with otherwise similar operations.

🟢 Collect beads, wash twice with10mMTris8/0.1mMEDTA/0.1%Tween; apply0.25U/µl ExoI/1×buffer37°C60min/dark. Add10ml stop buffer/ice10min, wash and filter twice through70µm strainers. Source describes removing failed-extension material; the model does not assume perfect digestion specificity or pure completed primers. QC aliquots are UV-exposed10min and run on2%agarose. Production and destructive analytical fractions are distinct. Full polymerization, extension and pool compositions remain unassembled.

## Droplet capture and first amplification

🟢 Cells enter at300,000/ml in PBS/10%OptiPrep. Pellet100–150µl beads1500rcf2min and aspirate residual buffer before loading. The source150µl RT/lysis stock contains30µl10×StellarScript buffer,15µl200U/µl enzyme,10µl inhibitor,15µl1MTris8,10µl0.1MDTT,9µl10%IGEPAL,6µl25mM dNTP and55µl water. These are copresent components of one specified prepared stock; bead primers are not freshly added at RT. Carrier oil is3mlHFE7500/2%fluorosurfactant. Selected sc-rDSeq collection wells contain50µl carrier oil and receive20µl mineral oil after collection. Feed stocks, actual aliquots and remainders remain separate.

🟢 Generate1–3nl droplets, UV-expose collected emulsions365nm/6.5Jcm−2 on ice10min, then perform20cycles8°C12s/15°C45s/20°C45s/30°C30s/50°C15s. These are ramped-RT cycles. Combine2–3actual wells per tube, source1,000–3,000cells/sample. The subsequent route through IVT is explicitly delegated to inDrops reference18. The graph preserves an opaque inherited boundary with droplet breaking, second-strand, reagents and IVT details unassembled. Selective priming and computational rRNA filtering do not establish perfect physical rRNA depletion.

## aRNA finishing and source volume trace

🟢 After IVT,1.3×AMPure purification/elution20µl. Save9µl at−80°C; use9µl for fragmentation, leaving nominal2µl unassigned. Add1µl fragmentation reagent70°C1min/ice, then40µl stop mix (5µl stop solution/35µl10mMTris). Purify1.3×AMPure and elute10µl.

🟢 The next sentence specifies12µl RNA for second RT, with2µl100µM PE2-N6-v2,1µl10mM dNTP,2µl10×StellarScript buffer,1µlDTT,1µl inhibitor and1µl enzyme,20µl total. The preceding10µl eluate and this12µl RNA input have an unreconciled stock/allocation trace: unassembled dilution or another stock origin remains possible. Both values are retained without inventing a2µl top-up or declaring an author error. This20µl second RT is distinct from the150µl first-droplet feed stock. PE2-N6-v2 is `AGACGTGTGCTCTTCCGATCTNNNNNN`; N6 is random priming, not a UMI.

🟢 Incubate25°C10min/50°C60min/80°C10min, add20µl water to40µl, save20µl at−80°C, and purify remaining production material1.2×AMPure/elute11.5µl. PCR contains11.5µl cDNA,12.5µl2×KAPAHiFiHotStartReadyMix and1µl25µM PE1/PE2 index-primer mix. ReadyMix components are copresent, not fresh duplicate additions. Program98°C2min;2cycles98°C20s/55°C30s/72°C40s;8cycles98°C20s/65°C30s/72°C40s;72°C10min. Purify0.7×AMPure/elute20µl water. A separate aliquot enters High Sensitivity D1000 fragment sizing on an Agilent 2200 TapeStation. The retained library feeds the NovaSeq loading allocation. The Methods leave the QC and loading aliquot volumes unassigned.

🟡 The PCR input shows the DNA strand made in the second RT. Its copied interval is variable, and its 5′ terminus is the Table S1 PE2-N6-v2 oligo. The PE2 indexing primer shares the orientation of its 21-base fixed arm and can anneal to a complementary copy. Full PE1 occupancy across fragmented templates remains unresolved. The hexamer is a priming sequence.

🟢 TableS1 specifies PE1 and PE2 primers with separate8nt sample-index windows. Barcode rounds assign cell barcodes and UMI regions; capture ends and random primers are distinct. Exact combined UMI identities, acquired feature spans, selected barcode/index members and complete final strands remain unassembled. Source NovaSeq6000 S1 kit label is100cycles and separately reported sc-rDSeq cycles are50/70/8/8 for R1/R2/i1/i2; both values are retained without an unsupported kit-error claim. Bulk controls55/65/8/8 are separate. Barcode correction, UMI deduplication, trimming and rRNA mapping filters are computational operations.

## Remaining scope

One narrow external-input text-matching exception covers TableS1's `[8bp_Barcode2]` notation, whose width the generic scraper does not preserve. The PE1/PE2 oligos are produced components of one actual1µl25µM primer mix; they are not two fresh stocks and are outside the external-input-only guard. Their `[8bp_Index1]` and `[8bp_Index2]` windows remain verified by whole-source fixtures. Local checks verify each complete printed ordering against the selected SI; originalTableS1p20 was visually inspected. The model keeps exactly8 unknown positions in each window. These formatting exceptions do not validate whole molecular products, selected index identities or missing source information, and the shared parser is unchanged.

🟡 Complete factory/capture molecules, all220rDS members, barcode-plate choices, physical versus copied primer fates, imperfect cleanup, inherited pre-IVT operations,10/12µl stock reconciliation and sequencing-primer landing remain unfinished. Whole-oligo transcription does not validate all reactions. Later Biomethods protocol was not opened or assumed revision-equivalent. No missing-information claim, source-absence pass2 or completed schematic is asserted.

Physical well pooling explicitly allocates one selected collected well plus the other actual1–2 selected wells from the first-RT collection, then pools them. Exact identities, volumes and any unselected collection material remain unassigned; the graph does not force three fixed wells or a positive stock remainder.

## Delegated post-RT handoff

The sc-rDSeq Methods (text line 116) explicitly delegates the pooled
post-RT sample through IVT to ref. 18. The named inDrops original is
Zilionis et al. 2017, DOI `10.1038/nprot.2016.154`. Steps 129 and
131–142 (pp. 62–64) establish excess-oil removal, emulsion breaking,
aqueous recovery and bead filtration, ExoI/HinfI digestion, cDNA:RNA
hybrid cleanup, second-strand synthesis and T7 transcription. The
private graph now represents these operations in order, following the
study's two- to three-well pool. The source does not establish exact
carryover or occupied products in the altered capture-primer population.
[inDrops original](https://www.iccb.med.harvard.edu/files/iccb/files/zilionis_et_al-2016-nature_protocols.pdf)

The local sc-rDSeq RT and well pooling take precedence over the
predecessor's static RT and subdivision steps 128 and 130. The model
returns to the sc-rDSeq Methods immediately after IVT, so the
predecessor's IVT recovery and backup volumes in steps 143–145 are
outside this handoff. The source's 10 µl-to-12 µl downstream volume
trace remains unresolved, along with full barcode and primer products,
complete factory chemistry and native PCR and sequencing contacts.
No study reads were sampled.
[sc-rDSeq Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC13076218/)

## Second RT, primer contact and sequencing

The published Table S1 shows that the PE2 indexing oligo ends in
the same core as the PE2-N6-v2 second RT primer. The model displays
the complementary contact on a derived copy, separate from the
incoming single-stranded second-RT cDNA. PE1 placement and the full
two-primer product remain open. The raw-data filtering Methods
(JATS line 140) identify cell barcodes and UMIs in Read 1, which
the run acquired at 50 cycles alongside 70 cycles for Read 2 and
8 cycles for each index.

The later same-author protocol's “RNA fragmentation” and “Random
primer RT” sections consistently elute 12 µL and use 12 µL for
second RT. Its downstream cleanup and recommended read lengths
differ from the defining study. The 12 µL elution is supported
for that later procedure. The original paper's 10-to-12 µL handoff
remains unreconciled for its datasets. No reads were sampled.
[Later companion protocol](https://doi.org/10.1093/biomethods/bpag027)

## Matched PC9 sequencing archive

GSE282074 labels GSM8635331 as the native PC9 sc-rDSeq sample. Its original
SRX26741467 record identifies SRR31367870 as NextSeq 2000, with fixed
stored 50- and 70-base biological reads. The Methods report 50/70/8/8 on
NovaSeq 6000 for sc-rDSeq. The readout shows both scopes and leaves the
archived sample’s index acquisition open. The inDrops comparison and
bulk capture samples use independent preparations. [Selected SRA run](https://www.ncbi.nlm.nih.gov/sra/SRR31367870)

The three bead rounds record their hybridization, extension, quenching,
QC and washing operations. The exact occupied ends and the downstream
10-to-12 µL transfer remain open. The cost workbook estimates ReadyMix
consumption per 3,000-cell sample. The molecular reaction uses the
per-PCR aliquot in Methods.

## Hold review (2026-12-20)

- **Volume trace.** 🟢 Methods, Library preparation (JATS line 118): the fragmented RNA is eluted
  in 10 µl, and the next sentence mixes 12 µl of RNA into the 20 µl second RT. The listed
  components add up to 20 µl only with 12 µl of RNA. This internal inconsistency is now declared
  as a published discrepancy in the graph and listed in the central register. The model
  carries the fragmented RNA forward without assigning a transferred volume. A second declared
  discrepancy covers the instrument: the Methods give NovaSeq 6000 for sc-rDSeq, while the
  selected PC9 archive record lists a NextSeq 2000.
- **Inherited bead factory and pre-IVT steps.** These are still held. The sc-rDSeq Methods cite
  refs 16 and 17 for device operation and hydrogel bead production, and ref. 18 for the steps up
  to IVT.
  - Ref. 17 (Sun et al. 2021, STAR Protocols, PMC8488600) has now been read. Its bead section
    sends the reader to Zilionis et al. 2017 for polyacrylamide bead production and barcoding.
  - Zilionis et al. 2017, steps 127–142, matches the graph's inherited post-RT operations: oil
    removal, PFO droplet breaking, column recovery, ExoI and HinfI digestion, AMPure cleanup,
    second-strand synthesis and T7 IVT.
  - Ref. 16 (Bavli et al. 2021, Dev Cell, 10.1016/j.devcel.2021.04.026) could not be retrieved.
    There is no PMC copy, and the publisher returned HTTP 403 and 429. It stays a relevant
    unread source, so the `inheritance` hold remains and the protocol stays disabled.
