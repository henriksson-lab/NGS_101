# TAmC-Seq

## Sources read and boundaries

🟢 `ncomms2527_PMC3679896.xml.txt`: Associated manuscriptNIHMS465884 identity, Methods136–156/Fig1: genomicpreblock/coupledoxidationtrap/library/acquisition; syntheticassays and enzymepreparation kept separate.

🟢 `ncomms2527_41467_2013_BFncomms2527_MOESM327_ESM.pdf.txt`: PublishedSI matchingDOI/title association: FigS3one-potversussequentialscope and S14Methods481–493 directclick/capture/DTT/recovery.

Cappedpass: at most10minutes/3originals; definingmain/chemistrysupplements before linkedoriginals. Ordinary deferredhistoricalgeometry is not an accessbarrier.

## Chemical selectivity

🟢 TAmC-Seq first blocks pre-existing5hmC with ordinary UDP-glucose/βGT. mTet1 then oxidizes original5mC while βGT simultaneously traps newly formed5hmC using6-azido-glucose. Thus the affinity label derives from original5mC, while pre-existing5hmC remains ordinarily glucosylated. It is not a direct C→T conversion or native5hmC-capture assay. The local conditional chemical map preserves cytosine nucleotide identity and distinguishes native5mC-derivedN3-5gmC from originally5hmC-derived5gmC. Conversion/capture yields and possible oxidation/off-products are not assumed perfect.

## Physical preparation

🟢 Source3µgsonicatedmESC DNA receives40pmolβGT/300µMUDPglucose37°C1h, then Qiagen purification. Source2µgtreated DNA is allocated to the next reaction; unallocated recovered material is retained without claiming exactly1µg remains, because recovery is not assumed quantitative. The coupled reaction uses160pmolmTet1,80pmolβGT and150µMUDP-6-N3glucose37°C1h with FeII/ascorbate/αKG/Mg/DTT. DNA purification precedes the click reaction. The source's sequentialTET-only optimization and syntheticfluorophore assays are not substituted for this selected genomic one-pot route.

🟢 PublishedSI explicitly supplies150µMdisulfideDBCO-biotin37°C2h/40µl, Qiagennucleotide-removal cleanup/H2O50µl, then MyOneStreptavidinC1 capture per the historical manual.100mMDTT50µlRT2h cleaves the disulfide. DNA retains a covalent thiol-linker/glucose remnant; it is not returned to native5mC or made into thymidine. Beads and cleavage products remain together until source supernatant collection. BioSpin6 DTT removal and MinElute/EB recovery follow; no perfect binding/release or unspecified final bead disposal is asserted.

## Library and readout

🟢25ngenrichedDNA from three captures and a separate unenriched input are source actual library preparations. The selected graph follows one enriched preparation; it does not duplicate a molecule into all experiments. Historical Illumina genomic/ChIP endrepair, adenylation and adapterligation precede2%agarose~200–350bp purification and18PCRcycles. Analytical Bioanalyzer material is separated from the production library. Source actual HiScan/TruSeqv2cBotHS/SBSv3HS single-end51bp is retained. PhiX lane/1%loading control is separate DNA, not a covalent component of each library construct. Region-level enrichment and computational read extension/counting do not establish a single-base call or erase physical adducts.

## Provenance and limits

The main explicitly cites the earlier Song selective5hmC-labeling method (reference26, DOI10.1038/nbt.1732), supporting an hmC-Seal→TAmC component edge for βGT/azido-glucose/click chemistry. Native5hmC blocking/coupled5mCoxidation and the explicit local disulfide/DTT100mM values remain local; no complete recipe equality or constructor import. Exact historical capture-manual and Illumina adapter/primer/end geometry remain ordinary deferred originals. PublishedSI was available despite a gated PMC alias; no duplicate retrieval request or accepted absence claim.

## Actual retrieval history

- https://pmc.ncbi.nlm.nih.gov/articles/instance/3679896/bin/NIHMS465884-supplement-SI.pdf — PMC supplementary file; host cool-down after host cool-down after host cool-down after host cool-down after host cool-down after host cool-down after host cool-down after host cool-down after host cool-down after host cool-down after host cool-down after reCAPTCHA challenge page (5.7 h left; not requested) (6.0 h left; not requested) (6.0 h left; not requested) (6.0 h left; not requested) (5.7 h left; not requested) (6.0 h left; not requested) (6.0 h left; not requested) (6.0 h left; not requested) (6.0 h left; not requested) (6.0 h left; not requested) (6.0 h left; not requested); the publisher's ESM files were fetched, so probably redundant

Availablepublishedsupplements were read where stated; failedPMC aliases and supersededpreprints are retrievalhistory, not requests to reacquire available/superseded originals. No unsupported source-absence conclusion.

## Local validation

Privategraph-onlyimplementation; no page builder or completionmarker. Focusedtests cover selected chemical identity/copying/fates. Fullhistoricalmolecular/end/readgeometry remains unassembled. Exact sequenceguard results and independent critical review will be recorded in the source-review JSON.


## Bounded publication review — 2026-10-30

The actual preblock β-GT/ordinary UDP-glucose contributions are explicit, followed by the same coupled trapping reaction receiving actual mTet1, β-GT and UDP6N3-glucose. This does not create a sequential TET-only oxidation branch. DBCO-disulfide-biotin and the locally specified 100mM DTT in 50µL release solution are physical molecular inputs distinct from incubation conditions; the released thiol-linker remnant remains on DNA until actual workup. The selected 25ng captured-DNA contribution for library production now has an untransferred stock remainder, without normalizing recovery. Bioanalyzer analytical material remains separate from production. A selected loading contribution and retained stock remainder feed an actual noncovalent pool with the source 1% PhiX control contribution. The dedicated PhiX control lane remains a distinct source control outside this selected sample-lane graph. PhiX is not a genomic extension, sample identifier or invented exact control polymer. Three captures and the separate unenriched input are not cloned into an asserted physical study pool. Original `pending` C1/manual/Illumina genomic-ChIP library obligations remain exact and uncovered; none of these physical corrections establishes full historical library or read geometry.

No additional originals were read or acquired during implementation. This capped pass accepts no missing-information claim. Existing full source obligations prevent publication.

## ChIP-seq adapter preparation and PCR substrate

The defining Methods delegate the sequencing-library preparation to Illumina’s genomic ChIP-seq workflow. The inspected 11257047 guide describes one 3′ dA on each strand of an end-repaired duplex, followed by sequencing adapter ligation. The model shows both overhangs and carries a representative adapter-bearing duplex through gel cleanup into PCR. The exact study-kit revision and adapter and primer strands remain open.

## Figure 2a validation duplex, 2026-12-04

The published Results paragraph reverses the modified-strand assignments in Figure 2a. Results describes 5mC on the 12mer and 5hmC on the 16mer, while the figure prints 5hmC on the 12mer and 5mC on the 16mer. The figure also follows glucosylation of the short strand and subsequent azidoglucosylation of the long strand. The private validation views follow the printed Figure 2a orders and modification positions and retain the discrepancy. These are a separate experimental substrate from the genomic capture route. [Published Figure 2](https://media.springernature.com/full/springer-static/image/art%3A10.1038%2Fncomms2527/MediaObjects/41467_2013_Article_BFncomms2527_Fig2_HTML.jpg)

The 5′→3′ validation strands are `GCGCA[5hmC]GCAGGC` and `ATGCCTG[5mC]GTGCGCTA`. The two stages show the short strand’s 5hmC becoming 5gmC and the long strand’s 5mC becoming N3-5gmC. The source does not reconcile the text and figure, and the example assigns no genomic modification sites. Historical capture and library-kit geometry remain open. No reads were sampled.

### Single-read acquisition and computational tag extension

Published Methods, sequencing and read processing, specifies one 51-base HiScan read per fragment. Unique nonduplicate mouse mm9 alignments are extended in the direction of the read to 200 bases for counting in genomic bins. The 200-base span is a computational analysis interval, distinct from the physically acquired read. [Associated manuscript, Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC3679896/)


## Conditional legacy genomic adapter

The defining library Methods name the historical Illumina Genomic DNA adapter mix. The ChIP sample preparation guide describes a single 3′ dT overhang. The ligation reaction illustrates the legacy genomic adapter strand and the local paired interval of its partner. Assignment of those oligos to the study stock and the native seals remains inferred. [Illumina legacy Genomic DNA oligo listing](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsgDNA.htm)

## C1 capture guide and source-specific release

The native J1 mouse-genome route delegates affinity capture to the MyOne
Streptavidin C1 instructions. The manufacturer's 2010 Rev. 007 insert for
650.01 and 650.02, §2.2.1, gives magnetic separation and a wash before
retaining the solid-phase DNA. The graph shows the washed bead fraction
and separate wash liquid as a historical interpretation. The article
specifies reduction of its disulfide linker to release DNA. That route
distinguishes the soluble DNA after linker cleavage from the bead fraction.
Exact applied C1 revision, wash history and native sequencing contacts
remain open. The comparison MeDIP archive accessions in the article
refer to other experiments. This pass did not identify a matching native
TAmC run and sampled no reads.
[Defining article](https://pmc.ncbi.nlm.nih.gov/articles/PMC3679896/)
[Invitrogen C1 Rev. 007 insert](https://www.veritastk.co.jp/products/pdf/dynabeads_myone_sa_c1_65001_65002..pdf)

The selected mouse ESC route tracks the original 5mC-derived cytosine
through the azide, disulfide-linked biotin and released thiol-linker
states. During final library amplification the selected genomic interval
is copied into new DNA, while the remnant stays on the original template.
The Read 1 arm shown in the copied library comes from a conditional
legacy Illumina adapter assignment. The native stock and occupied PCR
sites remain open. [Associated manuscript and genomic library Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC3679896/)

## Conditional legacy PCR contacts and regional readout

The period guide identifies PCR Primer 1.1 and Primer 2.1, and the obsolete Genomic DNA oligo listing supplies their complete reference orders. Primer 2.1 pairs across the right adapter and adjacent genomic dA. Its daughter provides a contact to Primer 1.1. The copied library carries ordinary C at the selected site. The study stock and native occupancies remain unassigned. The 51-base tags are mapped and computationally extended for regional counts against the independent input. The named MeDIP and bisulfite comparison accessions leave the TAmC library archive unassigned.
[illumina legacy genomic document v22](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsgDNA.htm)

## Standard Illumina genomic DNA ends and C1 capture (2026-12-20 review)

🟢 The version of record (Nature Communications 4:1517, publisher PDF fetched 2026-12-20,
`source_pdf_0e04c0be5fe418697218.pdf`) agrees with the NIHMS manuscript Methods: 25 ng enriched DNA
was end-repaired, adenylated and ligated to the Illumina Genomic DNA adapter oligo mix following the
standard Illumina ChIP-Seq protocol, gel-selected at ~200–350 bp, amplified for 18 cycles and read
as 51-base single reads on the HiScan. The click and pulldown are "processed according to the
previous protocol 26 (Supplementary Methods)"; Supplementary Methods S14 then spell out the 150 µM
disulfide DBCO-biotin click, Dynabeads MyOne Streptavidin C1 immobilization per the manufacturer and
100 mM DTT release. Reference 26 (hMe-Seal, Song et al. 2011, reviewed in its own protocol
directory) uses a monomeric avidin column, so the explicit TAmC C1 and DTT steps govern.

🟡 Under the 2026-12-20 rule for standard vendor chemistry, the graph draws the Illumina Genomic DNA
adapter, PCR Primers 1.1/2.1 and Genomic DNA Sequencing Primer from Illumina document 1000000002694
v22 as inferred, with no exact kit revision, and the C1 bind/wash from the vendor guide. The PCR is
placed exactly: Primer 1.1 on the 33-base Read 1 arm, the whole of Primer 2.1 on the phosphorylated
adapter strand plus the adjacent dA. The scraper found no printed study oligos.
