# RoCK and ROI: selected published eGFP preparation

Moro et al., *RoCK and ROI: single-cell transcriptomics with multiplexed enrichment of selected transcripts and region-specific sequencing*, DOI10.1038/s41467-025-66248-z(2025). This is one method entry with complementary capture/priming components, not separate target-panel or assay-count entries.

🟢 Main288–302 changes the TSO portion of BD Rhapsody beads using T4DNApolymerase and5P splints. SelectedTable11eGFPsplint is `/5Phos/CATGGTCCTGCTGGAGTTCGTGACCCATACCTACTACGCATA`;5P protectiveA18 preserves dT oligos; lambdaexonuclease removes complementary strands. Local nativeTSO:splint pairing is computed from source-specified suffix complementarity, with the whole upstream bead construct unassembled. This differs from simply inheriting DART-seq ligation chemistry.

🟢 Full vial is processed as four500ul bead vials. Each gets source preincubation WITHOUT T4polymerase5min37°C, actual nucleotide/splint/protection additions,6ul5U/ulT4polymerase10minRT→75°C10min→washes→lambda37°C30min→75°C10min→washes/storage. The source's stated buffer/oligo concentration conventions are preserved, not recomputed into assumed corrections. Experiment allocation from these stocks is unassigned; the model neither pools all four factory tubes nor consumes the full stock silently. FluorescentQC20ul/scaled reactions remain a separate unassembled analytical branch.

🟢 ROIeGFP primer is `TCAGACGTGTGCTCTTCCGATCTGGCAACTACAAG`; source adds4ul from10ul dilution of1ul100uM primer, leaving6ul stock. This is second-strand priming alongside standard randomers after source RNA capture/cDNA synthesis. Tprimer is `ACAGGAAACTCATGGTGCGT`. Whole custom indexing and sequencing primers are model declarations derived from canonicalP5 where applicable and checked against originalTable11, including all fixed tails. Additional5P TSOprotective oligo is `CATACCTACTACGCATA`; this inventory does not assert a second experimental addition at100%modification.

🟢 WTA and TSO indexingPCRs use separate aliquots of the same primary library, same8bp sample index and different forward primers. Selected library aliquots form the actual1:1concentrationpool; stock remainders remain unresolved. CustomRead1primer and physical3%PhiXDNA stock are added for sequencing. Selected runR1:60/R2:62; leukemia/HeLaR2:180 branches are qualified alternatives. No whole primer landing or sealed-product proof is claimed.

🟡 The follow-up below records the reviewed protocols.io v2 sections. BD documents 210966 and 23-21711-00 remain unreviewed. The model does not replace them with modern kits or a newer revision. Whole bead/cDNA/amplicon/read structures and factory allocations are unassembled, not source-absent.

## Selected sources and review scope

- s41467-025-66248-z_PMC12695968.xml: Published main288–352 selected bead modification, ROI primer/library generation and sequencing; main100–118 preparative rationale.
- s41467-025-66248-z_supp_41467_2025_66248_MOESM1_ESM.pdf: PublishedSI1Table11 originalp41 rendered; selected whole eGFPsplint/ROI/T/index/customR1/protective oligos and5Pcolumn verified. Other SIfigures/experiments not fully inspected.

This capped pass is not a complete source, linked-information, chemistry or absence audit.

## v2-reviewed local bead workflow

🟡 The private diagram follows the selected eGFP splint on Enhanced Cell Capture Beads V2. The published splint suffix anneals to the TSO end. T4 polymerase extends the bead-linked strand by copying the exposed splint segment. Lambda exonuclease removes the phosphorylated splint, revealing the new capture sequence. The diagram shows one representative factory vial and leaves the rest of the bead oligo, its protected dT population, and the recoveries unassigned. [Published Figure 1 and Supplementary Table 11](https://www.nature.com/articles/s41467-025-66248-z)

The cited detailed protocol is v2, printed 2 September 2025, protocol 226168. Its bead modification sections distinguish the V2 and V3 splint suffixes. Its library sections confirm the separate BD dependencies, additions of the ROI and T primers, and substitutions during TSO indexing. Its 62-base R2 recommendation matches the selected read configuration. The separately reported 180-base experiments remain distinct. The cited BD originals and complete molecular products and read geometry are still pending. [Detailed protocol v2](https://doi.org/10.17504/protocols.io.rm7vzjyb5lx1/v2)

The Table 11 custom Read 1 primer matches the last 37 bases of the RoCK
indexing primer. The preview pairs it to the complementary copy of that
tract in the selected RoCK library. This local contact leaves the sequence
and position of downstream features open. The selected cell-line/Pdgfra
branch records the reported 60- and 62-base paired reads.

## Endogenous patient RNA sequencing

The published leukemia results describe a primary B-cell precursor acute
lymphoblastic leukemia specimen analyzed for endogenous BCR::ABL1 fusion
transcripts. Supplementary Information lists both WTA and TSO libraries for
that specimen. The Sequencing Methods assign the leukemia experiments to
NovaSeq 6000 and specify a 180-base Read 2. They give a 60-base Read 1 for the
cell-line mixing and Pdgfrα experiments. The patient specimen’s Read 1 length,
index acquisition and exact primer landing remain unassigned in this review.
The private eGFP preview does not supply those details.
[Published patient experiment and Sequencing Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695968/)

The published main article's polymerase-based bead modification section
reports 6 µL per vial for the splint/protective-oligo mix and 6 µL per vial
for the T4 polymerase stock. The detailed v2 protocol gives 6.3 µL at
each corresponding addition, in steps 28 and 31. The representative
factory diagram uses the article amounts. The reason for the difference
is unassigned. [Published Methods](https://doi.org/10.1038/s41467-025-66248-z) · [Detailed protocol v2](https://doi.org/10.17504/protocols.io.rm7vzjyb5lx1/v2)

The study's Sequencing Methods assign the same eight-base sample
index to the WTA and RoCK libraries of a given sample before pooling.
The schematic tracks the shared index role on both contributions.
Its sequence, strand placement and primer footprint remain unresolved.
[Published Sequencing Methods](https://doi.org/10.1038/s41467-025-66248-z)

## Colon primary and indexed library recovery

The selected colon Pdgfra sample uses the eGFP capture splint alongside
two Pdgfra capture splints. Its ROI primer pool combines the eGFP primer
with seven Pdgfra primers. The local bead diagram follows the eGFP
contact within that preparation.
[Published colon experiment and Library Generation Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695968/)

The cited July 2019 BD guide specifies recovery of double-stranded
primary DNA after RPE PCR. That recovered material supplies both
indexing reactions. Each indexed fraction moves through its own
two-stage bead selection. The first supernatant continues to the
second bead fraction, which supplies the library eluate. The study's
forward primer substitution defines the RoCK indexing branch. The
complete native adapter contacts and index register remain open.
[BD 23-21711-00, July 2019, pp. 14–20](https://www.ys-bio.cn/app/wp-content/uploads/2021/07/633801.pdf)
