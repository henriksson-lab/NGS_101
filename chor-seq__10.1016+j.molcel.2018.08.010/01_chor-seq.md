# ChOR-seq

[Published defining article](https://doi.org/10.1016/j.molcel.2018.08.010), *Accurate Recycling of Parental Histones Reproduces the Histone Modification Landscape during DNA Replication* (2018).

🟢 ActualpublishedmainPMC6202308 (CCBY/openaccess,author-manuscriptFalse), Methods381–399 andpublishedSI1FigureS1p2/FigureS2p3(originalrenderedpages). The combinedarticlemmc2header is an alternative representation of the samepublishedmain; its addedSIbody was not read as an extra source. Mandatorybundle scraper returnedzero oligos; sourcekits/adapterorderings remainunassembled, not confirmedabsent. No2021ChOR/SCARprotocol or genericChIPconstructor is inherited.

The schematic follows the published EdU-based qChOR H3K4me3 branch. It
traces the nascent T0 sample into the time-course pool and shows the
index-bearing DNA before and after click capture, followed by a
representative PCR copy. The published methods specify single-end
sequencing on two instruments. They do not assign the primer sequences
or a run configuration to each represented sample. The inferred local
ligation view and the regional library views retain those limits.

## Selected EdU/qChOR branch

🟢 H3K4me3timecourse: HeLaS3singlethymidineblock2mM17h, release infresh24µMdeoxycytidinemedium. After2h15min, label10µMEdU10min. NascentT0 is collectedimmediately; afterPBSwash, remainingcells grow infresh24µMdCmedium37°C forsourceT1/T6/T12maturationpoints (SI1FigS1A). SourceH3K27me3 uses20minmid-Spulse anddifferenttimes; it is not merged into this selectedroute. AsynchronousDrosophilaS2spike-in is10µMEdU39h, separatelyfixed/lysed/sonicated; its chromatin0.025–2.5%total is added toHeLachromatin aftersonication. It is actualphysicalreferenceDNA, not merely a computational normalization label.

🟢 Selectedtimepoint cells: immediately1%formaldehydefix,0.125Mglycine5minRT. Lyseice20min100mMNaCl/66mMTris/5mMEDTA/.3%SDS/1.6%Triton+proteaseinhibitors,21Gneedle, Bioruptor20×30sON/30sOFFhigh,14,000rpm4°C10minclarification/keepsupernatant. Mixed30µgtotalHeLa/S2chromatin receivesstandardhistoneChIP: preclearProteinA1h4°C, H3K4me3C42D8overnight4°C,3hpreblockedProteinAagarosecapture(1mgmlBSAinRIPAovernight). SourceRIPA×3/highsalt/LiCl/TE×2 washes; RNaseA37°C30min,0.5%SDS/ProteinaseK1mgml37°C10h,65°C6hdecrosslink;MinElutepurifyDNA. Actualunbound/bead/workupfractions are not perfectspecificity or losslessrecovery claims.

🟢 **ChIP precedes purifiedDNA indexing and EdU click capture.** Select100ngimmunoprecipitatedDNA (or sourceparallelreplicatedDNAinput route, notmergedhere), KAPAend-repair/A-tail,1.25µMPentabaseIllumina-compatibleindexedadapterligation20°C60min,AMPurecleanup. ForqChOR, indexedDNAfromalltimepoints of thesametimecourse is physically pooled **before** Click-IT. A representativeT0preparation plus actualotherindexedtimepoint contributions are represented withoutinventingtheir quantities or completeupstreampreparations. Select200ngindexedmixedDNA forRT30minclick:1×ClickITbuffer/0.5mMbiotinTEGazide/0.1mMCuSO4/0.5mMTHPTA/5mMaminoguanidine/10mMsodiumascorbate.

🟢 Select200–700bpfragments withAMPure, resuspendTE, captureMyOneStreptavidinT1beads inequalvolume2×B&WbufferRT30min. Beadswash1×B&W×4/TE.05%Tween×2/10mMTrisonce, resuspendwater; useactualbeadsuspension astemplate for10–15cyclesKAPAPCR. AfterPCR, magneticseparation removesbeads and theactualPCR**supernatant** proceeds toAMPurecleanup. This PCRcopy doesnot imply chemicalconversion of EdU or removal of biotin from original templates. SourceHiSeq4000SE50 andNextSeq500SE75 are bothretained; per-samplemask/index assignment/wholeprimers remainunassembled. NoUMI is invented fromPCRduplicateremoval.

### Parental ChIP source chain

ChOR-seq STAR Methods, “ChIP sequencing,” cites [Jakobsen et al. (2013), p. 602](https://pmc.ncbi.nlm.nih.gov/articles/PMC3613577/pdf/#page=11) for parental ChIP. Jakobsen's standard ChIP in turn cites [Sandmann et al., pp. 2845–2846, steps 22–40](https://doi.org/10.1038/nprot.2006.383), a Drosophila embryo ChIP-on-chip protocol. The shared operations include Protein A preclear, antibody binding, bead capture, washing, RNase treatment and crosslink reversal. ChOR-seq gives its own wash counts and uses MinElute purification. Sandmann's four high-salt washes, organic extraction and microarray library preparation belong to the predecessor procedure.

## Separate direct-biotin alternative

🟢 Main395/SI1FigS1G/H also reports biotin-dUTPlabelling withoutDrosophilaspike-in. This route performs streptavidinpull-down onchromatin afterChIPelution andbeforede-crosslinking, usesblockedbeadpreclear/nonblockedT1capture andthen2ngNEBNextUltra librarypreparation. It is a distinctbranch of thisdefiningmethod, not a substitute for the selectedEdU/indexpool-beforeclick/qChORroute and not counted separately. SourceH3K27me3timing/parentalChIP/inputcomparators also stayseparate. DirectlylinkedhistoneChIP/clickchemistry/vendororiginals remainordinaryunread withinthis2-originalpass. No complete reaction/source/absenceaudit.

🟡 The graph shows end repair and dA-tailing as two activities of the same
HyperPrep reaction. The ligation view checks a representative dA:dT pair
with the adapter dT marked inferred. The bound indexed-DNA view follows
the washed beads into PCR. The exact Pentabase adapter structure and
PCR primer sites remain open.


The KAPA Hyper Prep data sheet effective June 2016 was checked for the
end-repair, dA-tailing and ligation mechanism. It supports the regional
A:T-compatible end model. The selected lot and Pentabase adapter
sequence remain open.
[KAPA Hyper Prep technical data sheet](https://rochesequencingstore.com/wp-content/uploads/2017/10/KAPA-Hyper-Prep-Kit-1.pdf)

🟡 The published 2021 detailed ChOR protocol calls the indexed pre-pool
adapters TruSeq in its library-preparation overview, specifies PentAdapters
SKU 316 and HyperPrep KK8504 in Materials, and uses KAPA library
amplification primer mix with the adapter-ligated bead suspension at step
134. The period HyperPrep manual identifies P5 and P7 as the target
adapter regions. This supports representative outer 20-base windows from
Illumina's canonical TruSeq arms in the PCR product of the selected 2018
route. The windows are not complete stock primers. The exact menu of
2018 index sequences, their positions, full adapter junctions and first-copy
pairing remain open. No public sequencing reads were inspected in this pass.
[Detailed ChOR protocol](https://curis.ku.dk/ws/files/275991048/s41596_021_00585_3.pdf)
[Illumina TruSeq oligo sequences](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/SingleIndexes.htm)

The on-bead PCR input now shows the paired genomic insert interval from the
adapter-ligated DNA. Its click label remains on the insert through capture and
washing. The 2018 Key Resources Table specifies PentaBase indexed PentAdapters,
SKU 310. The 2021 protocol specifies SKU 316, so its product name alone cannot
assign exact ends or PCR primer contacts to the 2018 material.

### End preparation and PCR fraction boundary

The period KAPA HyperPrep sheet identifies the product of its combined end preparation as 5′-phosphorylated duplex DNA with a 3′ dA tail at each end. The schematic now shows the two opposed tails on the same duplex, with the genomic sequence and length variable. The sheet identifies the P5 and P7 regions as targets of the amplification mix. This still leaves the sequence of the actual primer stock and its contacts on the study’s PentaBase SKU 310 ligation product open. [KAPA Hyper Prep, pp. 2 and 6](https://rochesequencingstore.com/wp-content/uploads/2017/10/KAPA-Hyper-Prep-Kit-1.pdf)

The published wash and PCR procedure uses the streptavidin bead suspension directly. The PCR suspension view shows the captured EdU DNA and representative copies before magnetic separation. The supernatant continues to AMPure cleanup, and the separate bead residue retains its own template view. How much original template stays on the beads or carries over remains open. [ChOR-seq STAR Methods](https://doi.org/10.1016/j.molcel.2018.08.010)

## Click-reaction inputs

The click reaction on the indexed DNA pool now shows the biotin-TEG
azide label donor, copper catalyst supply, THPTA ligand,
aminoguanidine additive and sodium ascorbate reductant as distinct
inputs. The published ChOR-seq method modifies the cited CuAAC
protocol and specifies its own reagent concentrations.
[Published ChOR-seq Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6202308/),
[Presolski et al. 2011](https://pmc.ncbi.nlm.nih.gov/articles/PMC3404492/)


In the selected EdU qChOR route, the STAR Methods place a magnetic rack between on-bead PCR and AMPure cleanup of the supernatant. The graph shows the rack at separation and carries the PCR supernatant forward while retaining the bead residue as a separate outcome. The acquisition plan declares single-end Read 1 and leaves the selected instrument and cycle count open. [Published STAR Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6202308/)

### Time-course pool through click capture

The separate indexed time-point libraries join before click labeling.
The captured mixture and PCR input can contain contributions from these
independently indexed libraries. The drawings leave the captured and
amplified representation of each time point open. The period KK8504 guide
describes the P5- and P7-side oligos as a supplied 10× mix containing 20 µM
of each primer. Exact ordered sequences and occupied study sites remain open.
[Published ChOR-seq Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6202308/)
· [KAPA Hyper Prep data sheet, p. 6](https://rochesequencingstore.com/wp-content/uploads/2017/10/KAPA-Hyper-Prep-Kit-1.pdf#page=6)
