# RAGE-Seq — research notes

## Native lymph-node B-cell branch, 2026-12-19

This schematic follows endogenous transcripts from the lymph-node sample in
Singh et al. The study generates full-length Chromium Single Cell 3′ v2 cDNA
with two extra amplification cycles. It allocates 30 µL to the matched
expression library and the remaining stock to receptor capture. The 35 µL
tumor allocation and the distinct cell-line sequencing runs are outside
the depicted route.
[Published article](https://doi.org/10.1038/s41467-019-11049-4)
[Published Supplementary Information](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41467-019-11049-4/MediaObjects/41467_2019_11049_MOESM1_ESM.pdf)

### Matched expression library

The study specifically names Chromium Single Cell 3′ v2. The 2017
CG000108 Rev A Figure 4 prints the partial Read 1 handle, 16-base cell
barcode, 10-base UMI, dT30VN and template-switch tract. It also shows both
strands of PN-220026 at the dA-tailed recipient and the complete PN-220111
and PN-220103 PCR families.
[10x assay configuration, CG000108 Rev A](https://raw.githubusercontent.com/Teichlab/scg_lib_structs/master/data/10X-Genomics/CG000108_AssayConfiguration_SC3v2.pdf)

1. Fragmentation, end preparation and size selection preserve a
   barcode-bearing expression fragment. The full-length transcript
   remains available in the separate receptor aliquot.
2. The PN-220026 Read 2 arm ligates to a compatible distal dA end.
   The inherited R1 region remains at the barcode-bearing end.
3. The partial R1 and adapter-bearing strands offer reciprocal initiation
   sites for PN-220111 and PN-220103. Copying produces both ordered
   flow-cell arms and the eight-base i7 interval. The study-specific
   sample-index member and guide revision remain unassigned.

The Methods give NextSeq 500 and “150 bp, paired-end”. ENA explicitly lists
NextSeq 550 for lymph-node expression library ERR3276429 (SAMEA5392978) and
lists an aligned BAM and index. The sources differ on the instrument model.
The reference
places Read 1 at the cell barcode and UMI and Read 2 at the transcript.
The physical i7 interval is shown with a candidate index contact. Acquired
mate lengths and index acquisition remain open.
[ENA lymph-node expression run](https://www.ebi.ac.uk/ena/browser/view/ERR3276429)

### Long-read receptor library

Primary lymph-node cDNA is reamplified for 20 cycles with the printed
R1 and TSO primers. The first SeqCap RNA Choice hybridization and
M-270 streptavidin recovery are followed by 5 cycles of native PCR
and a second hybridization and capture. The second post-capture PCR
runs for 20 cycles. The study omits HE oligos and uses its R1/TSO
PCR primers instead of TS-PCR. Recovered material can contain other
cDNA and probes. Individual probe orders and occupied footprints
remain open.

The study cites the November 2011 SeqCap EZ Library SR v3.0 guide
and August 2012 Double Capture Technical Note. Guide Chapters 6–7
show that the selected DNA enters PCR in the washed bead fraction
and that the amplified cDNA is then recovered on a QIAquick column.
The technical note applies these handoffs after each capture. It
specifies recovery in water after the first PCR, then transfer of
the purified first-round product to the second hybridization. The
diagram marks the bead-associated template and both cleanups as
inferred from the cited workflow. The study specifies its own cDNA,
R1/TSO primers and amplification conditions and omits the HE oligos.
Exact column conditions in the study, probe orders and occupied
footprints remain open.
[SeqCap EZ Library SR v3.0, pp. 23–28](https://manualzz.com/doc/55432059/roche-seqcap-ez-library-sr-operators-manual) ·
[Double Capture technical note, pp. 9–11](https://web.archive.org/web/20120905081149id_/http://www.nimblegen.com/products/lit/06870406001_NG_SeqCapEZ_DoubleCaptureSR_20Aug2012.pdf)

The period QIAquick Spin Handbook describes the silica binding, wash
and low-salt elution underlying these two extractable cDNA stocks. The
delegated Roche procedures supply the modified sequence for this
workup, including water elution after the first capture and reference
Buffer EB elution after the second. Its exact study implementation
and QIAquick handbook edition remain open.
[QIAquick Spin Handbook 1051746, March 2008, pp. 11–13 and 19–20](https://oww-files-public.sfo3.cdn.digitaloceanspaces.com/7/7f/EN-QIAquick-Spin-Handbook.pdf)

Supplementary Table 8 gives SQK-LSK108 and FLO-MIN106 for the lymph
node. A contemporary SQK-LSK108 reference supports dA tailing,
AMX1D ligation and kit workup. The compatible drawing shows a local
adapter dT facing the recipient 3′ dA, with the opposing adapter
strand and distal loaded end unresolved. It preserves the cell
barcode and UMI on the receptor cDNA without imposing a second motor
or a terminal occupancy pattern. The exact AMX1D body and study kit
revision remain unassigned. No raw reads were sampled.
[SQK-LSK108 historical vendor reference](https://nanopore.yilimart.com/static/images/media/1D%20Lambda%20Control%20Experiment%20%28SQK-LSK108%29.pdf)

## Earlier source passes


Defining source: Singh *et al.*, “High-throughput targeted long-read single cell sequencing reveals the clonal and transcriptional landscape of lymphocytes,” *Nature Communications* (2019), [10.1038/s41467-019-11049-4](https://doi.org/10.1038/s41467-019-11049-4) (PMC6635368). This is the published version; the bioRxiv preprint 10.1101/424945 is superseded and not used as evidence.

## Sources read

- 🟢 Published article, PMC JATS text (`s41467-019-11049-4_PMC6635368.xml.txt`): Results “RAGE-seq workflow” (line 72); Methods “Droplet-based scRNA-Seq (10x Genomics)” (166), “Antigen–receptor capture probe design” (170), “Targeted capture” (174), “Nanopore sequencing” (178), “Demultiplexing nanopore sequencing data” (192).
- 🟢 Supplementary Information (MOESM1): Supplementary Fig. 1a legend (lines 75–83) and Supplementary Table 8 (lines 2244–2310; kits and flow cells per sample).

## Evidence used

- 🟢 Chromium Single Cell 3′ v2 libraries were prepared with two extra cDNA amplification cycles; 30 µL cDNA (35 µL for the tumour) went into the Illumina library, sequenced on a NextSeq 500 (150-bp paired-end). The remaining cDNA went to targeted capture.
- 🟢 Before capture, the cDNA was amplified with KAPA HotStart HiFi ReadyMix, 3 µM TSO primer `AAGCAGTGGTATCAACGCAGAGT` and 3 µM R1 primer `CTACACGACGCTCTTCCGATCT` (5 cycles for cell lines, 20 for primary cells), then purified with AMPure XP. 500 ng–1 µg went into capture.
- 🟢 Capture followed the Roche–NimbleGen SeqCap EZ double-capture protocol: two overnight hybridizations at 47 °C, with no universal or index HE oligos. After each capture, a PCR with 1 µM TSO and R1 primers (instead of the TS-PCR oligos) ran 5 cycles after the first capture and 20 after the second. The post-capture library was 0.6–2 kb.
- 🟢 The SeqCap RNA Choice design targeted 644 exons (~128 kb) of functional human IG/TCR V, J and constant genes; Supplementary Table 7 lists the genes. Roche–NimbleGen designed and synthesized the probes. Exact individual probe sequences are unassigned in this model; the linked design/vendor source chain remains outside this capped pass.
- 🟢 Long-read libraries used the ONT 1D ligation kit SQK-LSK108, or SQK-LSK308 for one sample (base-called as 1D). Flow cells were R9.4.1 FLO-MIN106, or R9.5.1 FLO-MIN107 for three cell-line samples. The native adapter/end-preparation geometry remains unassigned; the historical kit protocols were not read.
- 🟢 Demultiplexing: 16-nt cell barcodes from the matched CellRanger output are searched, on either strand, in the first and last 200 nt of reads longer than 250 nt. The 13 nt downstream of a barcode match are removed to drop the 10-nt UMI.
- 🟡 Model: the amplicon is drawn as R1 primer site – 16-nt cell barcode – 10-nt UMI – oligo(dT) – receptor cDNA – template-switch-derived bases – TSO primer site. The flanks come from the two printed primers, and the barcode/UMI order and lengths come from the demultiplexing Methods. The oligo(dT) and the remaining 10x template-switch bases are role-level.

## Protocol boundary

The page follows two allocations from the full-length cDNA stock. The targeted receptor branch includes double capture and the long-read library. The matched expression branch shows the reference Chromium 3′ v2 ligation, indexing and recovery.

## Open questions

- The same-kit SQK-LSK108 workup supports only the depicted local ligation contact. Complete AMX1D structure, exact distal physical end and study revision remain unassigned.
- The study does not describe the exact column workups. The double-capture note and v3.0 guide support the depicted inferred handoffs. Individual custom probe orders remain open.
- CG00052 Rev D §§2.2–3.1 locates the amplified stock before expression-library shearing. The study guide revision and exact cleanup and sizing allocations remain unassigned. The defining Methods allocates the expression and capture volumes from each sample’s own stock after the two additional amplification cycles.

## Native graph migration — 2026-10-18 batch04

One original was re-read: the published2019 Methods and demultiplexing sections. The graph begins with the explicitly source-amplified Chromium3′v2 full-length cDNA pool, retaining the upstream commercial RT/amplification boundary. The expression and targeted-capture aliquots carry the same transcriptome mixture. R1/TSO primers remain in the local source-owned module; their ends and source16nt barcode/10nt UMI lineage remain explicit. PCR geometries receive the actual incoming amplified or capture-bound material. Capture-bound DNA, probe and background rows are separate; wash transfer is physical but does not assert pure receptor recovery. BaselineLSK108 native joining stays unassigned; the one LSK3081D2 sample analysed as1D is retained as a separate historical alternative. Source NextSeq500150bps paired-end wording is positive but does not assign an exact per-read/index mask here: the read table leaves cycles unassigned rather than inventing150/150. Linked historical SeqCap/ONT/vendor recipes were not followed within this capped pass, and no publication-wide absence is concluded.

The local curator-written review target tuple is independent of graph contents. This capped pass does not complete the missing-information audit and accepts no source-absence claim.

## Bounded baseline SQK-LSK108 ligation review — 2026-12-03

The published Nanopore Methods and Supplementary Table 8 identify
SQK-LSK108 as the baseline and LSK308 as a distinct sample alternative.
The historical ONT same-kit non-barcoded guide
CDE_9001_v108_revV_18Oct2016 (last updated 23 October 2017) documents
end repair and dA-tailing for an input that can be cDNA, cleanup before
AMX1D ligation, and AMPure/ABB recovery after ligation. These selected
kit operations support an inferred representative 3′ dA-cDNA and
compatible 3′ dT donor end. Pages 4–5 of the same guide show the retained
library carried in Running Buffer with Fuel Mix (RBF) and Library
Loading Beads (LLB) into the SpotON flow cell. The guide adds 800 µL and
then 200 µL through the priming port before the separate SpotON sample
load. This is the inferred loading handoff for the selected FLO-MIN106.
ENA identifies GridION run ERR3268990 for the same lymph-node sample and
lists the submitted `lymph_nanopore.fastq.gz`. The paper reports offline
Albacore 2.2.7 basecalling. The executed adapter trimming settings remain
open. The model shows one local ligation orientation
and the actual carried RAGE cell barcode and UMI. It leaves the opposite
junction, whole motor adapter and exact study revision unresolved.
[Published RAGE-Seq](https://pmc.ncbi.nlm.nih.gov/articles/PMC6635368/)
[ENA lymph-node GridION run](https://www.ebi.ac.uk/ena/browser/view/ERR3268990)
[Historical ONT SQK-LSK108 original](https://nanopore.yilimart.com/static/images/media/1D%20Lambda%20Control%20Experiment%20%28SQK-LSK108%29.pdf)

The source does not establish exact per-sample kit conditions. The
vendor control's input-specific handling does not enter the model.
The depicted ONT route applies to the selected lymph-node library. Further linked reagent documentation is open in the scoped source review.
No public reads were sampled.

## Chromium v2 expression-library handoff

The published Methods allocate 30 µL of amplified cDNA to the short-read
library, or 35 µL for the tumor sample. The remainder goes to targeted
capture. Chromium 3′ v2 guide CG00052 Rev D, steps 3.1–3.3, describes fragmentation and
end preparation, double-sided SPRI size selection, adaptor ligation,
post-ligation cleanup, sample-index PCR and final size selection. The
expression branch follows that order as a guide reference. 10x CG000108 Rev A,
Protocol 3.3, prints the PN-220026 Read 2 adapter and its
opposing short strand with a 3′ dT. The schematic follows the Read 2-side
contact on the selected dA-tailed fragment. The study's exact guide revision,
occupied adapter junctions and selected index remain unassigned.
[10x Chromium Single Cell 3′ v2 guide, steps 3.1–3.6](https://assets.ctfassets.net/an68im79xiti/UhAMGmlaEMmYMaA4A4Uwa/d65ff7b9bb5e88c2bb9e15e58f280e18/CG00052_SingleCell3_ReagentKitv2UserGuide_RevE.pdf#page=45)

The selected pre-capture cDNA model supports local contacts for both
printed PCR primers. Each post-capture reaction shows only the
checked TSO contact on the retained captured cDNA strand. Native
probe occupancy, primer access and the complete opposite contact
after capture remain open.


## Readout view boundaries (2026-12-20)

🟡 The long-read readout draws one strand from the inferred AMX1D-derived dT to the cDNA 3′ dA. These are boundaries of the drawn interval, not the physical termini. The AMX1D motor body (5′ continuation) and the distal loaded end (3′ continuation) are drawn as separate unassigned rows and remain 🔴 not published.

## AMX1D arm from the study's own reads, 2026-12-20

🟡 The ligated receptor library now carries the AMX1D duplex arm
`{{= chem.AMX_ARM }}` and its 3′ dT at both cDNA ends, marked inferred.
The Methods review above covers the cited Nanopore method (SQK-LSK108 guide),
so a bounded read check was made on the study's own lymph-node GridION run
([ENA ERR3268990](https://www.ebi.ac.uk/ena/browser/view/ERR3268990), first
10,000 reads of the ENA FASTQ, kept outside the repository). 1,626 reads carry
`TTCGTTCAGTTACGTA` within 200 bases of the read start. It is followed by `TTGCT`
and then directly by the TSO-primer end (`AAGCAGTGG…`) or the R1-primer end
(`CTACACGAC…`) of the cDNA. Both orientations therefore start with the same arm
and dT. The bases before the motif are noisy, as usual at ONT read starts, but
end in `…GTAC`. This fits the front recognition template that ONT gives for its Y
adapter (see Pore-C). The observed read interval supports the drawn arm. The
complementary adapter strand is drawn annealed but not ligated, because no
sampled read ends with its sequence. ONT does not disclose the motor protein or
leader on the 5′ side of the arm, so they stay as labelled placeholder rows.

## ONT adapter strands from the adapter-disclosure report, 2026-12-20

🟡 The AMX top strand now starts with the `AATGT` bases of ONT's Dorado SQK-LSK109 front template (`AATGTACTTCGTTCAGTTACGTATTGCT`, class b: Dorado v0.7.0 `AdapterDetector.cpp` l.49 and the Dorado 2.1.0 custom-primer documentation), followed by the 22-nt arm and the 3′ dT; the 22-nt partner strand comes from the rear template. Drawn inferred for the study's R9-era kit (SQK-LSK108 AMX1D). The study's own reads (ERR3268990) show `GTAC` before the arm, matching the end of AATGT.

🔴 Still not published by ONT (class e): the motor protein and its loading, the leader and spacers 5′ of the drawn start, any modifications, and the partner strand's 3′ continuation or tether contact. The WO2018060740 SK007 patent adapter (class c) is not drawn as kit sequence. Evidence and locators: `ref/concepts/ont_adapter_disclosure.md`.
