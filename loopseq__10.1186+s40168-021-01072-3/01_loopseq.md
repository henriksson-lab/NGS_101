# LoopSeq — intramolecular barcode distribution

Callahan et al. (2021), *Ultra-accurate microbial amplicon sequencing with synthetic long reads*, [10.1186/s40168-021-01072-3](https://doi.org/10.1186/s40168-021-01072-3).

## Inspected sources and version

Two originals: published PMC8179091 article, Introduction and **Sequencing library preparation** with its full-length 16S subsection; and its directly linked vendor manual **LoopSeq 16S Microbiome SSC 24-Plex Kit / LoopSeq 16S & 18S Microbiome SSC 24-Plex Kit, With Single Sample Calibration**, printed **Version 1.7**, revision history **July 2019**. The archived original is [the article-linked v1.7 manual](https://github.com/benjjneb/LoopManuscript/blob/master/Docs/LoopSeq_16S_16S18S_Microbiome_SSC_Manual_v1p7.pdf), fetched through the standard source tool. Inspected manual: cover, revision identity and Sections I–III (pp. 7–8); Section IV recipe order/conditions (p. 9) were checked and represented operationally, without complete polymer geometry. The standard full-bundle oligo scraper was run. No current vendor revision replaces this historical original. Retrieved superseded preprint and unrelated cited protocols are not active chemistry evidence.

This is one technology entry; the paper's 16S, 18S-ITS and bacterial-genome applications are not counted as three preparation methods. The local graph is scoped to the historically linked **SSC microbiome v1.7** procedure, not every kit evaluated in the article.

## Source operation and distinction

🟢 Published Methods describes attaching a parent-molecule UMI and a sample-specific tag, amplification/multiplexing, intramolecular distribution of each UMI to random positions, and fragmentation at these positions. UMI-tagged fragments average about 400 bp and undergo Illumina PE150 sequencing; assembly groups reads by sample then UMI. The computation reconstructs a long sequence, not a physically reassembled long DNA molecule.

🟢 This differs from existing TELL-seq/stLFR bead co-barcoding of linked fragments. Intramolecular barcode redistribution is stated by this original; the model does not substitute MuA, Tn5, nicking or circularization as its proprietary mechanism. Barcode widths and kit oligo/mix identities remain unassembled, not confirmed absent. Structured molecule-UMI and sample-tag meanings are displayed as separate components without invented bases or joined strands.

## Historical v1.7 workflow

🟢 Section 1.2 adds 5 µL diluted genomic DNA to 15 µL predispensed Barcoding Adapters, then performs two assignment-PCR cycles. Section 1.3 adds Inactivation Enzyme SSC; Section 1.4 performs SPRIselect purification. The graph treats the kit PCR as a coarse operational transformation because the internal primer species and exact molecular geometry have not been assembled. It does not invent two independent primers or a symmetric primer to satisfy a structural PCR checker.

🟢 A separate aliquot is used for Section II calibration qPCR. Calibration determines the amount carried into the next reaction; its analytical PCR products do not enter the sequencing library. Remaining material and untransferred aliquots have explicit unresolved fates rather than assumed disposal.

🟢 Section 3.1 amplifies calibrated individual samples for 22 cycles. Section 3.2 physically pools **5 µL from each of 24 wells**, performs SPRIselect cleanup and elutes into 15 µL. Two symbolic sample classes show the pool without inventing experimental identities or implying a two-sample kit.

🟢 Section 3.3 adds Distribution Mix and Distribution Enzyme, incubates at 20°C for 15 min and then 75°C for 5 min. Section 3.4 adds Activation Mix/Enzyme, incubates at 20°C for 2 h, adds Neutralization Enzyme and incubates at 37°C for 15 min. Section 3.5 performs SPRIselect cleanup. These source labels do not establish an atom-level enzyme mechanism. Residual reagents/products remain with reaction material until the physical cleanup; unbound supernatant/washes are removed there, and DNA-containing eluate is retained.

🟢 Section 4.1 subsequently specifies combined fragmentation/end repair/A-tailing (32°C for 5 min, 65°C for 30 min); Section 4.2 performs adapter ligation at 20°C for 15 min. Section 4.3 performs SPRIselect cleanup, Section 4.4 performs 12-cycle library-index PCR with one of P1–P4, and Section 4.5 performs SPRIselect cleanup. These operational steps are represented through final purification, while full polymer/end geometry and exact final readout remain deferred. The model does not infer an exact adapter T overhang from the source's A-tailing label. The proprietary index-primer mix is not modeled as an invented pair or symmetric primer species.

## Lineage and deferred review

The article cites BAsE-Seq (Hong et al. 2014, [10.1186/s13059-014-0517-9](https://doi.org/10.1186/s13059-014-0517-9)) and Stapleton et al. (2016), *Haplotype-phased synthetic long reads from short-read sequencing*, [10.1371/journal.pone.0147229](https://doi.org/10.1371/journal.pone.0147229), as earlier academic work. This is a documented broad conceptual ancestry statement, **not** evidence of exact shared reagents, constructs or recipes. Those originals remain unreviewed; no constructor inheritance or exact component lineage is declared.

Deferred: historical manual's exact kit polymers/mix identities and end/ligation geometry, Section IV molecular assembly/read plan, other application-specific kit manuals, chemistry-relevant directly cited originals, remaining main/SI sections and independent review. This capped pass does not establish complete source review or accepted missing information. No finished schematic is published.


## Bounded publication adjudication — 2026-10-30, batch 16

🟢 Source barcodes parent molecules with UMIs distinct from sample indexes, amplifies and physically pools selected5ul per-well products, then distributes each UMI intramolecularly. Actual historical finishing includes combinedfragmentation/end-repair/A-tail32C5min65C30min,40ulLigationMix+10ulLigationEnzyme,20C15min, physicalSPRIcleanup,25ulIndexMasterMix+5ulONEP1–P4 and12cycles, then finalcleanup. Published source readout is IlluminaPE150; synthetic long reads are computational reconstruction, not long physical reads.

🟡 Original required unassembled_source remains uncovered: Remaining original/kit chemistry and complete sequenced library. Source LIMIT expressly includes kit polymers/barcode widths/mix identities/full end geometry and final library/read layout. Historical v1.7 operational continuity through4.5 cleanup is well supported, but current symbolic25step graph does not satisfy that declared complete molecular scope. Ten generic construct-changing steps and no sequencing terminal remain. Literal reviewed source inventory has replaced runtime enumeration, without waiving the original broad obligation. Renaming source items or labeling the eluate a library would not satisfy them.

The graph now explicitly declares an illustrative example: two symbolic sample classes a/b demonstrate the historical up-to24well workflow, without assigning actual sample identities or24occupied wells. This notice is visible in the private preview. Actual source Barcoding Adapters and aggregate25µLIndexMasterMix plus5µLofONEP1–P4 allocation are physical molecular supplies, not only conditions. No new whole polymer, enzyme identity or additional fresh stock is invented.

The previous runtime graph-enumeration coverage call has been replaced with a curator-written literal inventory of actual source inputs and operations. LoopSeq uses only the two explicitly illustrative a/b classes; NGGM uses explicit lectin/antibody versus bacterial source branches. The inventory is independent of graph-node discovery. This records reviewed operational scope and does not fulfill the broad unresolved original source item or assert molecular completeness.

Closed inspected scopes: Published PMC8179091 main XML/PDF: Intro62–66 parent-molecule UMI/distribution versus well identifiers; Results72 NextSeq500PE150 context; Methods182–196 full16S/up-to24sample context and distinct18S/genomic variants; Article-linked historical LoopSeq16S/16S18S MicrobiomeSSC ManualVersion1.7 July2019 PDF: Source revision identity verified by original/test; sectionsI–III operation/order pointers and actual originalPDFp9 SectionIV4.1–4.5 tables, conditions and one-ofP1–P4 choice; extracted1021–1206.

Remaining actual obligations: Document original full-polymer/library model hold. Keep known operational evidence, do not exclude original item to publish opaque endpoint. The a/b classes remain explicitly illustrative. A future actual-sample page must replace them with faithful actual sample-collection scope without asserting24occupied wells or inventing experiment identities. Literal source inventory is now recorded; full molecular source obligations remain uncovered. Source BarcodingAdapters and IndexMasterMix/IndexPrimer supplies contain actual molecular/oligo components, not only conditions. Represent known polymerase/nucleotide/primer class inventory from actual named stocks without inventing exact enzyme identities or extra fresh doses. Actual calibrationqPCR aliquots must remain separate; keep count-based selected inputs,5ul pooling aliquots and stock remainders. Final concentration/QC/loading and exact kit geometry/source widths remain declared model obligations. Parent UMI, within-kit sample label and finalP1–P4 pool index are distinct source identities. One selected final index does not mean four simultaneous index-primer additions. No speculative circularization/transposase/nicking mechanism for distribution or recipes imported from BAsE/Stapleton ancestry.

All original broad required source items remain uncovered. The contained fixes do not rename, exclude or satisfy them through an opaque library endpoint. The actual normal publication gate remains false, and no source information is claimed confirmed absent. No additional originals were acquired or shared architecture changed.

## 16S readout follow-up

Results (PMC8179091 JATS line 72) report an Illumina NextSeq 500
paired-end 150 bp run for the 16S mock community. The v1.7 manual’s
Sequencing section confirms P5/P7 and both read regions. The illustrative
kit graph now uses that published two-mate acquisition, with exact
primer landings, UMI cycle placement and acquired index roles left open.
The defining comparison with PacBio (JATS line 220) separately reports
the LoopSeq 16S targeting sequences shown in the preview. The bundle
scraper found eight candidates across the PDF and XML representations,
which include the PacBio counterparts. The targeting sequences do not
provide complete barcoding or sequencing-oligo bodies.

PRJNA644197 is the study deposit. No read sequences were sampled while
the historical kit’s proprietary library and run geometry remained open.

## Substrate before adapter ligation

Section 4.1 of the historical v1.7 manual names fragmentation, end repair
and A-tailing as one combined operation, immediately before adapter
ligation in Section 4.2 (PDF p. 9 in the document’s printed numbering).
The model carries a representative paired fragment into ligation, with
one inferred 3′ dA overhang at each end. It assigns neither the bases in
the fragment nor the position of its parent-molecule UMI in this view.
The ligation mix’s adapter ends and the sealed junction remain open.
## Deposited synthetic long reads

The paper reports NextSeq 500 paired-end 150-base acquisition for its
generic mock-community reference. The matched archive experiment
SRX8668195 and run SRR12148161 describe synthetic long reads and name
the deposited file `Zymo_contig_list_trimmed.fq`. The deposited
30,912,267 bases across 21,528 records summarize assembled contigs.
The archive leaves the raw instrument cycles, barcode register and
index acquisition open. No reads were sampled.
[Matched archive record](https://www.ncbi.nlm.nih.gov/sra/SRX8668195)

## Pool index added during library PCR

The July 2019 v1.7 manual specifies one Index Primer in Section 4.4
and lists its index in the Illumina Index Table on printed page 10.
P1 is D701 `ATTACTCG`, P2 is D702 `TCCGGAGA`, P3 is D703
`CGCTCATT`, and P4 is D704 `GAGATTCC`. The schematic shows the
P1 interval in the table's reported orientation. P1 is an example of
a kit choice. The study's actual pool-index choice, complete primer
bodies, interval placement and raw instrument index cycles remain open.
This PCR index is distinct from the kit well's sample tag and from
the parent-molecule UMI. The cited BAsE-Seq and Stapleton papers
appear in the Introduction as ancestry. The Methods delegate the
16S preparation to the historical vendor manual.
[Historical kit manual](https://github.com/benjjneb/LoopManuscript/blob/master/Docs/LoopSeq_16S_16S18S_Microbiome_SSC_Manual_v1p7.pdf)

## Publication review (2026-12-20)

The v1.7 manual names the kit components and lists the P1–P4 index primers as the
Illumina D701–D704 i7 sequences, and its Sequencing section says the final library
carries P5/P7 and Read 1/Read 2 sequences. The barcoding adapters, UMI widths,
distribution/activation/neutralization chemistry and ligation adapter are proprietary
Loop Genomics components. The 2026-12-20 rule covers standard vendor chemistry only,
so these remain unmodelled and the schematic stays unpublished.
