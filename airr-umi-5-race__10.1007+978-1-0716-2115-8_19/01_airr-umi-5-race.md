# Bulk UMI 5′-RACE AIRR-seq

## Source read

🟢 Gupta et al., *Bulk Sequencing from mRNA with UMI for Evaluation of B-Cell Isotype and Clonal Evolution: A Method by the AIRR Community*, in Langerak (ed.), *Immunogenetics: Methods and Protocols*, Methods in Molecular Biology vol. 2453 (2022), chapter 19, [doi:10.1007/978-1-0716-2115-8_19](https://doi.org/10.1007/978-1-0716-2115-8_19). Open access (CC BY) as NCBI Bookshelf NBK586949; the local copy is `ch19.pdf`/`ch19.nxml` from the Bookshelf open-access package of the whole book (NBK586966), identity checked by the printed DOI and title.

Sections read (2026-10-17 bounded pass, `NBK586949_ch19.pdf.txt`): Introduction and Fig. 1–2 captions; 2.1 reagents; 2.2 index tables; 3.3 first-strand synthesis; Table 1; 3.4–3.5 PCR1/PCR2; 3.6 bead purification; 3.7–3.8 validation, pooling and sequencing; Fig. 5 (rendered page 359); 3.10 steps 2 and 5–6 (read layout, UMI extraction); Notes 1–14. The kit is the Takara SMARTer Human BCR IgG IgM H/K/L Profiling Kit. The Takara kit user manual was not read.

## Molecular path

🟢 dT Primer and BCR enhancer are heated with total RNA at 72 °C for 3 min, chilled, and oligo(dT)-primed SMARTScribe RT runs at 42 °C for 90 min and then 70 °C for 10 s. The RT adds non-templated nucleotides; the SMART UMI Oligo anneals to them, templates a PCR handle, and gives each cDNA a 12-nt UMI.

🟢 PCR1 (PrimeSTAR GXL, 18 cycles) pairs hBCR PCR1 Universal Forward, which anneals through the SMART UMI Oligo sequence, with one IgG, IgM, IgK or IgL constant-region reverse primer per reaction. PCR2 is semi-nested (16–25 cycles, Table 1): hBCR PCR2 Universal Forward 1–12 add P7/i7, and hBCR PCR2 Ig reverse 1–4 anneal in the constant region and add P5/i5.

🟢 Index sequences are printed (sections 2.2.2–2.2.3): i7 D701–D712 on the forward primers and i5 D501–D504 on the reverse primers, the i5 values given “as read on a MiSeq instrument”. The model retains both source lists and illustrates the D703/D501 pair printed in the chapter’s example FASTQ header.

🟢 Purification uses NucleoMag beads: 25 µL of beads, keep the supernatant and discard the beads; 10 µL more beads, discard the supernatant; two 80% ethanol washes; elute in 17 µL. Expected libraries run as a broad 500–1200 bp peak.

## Read layout and uncertainty

🟢 MiSeq Reagent Kit v3, 2 × 300, with 10% PhiX. Read 1 starts in the constant region and Read 2 starts upstream of the V region. Read 2 begins with a 12-nt UMI followed by a 7-base linker plus template switch (`MaskPrimers.py extract --start 12 --len 7`), and the first 19 nt may be trimmed when the UMI is not used.

🟡 Fig. 5 labels the linker as 4 bp, followed by an unsized “XXXXX” block, then the leader. Taken with the text's 7-base total, this suggests a 4-base linker plus a 3-base template-switch block. The example read annotation `PRIMER=GTACGGG` fits that split, but it is one example read, not a printed oligo. The model keeps only the published 7-base total. Fig. 5 also draws each adapter end as about 70 bp and the C-region primer plus 7N as 27–30 bp.

🔴 The chapter says “Primers from the vendor are not available”. The dT primer, SMART UMI Oligo, PCR1/PCR2 primer bodies and adapter arms are not printed in the chapter, so the model uses named role placeholders and claims no primer-binding geometry. This is a bounded single-reader finding and not an accepted absence claim. The Takara kit user manual and the Immcantation constant-region primer files are named, unread follow-ups. 2026-12-20 prose round: the visible input and PCR labels now quote this disclosure limit instead of saying “proprietary” or “open”, and the RT, PCR1 and PCR2 programmes moved from labels into condition inputs; no primer bases were added because no checked source prints them.


🟡 The PCR views follow the template-switched first strand into PCR1 and
the chapter's matching 1 µL PCR1 transfer into PCR2. Both precursors retain the UMI and the complementary example tract. The sample indexes first appear on the PCR2 product. The exact vendor primer orders and native landing sites remain open.


## Published Read 2 example and linked sources

Chapter §3.10 step 5 prints a FASTQ annotation from the selected analysis
example. The command extracts 12 UMI bases and records Read 2 positions
13–19 as `PRIMER=GTACGGG`. The schematic shows the complementary
`CCCGTAC` interval on the depicted PCR2-product strand. That example
supports a sequenced interval and its copy. It does not specify the
complete SMART UMI oligo or separate the origins of the seven bases.

The [Takara kit documentation index](https://catalog.takara-bio.co.jp/com/manual_info.php?unitid=U100009427)
identifies kit 634467 and links the [kit user guide](https://www.takarabio.com/resourcedocument/x106772).
The guide asset returned an access challenge. The individual oligo
documents on the index are listed as safety data sheets. Chapter §3.10
steps 2 and 6 cite the [Immcantation human constant-region FASTA](https://github.com/immcantation/immcantation/blob/71406c5423531bd11eebf9a7eeae6d6e25f83627/protocols/Universal/Human_IG_CRegion_RC.fasta)
for computational isotype assignment. The file contains human
constant-region consensus targets in Read 1 orientation. Those sequences
do not establish the supplied PCR oligo orders or occupied footprints.
The chapter names local S5 FASTQ files without a matched public accession
in the checked sections. No raw reads were sampled.


## Compatible ends for the chapter’s D703/D501 example

The §3.10 step 5 example header carries both D703 (`CGCTCATT`) and D501 (`TATAGCCT`). The October 2019 Takara brochure for 634467 assigns the P7/i7/Read 2 arm to the universal PCR2 primer and the P5/i5/Read 1 arm to the constant-region PCR2 primer, consistent with Chapter Fig. 5. All twelve i7 names and bases and the four MiSeq i5 names and bases match the original Illumina TruSeq HT table. Its printed end structures support the inferred terminal arms and their index register for the model. The standard Read 2 footprint is shown as a compatible contact. The complete kit oligo orders and exact occupied primer lengths remain open. [Published chapter](https://www.ncbi.nlm.nih.gov/books/NBK586949/), [Takara kit sheet](https://catalog.takara-bio.co.jp/PDFS/smarter_hbcr_kit.pdf), [Illumina v00, pp. 15–16](https://dnatech.ucdavis.edu/sites/g/files/dgvnsk15531/files/inline-files/illumina-adapter-sequences_1000000002694-00.pdf#page=15).

The drawn switched cDNA and successive amplicons carry the complementary seven-base interval from the same example record. The selected duplex keeps it and both inferred outer arms through the bead handoff. The model displays the called D501 word and leaves the physical Index 2 entry unassigned. The exact [Takara user manual](https://www.takarabio.com/resourcedocument/x106772) remains requested as #183.
