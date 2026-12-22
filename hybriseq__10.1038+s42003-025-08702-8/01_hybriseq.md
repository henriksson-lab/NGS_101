# HybriSeq

[Published defining article](https://doi.org/10.1038/s42003-025-08702-8).

🟢 Selected two originals: published PMC12365068 main125–190 and MOESM3 workbook Data1/2/6–9, selected headers and representative whole oligos. Mandatory scraper205candidates/four representations. Published SI1 is ordinary deferred material; automatically fetched superseded preprint is not authority. This is a capped source/model pass, not complete linked-source reading or absence acceptance.

The distinct preparation ligates adjacent DNA probes on cellular RNA, then introduces two split-pool ligation barcodes and a third well-PCR barcode. Targets, tissues, control tiling experiments and bulk RNA-seq comparisons are not additional protocol counts. No reverse transcription of the RNA analyte occurs in this selected probe-reporting branch; the ligated DNA reporters are sequenced.

## Source probe and barcode inventory

Data1 gives left common `GACGTGTGCTCTTCCGATCT` and right common `NNNNNNNNGCTTTAAGGCCGGTCCTAGC`. A selected KIF23 pair is left `CAGAAATGCTGCTGCAAGAGTTAGAGCGCC` and right `TATGTAGCTGTGGCTGGCTCATGAGTTGCT`. Whole probes combine common handles with30nt target arms as main125–134 specifies; right probes carry5′ phosphate introduced by PNK. The source explicitly assigns8nt UMI on the right probe and cell barcodes from the three well rounds. Main calls the left handle partial “Nextara read2”; the literal workbook body is retained without inheriting a modern platform constructor or silently repairing its name.

Data6: Linker1 `CGAATGCTCTGGCCTGCTAGGACCGGCCTT/3Phos/`, Linker2 `CTCAAGCACGTGGATAGTCGTACGCCGATG/3Phos/`, quencher1 `AAGGCCGGTCCTAGC`, quencher2 `CATCGGCGTACGACT`. Experimental comparison blockers are separate oligos, not replacements for the selected quenchers.

Representative A1 Data7/8/9: `AGGCCAGAGCATTCGCAGAAGACATCGGCGTACGACT`; `ATCCACGTGCTTGAGCAGAAGAGTGGCCGATG`; `CCCTACACGACGCTCTTCCGATCTGACCAAACGAAACATCGGCCAC`. These are representative stock entries, not a claimed observed cell with that three-well combination. Barcode strands are5′ phosphorylated, annealed to equal linker concentrations5.4µM,95°C2min/cool20°C at−0.1°C/s. Whole selected pool membership and sealed products remain unassembled.

## Source preparation

Fix filtered cells4%PFA30min, wash, hybridize in formamide/BSA/Tween/SSC/RNasin37°C18–24h with10nM per probe, wash and SplintR2µM37°C1h. Right-probe PNK/column preparation is a separate source stock boundary, not another DNA/RNA reporter class.

Each first/second ligation well receives22.69µl cells (500cells) and2.31µl preannealed adapter,25°C2h; add2µl62.5µM corresponding quencher25°C30min,25µlEDTA/Tween wash buffer10min, pool96wells, pellet and wash. Fresh quenching oligo in source wash/next ligation buffers is distinguished from retained old material. The article text's first post-pool temperature string is malformed; it remains unassigned rather than silently repaired. Last cell pool is normalized23,000cells/ml;460cells/well receive third-well reverse primer, forward primer and KAPA ReadyMix,20PCRcycles. The separate tiling experiment uses48wells/115cells and is not mixed into this selected standard96well route.

Pellet cells after round3PCR, collect and pool reaction solutions, column recover and perform TapeStationQC. Conditional3%agarose selection is source-dependent on band purity and left-probe architecture, not a universal wash. Select0.5ng pooled product for10cycle P5/P7 adapter PCR with remaining stock preserved;0.8×AMPure. MiSeq75/75 reads cover cell barcode versus probes/UMI; complete production P5/P7 orderings and exact full landing are unassembled. Bulk in-vitro RNaseH-release libraries and independently prepared conventional RNA-seq libraries are separate comparators.

🟡 The local RNA splint sequence is a candidate derived by complementing the published probe arms; its segments are inferred by construction. It is not an independently verified biological RNA sequence in every cell.

Known local probe and barcode interfaces can be computed from the supplied strands. Full RNA target sequence, sealed products, all pool allocations/recovery and full production-PCR/read geometry remain unassembled, not claimed absent. No full biochemical validation or source absence audit.

## Local split-pool junctions and round 3 priming

Published Methods (PMC12365068, JATS lines 172–176) and Supplementary
Data 6–9 specify the two ligation linkers and the representative A1
barcode orders. Linker 1 pairs the terminal 15 bases of the right probe
handle to the barcode 1 donor. Linker 2 pairs the terminal 15 bases of
barcode 1 to the barcode 2 donor. The checked views show the inferred
local join between the reporter 3′ hydroxyl and each donor 5′ phosphate.
Each linker retains its 3′ phosphate block. The third-round A1 reverse
primer's last 15 bases pair to the distal barcode 2 arm. The graph
identifies this round as a PCR and leaves its full forward-primer
geometry and occupied reporter population unresolved.

## Single-cell adapter PCR and sequencing

The published Methods, “Library preparation for sequencing, single-cell”
and “Illumina sequencing” (PMC12365068 PDF text lines 834–853 and 888–891),
trace the 0.5 ng aliquot of pooled round 3 product into a 10-cycle adapter
PCR. The reaction names separate P7 forward and P5 reverse primers at
0.4 µM each and 1× KAPA HiFi HotStart ReadyMix. The graph records these
as two structural inputs and a catalyst. The complete orders and their
binding sites on the pooled product remain unassigned. The 0.8× AMPure XP
cleanup supplies the MiSeq v3 paired-end library loaded at 15 pM. Both
reads are 75 nt. Read 1 covers the cell barcode and Read 2 covers the
probe and UMI. These assignments describe acquired DNA reporter reads.

The D1000 TapeStation measurement uses a separate aliquot of the cleaned round 3 pool. In the conditional gel route, the measured size and relative band signal inform band excision from the retained production stock. The assay material does not enter the gel or the adapter PCR.

## The retained A1 example and the two PCRs

The original cell-barcoding Methods give a 20-cycle well-barcoding
PCR. The separate single-cell library preparation adds the final
sequencing adapters in a ten-cycle PCR. The graph records these as
distinct programs. The readout shows the retained A1 reporter example
with its three well barcode regions and the probe UMI before the
molecular route. Supplementary Information p. 7, Figure 4a validates
barcode extraction methods. The exact production P5/P7 primer
sequences and their occupied contacts remain unresolved.

## Standard Illumina adapter ends (review 2026-12-20)

Rechecked the published Methods (PMC12365068 lines 125–190), Supplementary
Data 1 and 6–10 and the Supplementary Information notes and figure legends
(Supplementary Notes 1–2, Supplementary Figs. 3–4). None of these prints the
round 3 forward primer or the P5/P7 adapter primers. Supplementary Note 2
attributes the split-pool idea to a previous procedure “with modifications”.
The Methods give the HybriSeq procedure in full, so that citation does not
delegate a library step.

🟡 The adapter PCR now uses standard Illumina primers, drawn as inferred under
the 2026-12-20 rule for standard vendor chemistry. The published round 3
primers begin with the 3′ 24 bases of the TruSeq Read 1 site
(`CCCTACACGACGCTCTTCCGATCT`). The left probe handle `GACGTGTGCTCTTCCGATCT` is
the 3′ 20 bases of the TruSeq Read 2 site. A P5 primer (P5 arm plus Read 1
site) and a P7 primer (P7 arm plus Read 2 site) extend those partial sites.
The model computes the amplicon from these primers. TruSeq Read 1 and Read 2
then land so that Read 1 crosses the three well barcodes and Read 2 crosses
both probe arms and the UMI. This matches the published read assignment
and the Read 2 parsing in the Methods (first 30 bases left arm, next 30 right
arm). The study does not report whether the native P7 primer carries an i7
index. The model draws the shortest form with no index.

The round 3 forward primer stays an explicit primer exception. Its sequence is
not printed in the sources reviewed.

Published discrepancy: Methods line 126 calls the left-probe handle “a partial
Illumina Nextara read 2”. The printed Supplementary Data 1 sequence is the
TruSeq Read 2 site, not the Nextera Read 2 site. The model follows the printed
sequence. The discrepancy is declared on the page and in the central register.
