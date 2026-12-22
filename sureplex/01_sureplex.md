# SurePlex with VeriSeq PGS

## Sequencing boundary review — 2026-12-19

VeriSeq guide 15052877 v05 names Nextera PCR Master Mix, S503/S504 and
N701–N712. Illumina Adapter Sequences v22 prints the matching Nextera
S5/S7 arms and primer bodies, the physical S504 (AGAGTAGA), and the
physical N701 (TCGCCTTA). The linked pooling guide gives S504/N701
as one example. The N701 sequence entered in the MiSeq sample sheet
is TAAGGCGA. The inferred route follows one compatible selection.
The exact historical ATM lot and well assignment remain open.
[Illumina adapter and primer sequences v22](https://support-docs.illumina.com/SHARE/AdapterSequences/1000000002694_22_ilmn-adapter-sequences.pdf)
[Illumina Index Adapters Pooling Guide v17](https://support-docs.illumina.com/SHARE/IndexAdaptersPooling/Content/ColorBalance.htm)

The visible route follows the representative gapped Tn5 product,
copies its adapter sites during the source's initial 72 °C hold,
then shows both indexed PCR arms. NaOH releases single-stranded
DNA. The readout shows the two possible isolated orientations with
the same primer-derived sequences through pool preparation. The
strand released in a particular reaction, index acquisition cycles
and exact MiSeq reagent insert 15055896 remain open.


## Defining source revisions

🟢 SurePlex Summary Protocol **15053626 v02, September 2020**; VeriSeq PGS Library Prep Reference Guide **15052877 v05, August 2021**; Guidance Note **1000000138837 v00**. Printed titles/revision identities were checked. The source bundle scraper returned zero oligos; that is not evidence of source-wide absence. Later adapter-sequence tables do not supply historical native strands or index widths here.

## Native amplification and tag preparation

The selected cell route performs source lysis/extraction, then the commercial **12-cycle preamplification** and separate **14-cycle amplification**. Their named buffers/enzymes and cycle programs are explicit. Buffers are declared as conditions; no physical primer pool is assigned to a buffer whose composition is unverified. Primer-pool species, first-copy architecture and native product ends remain unresolved, so these two stages use bounded commercial transitions. They do not assert an isothermal mechanism or a single symmetric PCR primer.

A parallel PBS no-cell control passes through the same two amplification stages as a separate reaction. Possible artifacts retain unresolved molecular identity/fate. The guidance note says they may yield unmapped sequencing reads which the system filters; that computational filter does not discard the material physically.

The library route selects **1 ng unpurified WGA product**, tagmentates with VeriSeq ATM/TD at 55°C for 5 min, neutralizes with NT at room temperature for 5 min, then performs the source initial **72°C 3-min extension** before 12-cycle PCR. Named S503/S504 and N701–N712 primer families remain native unknown strands; no eight-base physical/index-read default or completed Nextera shell is inserted.

Actual NT-treated/extended native fragment strands enter PCR. Other Tn5 end classes and original/off-target PCR molecules retain unresolved recovery. They are not discarded merely because they may fail a preferred amplification route.

## Physical normalization and sequencing

🟢 Source PCR cleanup uses 45 µl AMPure per 45 µl reaction, two 80% ethanol washes and RSB elution. LNA1/LNB1 normalization binding is followed by **two separate LNW1 washes**. NaOH elution yields source **single-stranded** library, then 25 µl supernatant is transferred into LNS1. Equal volumes of normalized libraries are pooled, diluted with HT1 and heat-treated before loading.

The final graph material stays single-stranded; no separate completed duplex panel is drawn. Normalization capture chemistry, selected strand identity, exact ends/index members/widths and class-specific carryover remain unassigned.

The Guidance Note describes a **36-cycle short-read recipe with single- or dual-index options**. This page selects the named dual-index preparation; acquired index-cycle counts and the exact native read mask are unassigned. No read-2 acquisition is implied.

## Bounded migration scope

This implementation uses the parent's three-original source handoff, with the same named source spans checked for identity, native amplification/NT/PCR/normalization and control/short-read qualifications. It adds no fourth original, recursive source hunt or missing-information acceptance. Single-index preparation, native primer chemistry, normalization-bead mechanism and run-specific details remain deferred; historical review status is preserved.


## Regional N701 example

The VeriSeq PGS v05 guide identifies N701 among the i7 primers in the dual-indexed preparation. Illumina’s [Nextera DNA indexes table](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/Nextera-DNAIndexes.htm) gives the physical N701 bases as `TCGCCTTA` and the sample-sheet orientation as `TAAGGCGA`. The schematic shows the physical interval on one representative PCR product strand, inferred from the matching identifier. It leaves the flanks, sample assignment, exact VeriSeq lot, and the identity of the strand recovered by normalization open.

## ATM adapters (round 2026-12-20-unresolved-primers)

The VeriSeq PGS guide (15052877 v05, Tagment Input) names ATM (Amplicon Tagment Mix) but prints no oligos. 🟡 The model now draws the loaded ATM adapters as the standard Nextera transposase adapters printed in Illumina Adapter Sequences 1000000002694 v22, "Nextera Transposase Adapters": Read 1 `TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG` and Read 2 `GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG`, each paired with the mosaic-end complement `CTGTCTCTTATACACATCT`. This is inferred standard vendor chemistry. The guide's S503/S504 and N701–N712 index primers prime only on the S5 and S7 handles, so the transferred strands must carry them. Illumina does not print the ATM composition itself. The tagmentation and initial-extension temperatures are now graph conditions rather than visible labels.
