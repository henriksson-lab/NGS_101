# CEL-Seq2 — source note

The detailed source audit, oligo transcriptions, protocol steps, and comparison with the
original CEL-Seq method are retained in the companion
[CEL-Seq / CEL-Seq2 research note](../cel-seq__10.1016+j.celrep.2012.08.003/01_cel-seq.md).

**Defining source:** Hashimshony T *et al.* “CEL-Seq2: sensitive highly-multiplexed
single-cell RNA-Seq.” *Genome Biology* 17, 77 (2016).
doi:[10.1186/s13059-016-0938-8](https://doi.org/10.1186/s13059-016-0938-8).

The schematic uses the CEL-Seq2 RT-primer and randomhexRT sequences printed in
Supplementary Table S2 (Additional file 5, MOESM5) and the 96-member primer list in
the detailed protocol (Additional file 4, MOESM4). Additional file 6 (MOESM6) is the
separate Fluidigm C1 workflow, not an oligo table; this schematic follows the manual
well workflow. The detailed protocol calls for Illumina
RP1 and indexed RPIX, directing readers to Illumina for their sequences. The
[official Illumina TruSeq Small RNA adapter table](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/TruSeq-SmallRNA.htm)
(document 1000000002694 v22) prints both oligos and the RPI index table. The model uses
RP1 and representative RPI1; the actual indexed RPIX member used in each experiment is
not specified. Their 3′ ends land on 16 and 21 known bases, respectively,
of the selected CEL-Seq2 cDNA template. The transcript insert and cell UMI/barcode are
variable; sequencing-primer placement remains unverified.

## Bounded source pass, 2026-10-17 (round breadth-first-07)

Read in the published PMC4848782 package (`$CHEM_DATA/sources/cel-seq2__10.1186+s13059-016-0938-8/`):
JATS Results (primer shortening, reagent changes, ligation-free library, C1) and
Methods (CEL-Seq2 modifications 1–4, Barcode design, Sequencing); Additional file 4
detailed protocol, docx text lines 1–49 (reagents, primer design) and 166–339 (cell
isolation through library QC and sequencing); Additional file 5 Table S2 (lines 1–21).
The oligo scraper was run on the bundle; the RT-primer family (lines 51–146 of
Additional file 4), Table S2 designs and randomhexRT were checked against those lines.

Changes to the schematic, all 🟢 from Additional file 4:

- The tube/plate workflow is now declared step by step in `tools/chem.py` instead of
  through the shared barcoded-IVT helper: SuperScript II RT (42 °C 1 h) with ERCC
  spike-in, 70 °C 10 min heat inactivation, second strand with E. coli DNA polymerase I,
  E. coli DNA ligase and RNase H (16 °C 2 h), pooling of the cells for one IVT, AMPure XP
  with PEG/NaCl bead buffer, MEGAscript T7 IVT (37 °C 13 h), ExoSAP-IT "to remove
  primers" (37 °C 15 min), Mg²⁺ fragmentation (94 °C 3 min) with EDTA stop, 1.8× RNAClean XP,
  randomhexRT library RT (25 °C 10 min, 42 °C 1 h), Phusion HF PCR with RP1/RPIX
  (11 cycles, up to 15) and two 1× AMPure XP cleanups.
- Unincorporated RT primers are carried as a separate material from the first RT to
  the ExoSAP-IT step; their digestion products are only removed physically by the
  RNAClean XP cleanup. Whether the earlier cDNA bead cleanup already removes some of
  them is not stated. 🟡
- Apparent source inconsistency on the barcode set, shown on the page: the protocol
  says "If not using all 48 primers" (line 48) but lists 96 primers (lines 51–146), and
  the Methods say 168 barcodes were selected. The schematic draws one variable 6-nt
  barcode and does not choose a set size.

Still open: the protocol allows replacing the cDNA bead cleanup by 65 °C for 20 min (not
drawn as a branch); internal aRNA fragments without the RA5/UMI/barcode end are not
drawn as an off-product; the actual RPIX indices; the Fluidigm C1 branch
(Additional file 6); and the CEL-Seq 2012 predecessor paper, which remains
inaccessible.


## Native randomhexRT precursor and founding PCR copies

The published paper describes attaching the Illumina arm through
randomhexRT instead of ligation. Additional file 4 orders
randomhexRT first and then RP1/RPIX amplification. 🟡 The updated
workflow draws the first DNA copy as a single strand beginning
with randomhexRT. RP1 anneals through 16 bases of copied RA5.
The resulting strand presents the complementary 21-base
randomhexRT tail for RPI1. A subsequent RP1 copy establishes
both sites on the representative duplex for further
amplification. These events occur in the same PCR. The actual
random-hexamer site, index choice and unproductive RNA fragments
remain open.

### Between aRNA fragmentation and cleanup

The published Detailed CEL-Seq2 Protocol in Additional file 4 orders heat fragmentation, addition of EDTA on ice, magnetic bead removal, and transfer of the supernatant into a fresh tube before RNAClean XP cleanup. The graph carries the ExoSAP digest mixture through these operations. The two cleanup steps have distinct removed fractions, with species-specific recovery unassigned. [Hashimshony et al., Additional file 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC4848782/)

### T7 mix and cDNA carried into ExoSAP-IT

The published detailed protocol (Additional file 4, IVT and ExoSAP
sections) prepares one mix with T7 polymerase, buffer and four NTPs.
The graph distinguishes their three roles within that prepared mix.
T7 copies the pooled cDNA while the original duplex templates remain
in the mixture. The aRNA and those templates enter the ExoSAP-IT step
together, along with carried free primers.

🟢 Additional file 4 offers optional RNA Pico Bioanalyzer QC after fragmented aRNA recovery. The depicted QC route takes 1 µL of eluate for the assay and retains the library RT stock, with 70 °C heating applied only to the assay aliquot. For very small inputs, the authors allow skipping this assay and resuspending the beads in 5.5 µL instead of 7 µL.


CEL-Seq2 Additional file 4, reverse transcription and second-strand reaction. The copied RNA interval pairs with the first cDNA in the intermediate view. The primer-derived T7 end remains unpaired there and gains its complement in the following DNA synthesis.

The manual procedure pools independently barcoded wells after
second-strand synthesis. The schematic follows one well's duplex
through the pool into the bead cleanup and IVT. The other contributing
wells retain their independent lineage and their barcode identities
remain unassigned in this view.
[Additional file 4, second-strand synthesis and cDNA cleanup](https://doi.org/10.1186/s13059-016-0938-8)


The CEL-Seq2 author protocol specifies two AMPure recoveries of the
amplified library before final QC and sequencing. The schematic
carries the same representative library duplex through both cleanups
and into the QC-retained stock. Before library synthesis, the
tag-retaining fragmentation view uses the RNA already present in the
post-IVT ExoSAP-treated reaction.
[Published protocol, Additional file 4](https://doi.org/10.1186/s13059-016-0938-8)

## Retained randomhexRT primer and RNA template

The cDNA used for library PCR begins with the previously supplied
randomhexRT primer. The fragmented aRNA remains present alongside the
DNA copy after RT. Its eventual fate remains unassigned. The
following RP1 extension uses the selected single DNA strand.

### Independent well barcodes survive pooling

Additional file 4 pools the wells assigned to a single IVT after second-strand
synthesis, then applies the bead cleanup to that pool. The view tracks the
representative well’s duplex and an independent class of promoter-bearing DNA
from the other wells. The IVT output shows separate RNA copies from those
additional templates alongside the representative and ERCC RNA classes.
[Published CEL-seq2 article and Additional file 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC4848782/)
