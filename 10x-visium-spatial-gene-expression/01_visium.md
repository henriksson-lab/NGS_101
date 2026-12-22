# 10x Visium Spatial Gene Expression

## 1. What it is

Visium captures polyadenylated RNA from a permeabilized tissue section on a glass array whose oligo-dT primers carry known spatial coordinates and UMIs.

## 2. Sources and evidence

- 🟢 10x Genomics, *Visium Spatial Gene Expression Reagent Kits User Guide*, CG000239 Rev F.
- 🟢 The guide defines imaging followed by permeabilization, on-slide reverse transcription, on-slide second-strand synthesis (Step 2.1), denaturation with 0.08 M KOH for 10 min and transfer of the eluate into 1 M Tris pH 7.0 (Step 2.2 a–g; the slide may then be discarded), qPCR cycle determination, cDNA amplification and SPRIselect cleanup (Steps 3.1–3.3), combined fragmentation/end repair/A-tailing, double-sided size selection, adaptor ligation, post-ligation cleanup, sample-index PCR and a final double-sided size selection (Steps 4.1–4.6).
- 🟡 The guide does not state slide attachment chemistry. The model infers that the KOH eluate carries the second strand printed in the Appendix p. 69, because the first strand is primed by the surface oligo.
- 🟢 The sequencing layout is Read 1 28 cycles, i7 10 cycles, i5 10 cycles and Read 2 90 cycles (Introduction p. 17 library figure); Read 1 contains a 16-nt spatial barcode and 12-nt UMI.
- 🟢 The **Oligonucleotide Sequences appendix** (CG000239 Rev F, pp. 70–71) prints the slide capture primer as `5′-CTACACGACGCTCTTCCGATCT-N16-N12-(T)30VN-3′`, with spatial barcode `N16` and UMI `N12`. The model's partial Read 1 is `{{= visium.SLIDE_READ1 }}` ({{= len(visium.SLIDE_READ1) }} nt); round 2026-10-17-breadth-first-06 corrected a repository slice that had added one extra 5′ C to the slide and cDNA forward primers. It prints the TSO `5′-AAGCAGTGGTATCAACGCAGAGTACATrGrGrG-3′`, preserving three terminal RNA guanosines.
- 🟢 The same appendix prints second-strand primer `AAGCAGTGGTATCAACGCAGAG`, cDNA PCR forward `CTACACGACGCTCTTCCGATCT`, and cDNA PCR reverse `AAGCAGTGGTATCAACGCAGAG` (all 5′→3′). The reverse primer is the same sequence as the second-strand primer.
- 🟢 The ligation adapter is shown as top `5′-GATCGGAAGAGCACACGTCTGAACTCCAGTCAC-3′` and bottom `3′-TCTAGCCTTCTCG-5′`, leaving a 3′ T overhang on the bottom strand for the dA-tailed insert. The appendix also gives the fixed flanks of both 10-nt sample-index PCR primers; the variable index values depend on the chosen Dual Index TT well.
- 🟢 The [original 10x Dual Index TT Set A table](https://cdn.10xgenomics.com/raw/upload/v1655151898/support/in-line%20documents/Dual_Index_Kit_TT_Set_A.json) publishes the i7 and both i5 workflow orientations for all 96 wells. The guide does not specify which well an individual run used.
- 🟢 [10x Space Ranger spatial-output documentation](https://www.10xgenomics.com/support/software/space-ranger/latest/analysis/spatial-outputs) states that the spot barcode inclusion list and slide-coordinate mapping are bundled with Space Ranger and written to `tissue_positions.csv`; it lists 4,992 barcodes for the 6.5-mm Visium array. The barcode set is therefore accessible as analysis reference data, although individual spot bases are not recopied into this schematic.
- 🔴 The guide does not identify the slide attachment chemistry or a single fixed spatial-barcode/UMI species; the appendix gives the complete *sequence pattern* and the random/spot-specific windows. [Space Ranger documentation](https://www.10xgenomics.com/support/software/space-ranger/3.1/analysis/spatial-outputs) locates the barcode inclusion list in its distribution and reports the spot-to-barcode map in `tissue_positions.csv`; a physical slide serial and selected TT well remain run-specific.

## 3. Molecular path

The spatial coordinate is installed during reverse transcription, before cDNA leaves the slide. Second-strand synthesis also takes place on the slide; KOH denaturation then moves the cDNA into a tube. Subsequent library construction is bulk, but the inline barcode preserves the originating capture spot.

## 4. Open questions

- Slide attachment chemistry and the strand left on the slide are not printed in CG000239 Rev F.
- qPCR is represented as a consumed 1 µL analytical aliquot with its cycle-selection role; its complete fluorescence/threshold reaction is outside the native graph.
- 🟡 2026-12-20: the Rev F overview figure (CG000239 Rev F .pdf.txt lines 1270–1296) draws the capture strand with its Read 1 end on the slide, which supports the inferred second-strand transfer. The cDNA amplification after KOH transfer (Rev F and the Rev A handoff) now has a strand contact: the forward PN-2000089 primer pairs with the 3′ partial Read 1 complement of that strand, and the reverse primer pairs with the copy of the TSO end. 10x does not disclose the attachment chemistry. The Rev F sample-index PCR now derives a representative route from the printed fork, as described below.

## 5. Native graph migration, 2026-10-18

Read the printed Rev F guide: Appendix oligonucleotide/intermediate panels (text lines 4960–5118), second-strand synthesis/denaturation, qPCR and cDNA amplification (2880–3510), index PCR and final size selection (4253–4415). Ran the bundle oligo scraper and followed its relevant pointers into this original. This pass inspected one original; TT tables and Space Ranger material were not re-read.

The local graph now follows first-strand RT/template switching → second-strand duplex → conditional KOH-released single strand → amplification. The source qPCR aliquot is distinct from the main approximately 35 µL amplification pool. Fragmentation/end preparation produces a population of fragment ends, rather than preserving a full cDNA as an exact cleavage product. The ligation product carries the printed partial Read 1 and forked Read 2 adapter, without P5/P7 or sample indexes; the printed index primers create the indexed final product. Both PCR declarations retain the actual incoming molecular state and explicitly leave native first-cycle geometry unresolved. The final Step 4.6 0.6X/0.8X double-sided selection now records first-cut beads and second-cut supernatant as physical waste, with the final eluate sequenced at 28/10/10/90 cycles. No shared protocol finisher selects these products.

This is a bounded migration check, not an absence audit. Slide attachment and native PCR validation remain open model/source questions; no missing-information conclusion is accepted.


## Versioned cDNA export for Spatial VDJ — 1 November 2026

🟢 Engblom SpatialVDJ cites the exact **CG000239RevA** original, now retrieved into
this external source bundle. Inspected cover/revision, cDNA amplification/cleanup
Steps4.2–4.3 pp49–50 and original Appendixp75, including source slide-primer,
PN3000228 TSO, PN2000089 primers and printed amplified-duplex pattern. Mandatory
primer scraper rerun. No RevF-to-RevA whole-protocol equivalence is asserted.

`tools/visium_rev_a.py` owns the separately versioned amplified-cDNA component and
exports its purified full-length duplex before fragmentation. It starts from the
source-recovered cDNA boundary; earlier slide release and native first-cycle PCR
geometry remain unassigned. Its source-printed cDNA output and primer orders are
independently source-tested. The current RevF graph separately exposes its own
post-cDNA-cleanup intermediate; neither is the indexed final sequencing library.

The page displays both named exports with revision and scope. SpatialVDJ selects
RevA and checks phase, identifier widths and its known universal primer sites. State
copying preserves features and uncertainty; a successful handoff is not evidence
that every upstream biochemical reaction has been validated.

## Rev F sample-index PCR fork audit

🟢 CG000239 Rev F §4.5, p. 56, gives one thermal program with the i5/i7 primer pair and a common Amp Mix. Appendix p. 71 prints the native ligation product, the two primer patterns, and the final indexed duplex. The native cDNA duplex carries a long Read 2 arm on one strand and a short adapter stem on the other. The primer scraper was rerun and the p. 71 drawing and printed strands checked in the original.

🟡 The two separated strands support different first copies in the same PCR. The i5 primer uses a 13-base 3′ footprint on the short-arm parent and produces a copy ending at the short stem. The i7 primer uses its entire 21-base footprint on the long-arm parent. Copying that i7-extended strand with i5 yields the full indexed top strand. A further i7 copy yields the complementary indexed strand. Both derived strands are checked against the Appendix product, including the spatial barcode, UMI, and sample-index positions. The graph treats these as molecular states within one thermal program, with later fate unassigned for the short-arm first-copy class.

The transcript, spot barcode, UMI, and selected TT-well bases stay symbolic. This derivation covers the printed barcode-bearing class. Other fragments, PCR yield, pre-fragmentation WTA first-cycle geometry, and the separately owned Rev A export remain outside this audit.

🟢 Rev F §4.7 uses 1 µL of 1:10 diluted indexed library for Bioanalyzer sizing. Appendix quantification starts with 2 µL of library stock for KAPA qPCR. Page 61 permits pooling based on tissue-covered spots and per-spot read depth and keeps samples sharing an index in separate lanes.


The guide prints the cDNA amplification forward primer. It has a full
contact on the conditional released second-strand model, which is shared
by the qPCR aliquot and production PCR. The local view does not assign
the attachment or the native released-strand identity.
