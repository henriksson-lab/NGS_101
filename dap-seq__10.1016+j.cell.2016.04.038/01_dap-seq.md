# DAP-seq

[O'Malley et al., defining Cell article](https://doi.org/10.1016/j.cell.2016.04.038), *Cistrome and Epicistrome Features Shape the Regulatory DNA Landscape* (2016).

🟢 Received source: associated author manuscript NIHMS790647/PMC4907330, not a claimed final-equivalent body. ExperimentalProcedures148 supplies the positive nativeDNA affinity preparation;150 describes a separate amplified-DNA comparison. Mandatory whole-bundle scraper returned zero sequences; this is not absence evidence. The actual source PDFsmmc1/mmc5 and three workbooks are gated/TDM. Their exact per-file contents are unverified; the main names SupplementalExperimentalProcedures but does not map them to one verified acquired PDF here.

🟢 Native DAP-seq: extract gDNA from youngArabidopsis leaves, fragment and ligate truncatedIlluminaTruSeqadaptors. Separately express Halo-taggedTFs in an in-vitrowheatgerm system. Immobilize Halo-TFs onMagneHaloTagbeads and wash; incubate with the prepared DNA library, wash beads, elute DNA and amplify with indexedTruSeqprimers. SourceHiSeq2500,100bp single reads. This is a positive ordered preparation beyond the abstract. It retains a native genomic DNA library before binding rather than replacing it with randomly synthesized motifs or a PCR-amplified input.

🟡 The private graph owns that coarse molecular route. DNA library and TF/bead factories are independent inputs/preparations before actual binding; the protein preparation is not a fresh DNA template. Full TF/linker sequences, DNA methylation positions, truncation endpoints, fragmenter, quantities, binding conditions, whole primers, library ends and read landing remain unassembled; no modernTruSeq or2017detailedrecipe is inherited by name. Captured/eluted DNA remains separate from washes and residual beads, without perfect binding specificity/yield assumptions.

🟢 Associatedmain150 separately describes ampDAP: PCR-amplify standardDAP library to remove modifications before binding (15ng/50µlPhusion/A-Boligos10cycles), then20cyclepostbindingPCR. Those numbers are not substituted for the selected nativeDAP route or split into another entry merely as a parameter branch. ChIP-seq comparators are also separate.

## Unresolved source update

The [published correction reproduced by Rutgers](https://www.researchwithrutgers.org/en/publications/erratum-cistrome-and-epicistrome-features-shape-the-regulatory-dn/) restores the omitted 5′ phosphate on Adaptor B and replaces the reverse-complemented index primer order with the one used. The model uses both corrected orders. The 2017 protocol prints an extended B strand and an index primer with a different 3′ endpoint. Those later orders are kept separate from the corrected 2016 workflow. The defining full supplements mmc1/mmc5 and historical vendor instructions remain open.

## Post-binding PCR precursor

The associated manuscript (PMC4907330, Experimental Procedures line
148) describes bead washing, DNA elution and amplification with indexed
TruSeq primers. The graph now tracks the eluted DNA separately from the
beads and uses the eluate as the PCR geometry reference. Its exact
opposite adapter strand, cycle count and native binding sites remain
unassigned. The corrected 20-base Adaptor B pairs with the exact 3′
footprint of the corrected index primer. The displayed six-base index
window leaves the actual study member open.
[2017 protocol, Materials](https://escholarship.org/content/qt3k8311t2/qt3k8311t2.pdf#page=8)

### Library read acquisition

The publisher Methods confirm a 100-base single read on HiSeq 2500.
The archived and publisher supplemental procedure links could not be
opened in this pass. The run index mask and exact native primer
landings remain open. No reads were sampled.
[Published Cell Methods](https://www.sciencedirect.com/science/article/pii/S0092867416304810)
