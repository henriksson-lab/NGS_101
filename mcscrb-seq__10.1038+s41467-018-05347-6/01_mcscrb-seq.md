# mcSCRB-seq — research-note provenance

The source reading, oligo transcription, and comparison with the original SCRB-seq are
kept in the combined [SCRB-seq and mcSCRB-seq research note](../scrb-seq__10.1101+003236/01_scrb-seq.md).
This short page exists only to point to that shared evidence trail; the public schematic
uses Bagnoli *et al.* 2018 and the linked protocols.io procedure as its defining sources.


## Bounded curation round 2 (2026-10-16)

Inspected: Original PMC6062574 JATS139–155.

Named Maxima H-minus/7.5% PEG and Terra direct polymerase; added post-pooling SPRI cleanup before Exonuclease I, represented as digestion with unresolved fragments. Source specifies15-cycle preamplification,16/50 reads and optional8-base i7 when multiplexing.

Deferred: Detailed protocols.io original and supplement oligos; optional index acquisition representation; size selection and complete intermediate states. This capped pass does not establish a complete source review or publication-wide absence.


## Original library PCR precursor, 2026-12-03

The [paper-linked protocols.io v1 PDF](https://www.protocols.io/view/mcscrb-seq-protocol-nrkdd4w.pdf)
identifies DOI 10.17504/protocols.io.nrkdd4w and explicitly labels the first
hold in step 42 as gap fill. The retained capture-side fragment now proceeds
from a staggered s7 endpoint through this hold before P5NEXTPT5 and N7xx
bind on the unindexed duplex. Their 3′ footprints are the 33-base Read 1 handle
and 15-base s7 sequence. The experimental i7 member remains unassigned.

The published paper reports a 300–800 bp gel slice. Its linked v1 step 51
specifies 300–900 bp. The model ends at amplification and leaves the choice of
size range in individual runs open.

### Preamplified cDNA into Nextera XT

The defining Library preparation section (PMC6062574, text line 149)
reports SPRI purification of the preamplification product, a 10 µL eluate,
PicoGreen quantification and a Bioanalyzer size check. The graph allocates
these analytical samples separately, then selects the reported 0.8 ng
of retained cDNA for Nextera XT. The QC aliquot volumes and the amount
remaining after allocation are unassigned.

The preamplification diagram follows the template-switched cDNA
through pooling, cleanup and exonuclease treatment. The first SINGV6
copy starts at the copied TSO handle and supplies the complementary
strand used to check the later primer register.
