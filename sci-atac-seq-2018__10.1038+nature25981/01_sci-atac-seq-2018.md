# sci-ATAC-seq (2018) — research-note provenance

The source reading and oligo comparison are retained in the combined
[sci-ATAC-seq research note](../sci-atac-seq__10.1126+science.aab1601/01_sci-atac-seq.md).
This pointer avoids duplicating that evidence trail; the schematic itself is tied to the
2018 *Nature* paper and its Supplementary Table S12.

The 2018 Online Methods (PMC5866720 JATS lines 115–137) supply the step conditions drawn on
the schematic; they are summarised in section 3.2 of the combined note. The 8 + dark +
10 index-read splits are 🟡 derived from Table S12 geometry. The paper names a custom
recipe but does not print it.

## Native template at indexing PCR

The original fly Methods add both index primers, NPM master mix, and BSA after reversal of crosslinks and before the opening 72°C hold. The graph shows one prepared reaction that passes through gap filling into cycling. Both Table S12 primer binding sites and the unpaired 5′ index tails are computed on the actual gap-filled T5/T7 precursor. Adding those tails reproduces the represented library. [Published Methods and Table S12](https://doi.org/10.1038/nature25981)

## Tagmentation end classes and indexing PCR

The Methods report stopping the per-well tagmentation and pooling those nuclei
before redistribution into second-round PCR wells. The graph therefore carries
T5/T5 and T7/T7 products into the same stop as the representative T5/T7 product.
The two distinct Table S12 primer contacts define eligibility for the modeled
two-primer library. The checker now represents this classification separately
from physical recovery. The modeled T5/T7 amplicon retains both tagmentation
barcode intervals and receives the two ten-base PCR barcode intervals from the
primer inputs. Recovery of same-end products after PCR and cleanup is unassigned.
[Online Methods and Supplementary Table S12](https://doi.org/10.1038/nature25981)

The published Collection of sci-ATAC-seq data Methods assign FC-121-1012 to the Nextera PCR Master Mix. Illumina Reference Guide 15027987 v01, printed p. 25, lists FC-121-1012 as the 96-index Nextera Index Kit and lists NPM among DNA Library Prep Kit components. The schematic uses the study’s NPM reagent name and leaves the master-mix catalogue identity unassigned. The study-supplied primer families come from Supplementary Table S12. Amini et al., cited by the study, independently use FC-121-1012 for indexing primers and list NPM under FC-121-1031. Their 51-base HiSeq 2000 sequencing run does not assign the cycle counts for the sci-ATAC-seq NextSeq indexes. [Amini et al. Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4409979/)
