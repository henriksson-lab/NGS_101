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
