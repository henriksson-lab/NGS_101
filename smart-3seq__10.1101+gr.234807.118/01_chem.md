
### Measured normalization before NextSeq loading

The published library sequencing Methods use dual-labeled probe qPCR
to determine the equimolar pool. Quail et al. (2008), Quantification,
p. 1009, describes the cited adapter-targeted assay. The model now
tracks the qPCR aliquot and its concentration estimate separately.
The estimate informs pooling, and only the retained indexed stock
is pooled. Exact study assay oligo orders and calibration details
remain open. The Methods identify NextSeq High Output v2 FC-404-2005
and PhiX FC-110-3002 for the selected reference-RNA run.
[Smart-3SEQ Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6836736/) ·
[Quail et al.](https://doi.org/10.1038/nmeth.1270)

## Source follow-up

Published main Methods name the Agilent 2200 TapeStation with High Sensitivity D1000 for profiling the study libraries’ fragment sizes. Supplemental File 2 recommends a Bioanalyzer or equivalent for the general protocol. The graph follows the study instrument for the reference RNA preparation and distinguishes sizing from the qPCR used to normalize the library pool.

The first cDNA now appears before the switched duplex. The representative terminal dC tract follows Supplemental File 1, which describes extension and template switching within a single RT incubation. The 2S oligo and SMARTScribe are carried into the switch from that mixture.

The dual-labeled probe citation is Quail et al. (2008), Supplementary Protocol 11 (supplement on disk as `41592_2008_BFnmeth1270_MOESM193_ESM.pdf`). 🟢 It prints c_qPCR_v2.1 `AATGATACGGCGACCACCGAGATC`, PE_qPCR_v2.2 `CAAGCAGAAGACGGCATACGAGATC` and the probe DLP `[6FAM]CCCTACACGACGCTCTTCCGATCT[TAMRA]`. 🟡 Foley et al. print no qPCR orders of their own, so the model uses these cited oligos as an inferred inheritance. Both primers land on the representative library. The probe pairs within the Read 1 arm. The 3′-terminal C of PE_qPCR_v2.2 pairs with the first base of index 1 (`CGTGAT`). It mismatches libraries whose printed index does not begin with C.

🟢 Supplemental File 2, p. 10, prints 48 six-base `[i7]` choices for the P7 indexed primer. The page draws index 1 (`CGT GAT` on the primer strand, read as `ATCACG`) as a representative printed member. Foley et al. do not list which index each reference-RNA library carried.
