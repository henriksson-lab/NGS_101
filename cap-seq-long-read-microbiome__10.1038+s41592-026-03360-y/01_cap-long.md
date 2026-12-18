# CAP-seq (long-read microbiome)

Mengzhen Li, Shiyan Li, Hengxin Liu et al. *Large-scale single-cell long-read genomics enables high-resolution microbiome profiling*. Nature Methods, 16 December 2026. [Version of record](https://doi.org/10.1038/s41592-026-03360-y)

CAP-seq profiles microbial communities by grouping genomic long reads by the cell from which they originated. Permeable capsules retain genomic DNA while allowing biochemical processing in bulk. The capsule supplies the compartment identity. The barcoding step records that identity in DNA so it can be recovered after pooling.

## Workflow shown by the journal article

Figure 1 and Extended Data Figure 1 follow microbial cells through encapsulation, lysis and whole-genome amplification. Tagmentation fragments the amplified DNA. A second compartmentalization pairs capsules with barcode beads. Capsule dissolution releases the barcoded DNA for bulk PCR, followed by Nanopore library preparation and sequencing.

## Oligos and reported read structure

[Supplementary Table 1](https://static-content.springer.com/esm/art%3A10.1038%2Fs41592-026-03360-y/MediaObjects/41592_2026_3360_MOESM4_ESM.xlsx), sheet `Primers_&_sequences`, identifies the following sequences in the table's printed orientation. The sheet directs the linear PCR primer entry to the barcode-bead row. It lists these entries without chemical modification annotations.

| Entry | Sequence or structure |
|---|---|
| Tn5 ME and adaptor N7 | `GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG` |
| Tn5 ME and adaptor N5 | `CTGTCTCTTATACACATCTGACGCTGCCGACGA` |
| Bulk PCR forward primer | `CTACACGACGCTCTTCCGATCT` |
| Bulk PCR reverse primer | `TCGTCGGCAGCGTC` |
| Barcode-bead oligo | `CTACACGACGCTCTTCCGATCT` · `NNNNNNN` · `ACAG` · `NNNNNNN` · `GTCA` · `NNNNNNN` · `GTCTCGTGGGCTCGG` |

The sheet's **Final read** row places the PCR handle, cell barcode, N7 interval, genomic fragment and N5 interval in that order. The cell barcode occupies 29 bases in this representation, including two four-base linkers between three variable seven-base blocks. The genomic fragment varies in length. The worksheet uses placeholder bases for that fragment.

The bead oligo begins with the forward PCR primer sequence and ends with the first 14 bases of the N7 entry. Computing the reverse complement of the reverse PCR primer gives `GACGCTGCCGACGA`, the terminal 14 bases of the displayed N5 interval. These matches identify the two PCR-handle intervals in the reported read orientation. Polymerase contacts in the preparation require the strand geometry at each step.

## Source review and open questions

The article preview exposes the abstract, Figure 1, Extended Data Figures 1–2, references, supplementary-file descriptions and Data Availability. The Methods body requires subscription access. The supplementary PDF's Notes 1–3 discuss comparisons and downstream analyses. The separate workbook supplies the N7/N5 intervals, bead oligo and PCR primer entries above.

The workbook's **Final read** row establishes an ordered read interval. The study's tagmentation duplex and end chemistry, barcoding contact, and Nanopore library ends, adapter and run configuration still require verification against the full Methods and the applicable procedural originals. The article identifies [NGDC project PRJCA047574](https://ngdc.cncb.ac.cn/bioproject/browse/PRJCA047574) as its sequencing deposit. Read analysis is pending the procedural-source review and exact run assignment.

The [bioRxiv v3 review](02_biorxiv-v3.md) records the historical preparation. See the [retrieval manifest](ref/MANIFEST.md) for the journal sources.
