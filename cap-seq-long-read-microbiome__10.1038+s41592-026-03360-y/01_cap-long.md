# CAP-seq (long-read microbiome)

Mengzhen Li, Shiyan Li, Hengxin Liu et al. *Large-scale single-cell long-read genomics enables high-resolution microbiome profiling*. Nature Methods, 16 December 2026. [Version of record](https://doi.org/10.1038/s41592-026-03360-y)

CAP-seq profiles microbial communities by grouping genomic long reads by the cell from which they originated. Permeable capsules retain genomic DNA while allowing biochemical processing in bulk. The capsule supplies the compartment identity. The barcoding step records that identity in DNA so it can be recovered after pooling.

## Step-by-step protocol

This route follows the capsule-based library in the published Methods and the cited [CAP-seq protocol v1](https://doi.org/10.17504/protocols.io.yxmvm8rp6g3p/v1). Supplementary Table 1 establishes the oligos and reported read interval.

1. **Encapsulate the cells.** Microbial cells enter permeable hydrogel capsules. The route follows material from one occupied capsule.
2. **Lyse cells inside the capsules.** Lysis releases genomic DNA, which stays in the compartment while reagents can exchange with the bulk solution.
3. **Amplify the retained genomes.** Phi29 polymerase copies each capsule’s genomic DNA by multiple displacement amplification in the presence of inorganic pyrophosphatase. The DNA remains compartmentalized. The initiating primer is unresolved.
4. **Tagment the amplified DNA.** ABclonal Tag Enzyme 50 fragments and tags the amplified DNA inside the capsules. The [RK20239 T50 user manual](https://img.abclonal.com/abclonal-manage/Datasheet/NGS/RK20239.pdf#page=6) depicts a staggered fragment with adapters on opposite strands before gap filling. The workbook supplies N7 in transfer orientation and N5 in the read orientation. Reverse-complementing the N5 interval gives the N5 handle followed by the same 19-base mosaic end. The diagram represents one inferred N7/N5 fragment with a nine-base gap beside each recessed 3′ end.
5. **Add the capsule barcode.** A second droplet step pairs capsules and barcode beads. The bead oligo supplies a PCR handle, three variable barcode blocks separated by two fixed linkers, and an N7-matching interval. The Methods describe linear amplification from the released single-stranded bead primers. The first extension is represented as filling the stagger and copying the handles. This makes the complementary N7 sequence available to the 3′ end of the released bead primer. The filled template and contact are inferred from the initial extension, the matching 15-base handle, and the reported read.
6. **Release and pool the barcoded DNA.** After the barcoding droplets are broken, alkaline capsule dissolution releases the fragments into bulk solution. Neutralization and magnetic-bead purification recover DNA for PCR. The fragments retain their cell barcode.
7. **Amplify by bulk PCR.** The listed primer pair amplifies the barcode-bearing fragments. The forward primer sequence matches the displayed read's first handle, and the reverse primer's reverse complement matches the end of N5. Exact binding geometry in the pre-PCR molecules remains open.
8. **Prepare the Nanopore library and sequence.** The Methods name the Oxford Nanopore V14 ligation and Native Barcoding Kit 24 preparations after bulk PCR. The workbook shows the read interval from the PCR handle through the barcode and genomic insert to N5. The precise adapter-end assembly and individual native sample-barcode orders remain open.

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

The 34-base N7 adapter arm comprises the 15-base Nextera handle `GTCTCGTGGGCTCGG` and the 19-base Tn5 mosaic end `AGATGTGTATAAGAGACAG`. The bead oligo begins with the forward PCR primer sequence and ends with that 15-base Nextera handle. The authors locate the same handle in Nanopore reads to find the adjacent cell barcode. Computing the reverse complement of the reverse PCR primer gives `GACGCTGCCGACGA`, the terminal 14 bases of the displayed N5 interval. Exact polymerase contacts in the preparation require the strand geometry at each step.

The schematic starts with a local duplex window in the amplified genomic DNA. Its bases are variable. The inferred tagmented duplex shows separate short mosaic-end partners and both strand breaks. After gap filling and barcode incorporation, the figure follows the read-compatible copy through pooling. The forward and reverse PCR handles bracket the workbook's read interval, which supports the inferred PCR duplex with the genomic interval compressed. The final library view shows the reported strand interval carried into sequencing. The physical Nanopore adapter ends remain unresolved.

## Source review and open questions

### MDA priming and mixture

The published **Whole-genome amplification** paragraph and protocol v1 steps 31–36 name Phi29 polymerase, pyrophosphatase, dNTPs, and reaction buffer. The initiating oligo remains unidentified in the two reviewed MDA component lists. Supplementary Table 1 assigns its primers to barcoding and bulk PCR. The [Vazyme N106 manual](https://www.biorbyt.com/images/pub/media/additional_documents/New_site/Manual/vazyme/N106-01.pdf#page=1) lists random primer as a user-supplied material for the enzyme's generic application. Its recommendation leaves the CAP-seq primer type and length unresolved.

The journal MDA paragraph prints **20 mM dNTP** and **2×** reaction buffer in the mixture. Protocol v1 step 32 prints **2 mM dNTP** and names the **10×** buffer stock without a dispensing volume. The sources leave the concentration basis and exact mixture unresolved. The 372 µL value in the article belongs to the later linear barcoding mixture.

### Library handoff

The paper names SQK-LSK114 and SQK-NBD114.24 and describes sequencing with a P2 Solo connected to a GridION Mk1. It reports a FLO-PRO114M PromethION flow cell, while v1 step 58 prints FLO-MIN114. Oxford Nanopore documents [GridION Mk1 as a compatible P2 Solo host](https://nanoporetech.com/document/requirements/promethion-2s-it-req). The journal flow-cell identifier is used for the published route. The generic manufacturer link gives no exact revision for the combined preparation. The workbook's **Final read** row establishes an ordered read interval. The exact T50 stock loading and native adapter ends remain open.

The authors locate the N7 motif and extract adjacent whitelist-validated cell barcodes before grouping long reads. The article identifies [NGDC project PRJCA047574](https://ngdc.cncb.ac.cn/bioproject/browse/PRJCA047574) as its deposit. Read analysis is pending the procedural-source review and exact run assignment.

The [bioRxiv v3 review](02_biorxiv-v3.md) records the historical preparation. See the [retrieval manifest](ref/MANIFEST.md) for the journal sources.
