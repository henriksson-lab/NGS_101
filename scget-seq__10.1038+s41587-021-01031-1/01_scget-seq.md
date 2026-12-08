# scGET-seq — source notes

Defining paper: Tedesco et al., *Nature Biotechnology* (2022), [doi:10.1038/s41587-021-01031-1](https://doi.org/10.1038/s41587-021-01031-1).

- 🟢 The defining Methods and Supplementary Table 10 were read. The paper explicitly uses the 10x Chromium Single Cell ATAC v1 chemistry with guide CG000168 Rev C, replacing its transposition mix with sequential Tn5 then TnH. [Published article at the University of Trieste](https://arts.units.it/bitstream/11368/3007419/2/s41587-021-01031-1.pdf#page=11)
- 🟢 Ordinary Tn5 and HP1α-fused Tn5 (TnH) carry distinct 8-nt adaptor barcodes, separating accessible and H3K9me3-associated insertions.
- 🟢 Tagged nuclei are processed with the 10x Chromium single-cell ATAC workflow, adding cell identity in droplets.
- 🟢 Supplementary Table 10 prints Tn5ME-A.1 as `TCGTCGGCAGCGTC-TCCGATCT-CGTACTAG-AGATGTGTATAAGAGACAG` and TnHME-A.4 as `TCGTCGGCAGCGTC-TCCGATCT-TAAGGCGA-AGATGTGTATAAGAGACAG`. The page separates S5, connector, modality barcode and mosaic end explicitly.
- 🟢 Supplementary Code MOESM11, Step 1 and Step 4, uses eight inline barcodes for demultiplexing: TnH `TAAGGCGA`, `GCTACGCT`, `AGGCTCCG`, `CTGCGCAT`; ordinary Tn5 `CGTACTAG`, `TCCTGAGC`, `TCATGAGC`, `CCTGAGAT`. These agree with Supplementary Table 10 and verify the computational modality assignment. The code's `S:AGATATATATAAGGAGACAG` filter is a read pattern, not evidence for a supplied primer.
- 🟢 The adapters are shown loaded with the common 5′-phosphorylated mosaic-end reverse oligo, leaving their S5–connector–barcode arms single stranded, then transferred onto their respective genomic targets.
- 🟡 The final panel uses TnHME-A.4 as one representative of the printed barcode families. Tn5ME-A.1 is shown in parallel through transfer; its downstream Chromium processing has the same geometry.
- 🟢 The study added custom Read 1 `TCGTCGGCAGCGTCTCCGATCT` to the Illumina mix for paired 50-base sequencing. Its landing is computed across S5 and the connector, immediately before the inline modality barcode. [Published article, Methods](https://arts.units.it/bitstream/11368/3007419/2/s41587-021-01031-1.pdf#page=11)
- 🟢 The v1 guide supplies gel-bead oligo PN-2000132, partial-P5 SI-PCR Primer B and the i7 index-primer family. Both PCR landing sites are computed. The dedicated cell-barcode sequencing primer and experiment-specific index-member assignments remain open. [10x CG000168 Rev C, appendix p. 49](https://assets.ctfassets.net/an68im79xiti/15MiuzzCSwVZV6mTIYdMqi/ea4532b1685cca6cf6c31b1055f98223/CG000168_ChromiumSingleCell_ATAC_ReagentKits_UserGuide_RevC.pdf#page=49)

## Bounded primary-source check (2026-10-16)

Inspected: Original Supplementary Table10 XLSX text7–17 (representative adapter rows).

Both representative top adapters match the original table. Candidate tagmentation products now unresolved molecular products; withdrawn unverified proprietary/nondisclosure claims for 10x oligos.

Deferred: Defining full article methods; vendor gel-bead/SI-PCR originals and full sequencing configuration; ME reverse-strand assignment. This is a capped check, not a full source audit or confirmation of missing information.

## Chromium v1 index PCR follow-up

The original study uses the v1 workflow downstream of its custom tagmentation. The gel-bead oligo contains P5, a 16-base cell barcode and the S5 landing region. Its linear extension produces the cell-barcoded first strand. The indexed P7 primer anneals on that strand through partial Read 2N, introducing the eight-base i7 index and P7 during copying. SI-PCR Primer B then binds the new P5 complement. The diagram distinguishes the single-stranded input from the PCR binding view and depicts both checked sites. [10x CG000168 Rev C, step 4.1 and Appendix](https://assets.ctfassets.net/an68im79xiti/15MiuzzCSwVZV6mTIYdMqi/ea4532b1685cca6cf6c31b1055f98223/CG000168_ChromiumSingleCell_ATAC_ReagentKits_UserGuide_RevC.pdf#page=49)

## Later Index 2 primer and original run scope

Cittaro et al. (2023), [STAR Protocols 102176](https://doi.org/10.1016/j.xpro.2023.102176),
Key Resources and Step 21, print a dedicated Index 2 primer for their
follow-up sequencing procedure. Its reported `5′-AGATCGGAGACGCTGCCAGCA-3′`
sequence has no exact landing on the representative original-study library
when checked with `seqprimers.locate`. The follow-up's TnHME-A.4 entry also
differs in the S5 segment from the exact published Tedesco Supplementary
Table 10 entry. The 2022 view retains Table 10 for that strand and leaves the
original index primer and run mask unassigned. The follow-up is evidence of a
later custom Index 2 practice, with transfer to the earlier run unresolved.
