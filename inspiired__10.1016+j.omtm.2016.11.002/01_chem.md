# INSPIIRED: integration-site library preparation

Sherman et al. (2017 issue; online 2016), **INSPIIRED: A Pipeline for Quantitative Analysis of Sites of New DNA Integration in Cellular Genomes**. DOI [10.1016/j.omtm.2016.11.002](https://doi.org/10.1016/j.omtm.2016.11.002). This is the biochemical-preparation paper, not the companion .003 analysis paper.

## Sources read (2026-12-21 rebuild)

🟢 Published PMC5363316 Materials and Methods (recovery of integration sites, Illumina sequencing, quality control); published supplement `mmc1` Protocol steps 1–10 and Tables S1–S13; workbook `mmc2` row iSL-1. The combined `mmc3.pdf` is a duplicate presentation of the same article. [Retrieval](ref/MANIFEST.md). The scraper found 164 candidates in earlier rounds; Tables S9–S12 and the workbook row were read directly here.

## What the model draws

One worked set printed in the paper, not an assigned specimen: linker **iSL-1** (workbook), the **HIV-vector** primers MKL-3 and PCR2-HIV-XXXX (Table S11), the HIV blocking oligo (Table S9) and the sequencing primers of Table S12.

- 🟢 Linker: positive oligo = 40-base unique region (iSL-1) + N12 + `CTCCGCTTAAGGGACT` with a 3′ dT; Linker Blunt = `5′Phos-GTCCCTTAAGCGGAG-3′AmMO`. The 15-base core pairs, leaving the dT overhang and a 52-base 5′ flap.
- 🟢 PCR1 linker primer = the first 21 bases of the unique region; PCR2 linker primer = P5 + `CAGGACTGACGCTATGGTAATTGT` + linker bases 20–40 (workbook). The two primers overlap by two bases, so PCR2 is nested at the linker.
- 🟢 PCR1 LTR primer MKL-3 `CTTAAGCCTCAATAAAGCTTGCCTTGAG`; PCR2 LTR primer = P7 + 12-base replicate Golay barcode + `AGTCAGTCAGCC` + `AGACCCTTTTAGTCAGTGTGGAAAATC`. The R2 sequencing primer is `AGTCAGTCAGCC` + the first 20 bases of that LTR site; the index-read primer is its reverse complement (Table S12).
- 🟡 The PCR2 LTR site lies between the junction and the PCR1 site because PCR2 is nested; the paper does not print the LTR, the junction bases or the spacing, so they are placeholders.
- 🟡 The 12-base random region is printed as N12. The paper does not call it a UMI; the model gives it no identifier meaning. Quantification uses sonication breakpoints, not a physical UMI.

## Route

1. Anneal the two linker oligos (equal volumes of 40 µM stocks, 95 °C then slow cooling).
2. Sonicate genomic DNA (Covaris M220, 800–900 bp) and purify with 0.7× AMPure.
3. NEBNext Ultra End Repair/dA-Tailing (5′ phosphate, 3′ dA; standard vendor chemistry, drawn as inferred).
4. Ligate the linker overnight with the NEBNext Ultra ligation module, then 0.7× AMPure.
5. Four PCR1 replicates (Advantage 2, 5 linear + 20 exponential cycles at 80 °C annealing, HIV 70/67 °C alternative) with the blocking oligo; about 5 µL is run on a gel.
6. PCR2 from 2 µL PCR1 product (5 + 15 cycles) adds P5, the R1 arm, P7, the R2 arm and a replicate Golay barcode; again about 5 µL on a gel.
7. Pool 10 µL of each replicate, 0.7× AMPure, PicoGreen, equal-mass sample pooling, D1000 ScreenTape and KAPA qPCR, MiSeq v2.

The graph models one replicate and "the remaining replicates" (distinct barcodes), the analytical aliquots as terminals, and the unused PCR1/PCR2 remainder as unresolved material. Optional DNA extraction, optional re-purification and the no-DNA and uninfected-293T controls are recorded as excluded source items.

🟢 **Blocker.** Table S9 HIV blocker, 5′→3′: `(bC)A(bG)(bG)GACTTGAAA(bG)(bC)GAAA(bG)(bG)(bG)AAA(bC)C-3′AmMO`. Nine positions are bridged nucleic acids ((bC) = iBNA-meC, (bG) = iBNA-G) and the 3′ amine blocks extension. The strand keeps these positions; PCR copies do not inherit the chemistry. Whole-string transcription was read from the rendered original (p. 6); the guard cannot parse (bN) notation, so the four blocker inputs carry a narrow exemption. The two PCR2-HIV-XXXX inputs are exempt because the source writes the barcode as `XXXXXXXXXXXX`; the whole printed string is checked in the self-test.

## Readout

🟢 MiSeq with 300-cycle V2 kits: read 1 = 179, index 1 = 12, read 2 = 143 cycles. Read 1 (R1-Linker) reads 21 linker bases, the 12-base random region and the 16-base core, then about 130 host bases from the sonication breakpoint. Read 2 (R2-HIV-LTR) reads 7 LTR bases, the LTR bit and host DNA across the junction. The index read gives the replicate Golay barcode. Reads sharing a junction and a breakpoint collapse; distinct breakpoints feed the SonicAbundance estimate. Table S13 links the clinical PBMC library to SRR3882948; no reads were sampled.

## Published discrepancies (also in the central register)

- **PCR1 volume.** Step 6 elutes the ligation in 15 µL; step 7 and Table S5 use 15 µL of ligated DNA in each of four reactions (60 µL). The model divides the eluate without volumes.
- **Cycle count.** 179 + 12 + 143 = 334 cycles on a "300-cycle" V2 kit. Both statements are retained.

Table S11 shows `XXXXXXXXXXXXXXXXXXXXXXXXX` (25 X) for the linker primer placeholders while the workbook primers are 21 bases for the PCR1 and PCR2 linker parts; the workbook is used and no conflict is asserted because Table S11 is a generic placeholder.

## Open

The HIV LTR sequence, the junction, the spacing of the vector primer sites, the MLV, sinMLV and EIAV primer sets and the other workbook linkers are not drawn. Reference 56 (the GW-4 primer origin) is not needed: the primer is printed in Table S11.
