# Perturb-DBiT: polyadenylated capture (PAC) of host RNA and sgRNA

Baysoy, Bao et al., *Large-scale, spatially resolved panoramic CRISPR screening in native
tissue environments using Perturb-DBiT*, Nature Biotechnology (2026),
[doi:10.1038/s41587-026-03127-y](https://doi.org/10.1038/s41587-026-03127-y).

## Sources read

- Published article, Methods (DNA barcode annealing; FFPE deparaffinization; Perturb-DBiT
  PAC workflow; Tissue lysis and extraction of cDNA; Purification of cDNA and template
  switching; Perturb-DBiT PAC PCR amplification, rRNA removal and library preparation) and
  Results paragraph introducing PAC and DC. The DC branch was read as context only.
- Supplementary Table 3 (MOESM4): primers, linkers and the Barcode A/B sets.
- Supplementary Table 6 (MOESM4): cutadapt flanks for the PolyA-enrichment chemistry and the
  100×100 pixel set.
- Supplementary Information (MOESM1), Computational Methods: Read 2 gives UMI and spatial
  barcodes; Read 1 gives cDNA or the sgRNA spacer.
- Cited DBiT-seq (Liu 2020), DBiT-seq STAR Protocols (Su 2021) and Patho-DBiT (Bai 2024) are
  attribution for the barcoding design and FFPE/polyadenylation; the Perturb-DBiT Methods
  and Table S3 are complete for the PAC route, so nothing is inherited from them. The
  repository's DBiT-seq module draws the 2021 design (barcode A carries oligo(dT)) and is not
  imported.

## What is new

🟢 In situ poly(A) polymerase tails every RNA, including sgRNAs, so a single biotinylated
oligo(dT) RT primer captures both. Two splinted ligations add barcode A and then barcode B
to the RT primer's 5′-phosphorylated end. After lysis and streptavidin capture, template
switching and PCR, a 0.7× SPRI cut separates the long host cDNA (pellet) from the short sgRNA
cDNA (supernatant). Each fraction is rRNA-depleted and becomes its own library.

## Oligos (Table S3, verbatim)

- Transcriptome RT Primer `/5Phos/CATCGGCGTACGACTNNNNNNNNNN/iBiodT/TTTTTTTTTTTTTTTVN`
  (the /iBiodT/ is one thymidine carrying biotin; N10 is the UMI)
- Ligation linker 1 `AGTCGTACGCCGATGCGAAACATCGGCCAC`
- Ligation linker 2 `CGAATGCTCTGGCCTCTCAAGCACGTGGAT`
- Barcode A-1 `/5Phos/AGGCCAGAGCATTCGAACGTGATGTGGCCGATGTTTCG` (100 members, 8-base barcode)
- Barcode B-1 `CAAGCGTTGGCTTCTCGCATCTAACGTGATATCCACGTGCTTGAG` (100 members)
- TSO Primer `AAGCAGTGGTATCAACGCAGAGTGAATrGrG+G`
- PCR Primer 1 `CAAGCGTTGGCTTCTCGCATCT`; PCR Primer 2 `AAGCAGTGGTATCAACGCAGAGT`
- N501 `AATGATACGGCGACCACCGAGATCTACACTAGATCGCTCGTCGGCAGCGTCAGATGTGTATAAGAGACAG`
- N501 CRISPR_direct = N501 + `AAGCAGTGGTATCAACGCAGAGT`
- N701 `CAAGCAGAAGACGGCATACGAGATTCGCCTTAGTCTCGTGGGCTCGGAGATGTGTATAAGAGACAGCAAGCGTTGGCTTCTCGCATCT`
- N701 CRISPR ends in PCR Primer 3 (DC sgRNA branch, not used here)

## How they interlock (computed in `tools/chem.py`)

🟢 Linker 1 is revcomp(RT handle) + revcomp(barcode A 3′ arm): it holds the barcode A 3′-OH
against the RT primer 5′-phosphate. Linker 2 is revcomp(barcode A 5′ arm) + revcomp(barcode B
3′ arm): it holds the barcode B 3′-OH against the phosphorylated barcode A 5′ end. The
barcoded cDNA strand therefore reads 5′-PCR Primer 1–B–B arm–A arm–A–A arm–RT handle–UMI–
dT–VN–cDNA–CCC–TSO complement-3′.

🟡 The Methods name a "P5 Primer" and a "P7 Primer" for the seven-cycle final PCR. Only N501
CRISPR_direct (3′ end = PCR Primer 2) and N701 (3′ end = PCR Primer 1) pair with the PAC cDNA
ends; plain N501 ends in the Nextera mosaic end, which this cDNA lacks. The page draws that
pair as inferred. The Nextera read and index primers are standard Illumina chemistry
(inferred).

## Steps (PAC)

1. Permeabilize (1% Triton X-100, 20 min), then poly(A) polymerase with ATP, 37 °C 25 min.
2. RT in situ with the Transcriptome RT Primer (30 min RT, 90 min 42 °C).
3. Barcode A channels (50 or 100), then perpendicular barcode B channels; each barcode is
   preannealed 1:1 with its linker; T4 DNA ligase, 37 °C 35 min.
4. Proteinase K lysis (110 µl); 100 µl captured on Dynabeads MyOne Streptavidin C1.
5. On-bead template switching with the TSO (200 µl, Maxima H Minus).
6. PCR with PCR Primers 1 and 2, 13 cycles (four tubes).
7. 0.7× SPRI: pellet = host cDNA (eluted 20 µl); supernatant → 1.2× SPRI = sgRNA cDNA.
8. TapeStation; 20 ng of each through two SEQuoia ribodepletion rounds.
9. Seven-cycle P5/P7 PCR; host library 0.7× SPRI, sgRNA library 0.6× then 1.2× SPRI;
   TapeStation; NovaSeq 6000 PE150.

## Read layout

🟢 Read 2 (Table S6 PolyA flanks; SI): PCR Primer 1 (22) → barcode B (8) → linker arms (30)
→ barcode A (8) → A arm and RT handle (30) → UMI (10) → oligo(dT). Read 1: TSO and GGG, then
the RNA 5′ end; for sgRNAs, the spacer up to the scaffold start `GTTTTAGAGCTAGAAATAGC`.

## Published discrepancy

🔴 Table S6 "100×100 pixel" trims barcode B with `-O 13 -g CAAGCGTTGGCTTCTCGCATCTN(10)` and
the UMI with `-g CAAGCGTTGGCTTCTCGCATCT`, implying 10 random bases right after PCR Primer 1.
Table S3 prints 100 B oligos without random bases, and the PolyA-enrichment parameters place
the UMI after the RT handle. The page follows Table S3; the 100×100 experiments may have used
an unprinted B set. Declared as a `SourceDiscrepancy` on the barcode B ligation.

## Open questions

- Per-sample i5/i7 values and whether index reads were acquired.
- The exact sgRNA scaffold variant differs between the screen vectors; only the first 20
  scaffold bases (Table S6) are drawn.
- The SEQuoia ribodepletion mechanism is not modelled; the retained library keeps its ends.
- NTC.SP.1 (GSM9514745, SRR37205380, stored 150/150) is a Perturb-DBiT archive sample, but
  its PAC/DC branch is not recorded in the SRA metadata, so it is not used as the page example.
