# Multi-CUT&Tag — research notes

## Sources read

- 🟢 Gopalan et al. 2021, DOI `10.1016/j.molcel.2021.09.019`, PMC full text and STAR Methods.
- 🟢 Published [Table S1](https://ars.els-cdn.com/content/image/1-s2.0-S109727652100753X-mmc1.pdf), extracted text lines 47–105. It lists the complete target-coded A/B oligos, phosphorylated Tn5MErev and custom sequencing primers.

## Reaction order (published STAR Methods, PMC8604773 XML text lines 161–181; bounded pass 2026-10-17)

- 🟢 Adapters A and B are each annealed at 45 µM (10 mM HEPES pH 7.2, 50 mM NaCl, 1 mM EDTA; 95 °C 5 min, 0.1 °C/min
  to 25 °C) and loaded onto 6-His pA–Tn5 with glycerol for 60 min at room temperature.
- 🟢 Loaded pA–Tn5 is coupled to its antibody (~2:1 pA–Tn5:antibody, 4 °C 4 h or overnight), then purified with
  Dynabeads His-Tag pulldown, eluted with 300 mM imidazole and buffer-exchanged on Amicon filters; the Results
  state this removes uncomplexed antibody and free adapters. The graph now draws this separation.
- 🟢 Bulk: 100,000 cells on concanavalin A beads, 2 µg of each complex in Dig-wash + 2 mM EDTA overnight at 4 °C,
  three Dig-med washes, 10 mM MgCl2 at 37 °C for 1 h, stop with EDTA/SDS/proteinase K (55 °C 1 h),
  phenol:chloroform extraction and ethanol precipitation.
- 🟢 Bulk PCR in NEBNext HiFi 2x master mix: 72 °C 5 min gap fill, 98 °C 30 s, 17 cycles of 98 °C 10 s / 63 °C 30 s,
  72 °C 1 min; 1.1x AMPure XP cleanup.
- 🟡 The bulk method names "barcoded i5 and i7 primers" (published STAR Methods, Bulk multi-CUT&Tag); neither the paper nor published Table S1 (mmc1) prints them, and the per-sample index pairs are not reported. Every Table S1 A oligo begins with the Nextera S5 sequence (`{{= nextera.S5 }}`) and every B oligo with S7 (`{{= nextera.S7 }}`), so the model (2026-12-20) draws the bulk PCR with the standard Illumina Nextera S5xx/N7xx index primers (P5–i5–S5 and P7–i7–S7, inferred) and an exact PCR geometry whose 3′ arms land on those adapter ends. A different primer 3′ length on the same Read1/Read2 sequence would not change the final library or read layout.
- 🟢 Single-cell: no concanavalin A, Dig-wash washes with 600 g pelleting, equal volume of 20 mM MgCl2, then 10x
  scATAC GEMs with 72 °C 5 min and a single 98/59/72 °C cycle (vendor recommends more, to avoid
  incorporating uninserted adapters), SILANE/AMPure cleanup, 14-cycle sample-index PCR and double AMPure size
  selection.

## Exact adapter design

🟢 Four A-family and four B-family top oligos are printed in Table S1. Each contains a custom sequencing-primer site, an 8-nt antibody barcode, a conserved connector and the 19-nt Tn5 mosaic end. The common bottom strand is `5′-/5Phos/CTGTCTCTTATACACATCT-3′`; it pairs only to the mosaic end, leaving the barcode-containing part single-stranded in the loaded transposome.

🟢 A-family structure: `TCGTCGGCAGCGTCTCCACGC` + 8-nt antibody barcode + `GCGATCGAGGACGGC` + `AGATGTGTATAAGAGACAG`.

🟢 B-family structure: `GTCTCGTGGGCTCGGCTGTCCCTGTCC` + 8-nt antibody barcode + `CACCGTCTCCGCCTC` + `AGATGTGTATAAGAGACAG`.

🟢 Each antibody is pre-coupled to pA–Tn5 loaded with its matched barcoded adapters. Magnesium activation transfers those adapters to nearby chromatin. A fragment may carry the same antibody code at both ends (homogeneous) or different codes at its ends (mixed, interpreted as co-localization).

## Completion and sequencing

🟢 Bulk libraries receive a 72 °C, 5-minute gap fill. The diagram shows an A/B fragment with opposing 9-nt gaps before this hold and a duplex afterwards. Bulk libraries then receive 17 PCR cycles with indexed i5 and i7 primers. The source run is Read 1 72 cycles, Read 2 72 cycles, Index 1 8 cycles and Index 2 8 cycles. Both genomic reads begin with 8-nt antibody barcode + 15-nt connector + 19-nt mosaic end; the paper trims these first 42 bases before alignment.

🟢 The custom sequencing primers are Read1 `TCGTCGGCAGCGTCTCCACGC`, Read2 `GTCTCGTGGGCTCGGCTGTCCCTGTCC`, Index1 `GGACAGGGACAGCCGAGCCCACGAGAC`, and Index2 `GCGTGGAGACGCTGCCGACGA`.

🟢 For single-cell Multi-CUT&Tag, the target-coded fragments enter the 10x Chromium Single Cell ATAC workflow. The paper uses one GEM amplification cycle and 16 Index 2 cycles. The period [10x Chip E guide CG000168 Rev A](https://raw.githubusercontent.com/Teichlab/scg_lib_structs/master/data/10X-Genomics/CG000168_ChromiumSingleCellATAC_ReagentKits_UserGuide_RevA.pdf) shows the gel-bead oligo's P5–16-base barcode–Read 1N architecture (Appendix A), and the vendor [Cell Ranger ATAC software](https://github.com/10XGenomics/cellranger-atac) distributes its barcode whitelist (`lib/python/barcodes/737K-cratac-v1.txt`). 🔴 The paper does not assign a particular whitelist barcode to a particular cell. The public schematic leaves that variable molecule abstract.

## Single-cell GEM extension and first indexing-primer contact

Published STAR Methods specifies one GEM cycle, post-GEM SILANE/AMPure
cleanup and then 14 cycles using the 10x Single Index Kit. CG000168
Rev A Appendix A pp. 46–47 for Chromium Chip E specifies a 14-base 3′ gel-bead priming arm,
its P5 and 16-base barcode components, and a 15-base 3′ SI-PCR reverse
arm. The first 14 and 15 bases of the study's Table S1 A and B ends
match those two arms. The guide's usual genomic inserts and number of
GEM cycles do not define the study's modified preparation.
[10x CG000168 Rev A](https://raw.githubusercontent.com/Teichlab/scg_lib_structs/master/data/10X-Genomics/CG000168_ChromiumSingleCellATAC_ReagentKits_UserGuide_RevA.pdf)

The diagram follows a conditional P5-bearing A-to-B extension into
the purified GEM mixture and aligns the 15-base reverse-primer arm
on its copied B-end prefix. Its first extension can supply the
complementary P5 site required by the forward primer. This local
contact leaves the experiment's cell barcode and sample index
unassigned, and does not establish a full post-GEM duplex. The read
schedule is 72 cycles each for Read 1 and Read 2, 8 cycles for Index 1
and 16 cycles for the cell-barcode Index 2. No study reads were sampled.

🟢 The published bulk mouse ESC/TSC method quantifies the cleaned library by Qubit before paired-end NextSeq 500 sequencing. The workflow separates assay material from the retained library; the bulk Methods do not give the assay allocation volume. The detailed supplemental protocol separately describes Fragment Analyzer sizing and allows Qubit or KAPA quantification.

The original STAR Methods name the Chromium Chip E workflow. In the period 10x CG000168 Rev A guide, Appendix A identifies a 21-base SI-PCR Primer B and a distinct Single Index Plate N reverse primer. The representative first-copy views use those stock lengths while retaining the study’s single GEM-extension cycle and leaving the exact guide revision and selected indexes open.
