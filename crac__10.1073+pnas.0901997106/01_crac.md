# CRAC

Granneman et al.(2009), *Identification of protein binding sites on U3 snoRNA and pre-rRNA by UV cross-linking and high-throughput analysis of cDNAs*. DOI https://doi.org/10.1073/pnas.0901997106 .

## Sources read

🟢 Published PMC2688437 HTML original: identity/abstract1105, rationale1123, Fig1caption1131, detailed library discussion1143–1149, Solexa branch1171–1179 and Methods1204–1212.

🟢 Published PNAS Supporting Information (`user_crac_0901997106si.pdf`, user browser download 2026-12-22, MANIFEST "moredocs6"; the same file is also in the CLASH source directory). Read in full: SI Text (strains, oligonucleotides, extract preparation and affinity purification, cloning of cross-linked RNA fragments, Sequencing, Sequence Analysis, Northern, Western, primer extension, GST-TEV purification), Tables S1–S5. Table S5 was also checked in the rendered PDF page, because the DNA/RNA boundary of the Solexa 5′ linker is given only by italics. `tools/scrape_primers.py` was run on the directory; the Table S5 hits were verified in the original.

## Table S5 oligonucleotides (verbatim)

The SI uses two linker sets. miRCat-33 and RL5 with DP5/miRCat-33 Rev belong to the Sanger cloning route. The Solexa route uses the Solexa linkers and primers ("cross-linked RNAs were ligated to the Solexa linkers and amplified by RT/PCR using oligonucleotides listed in Table S5").

| Name | Sequence (Table S5) | Route |
|---|---|---|
| miRCat-33 3′ linker | 5′-rAppTGGAATTCTCGGGTGCCAAGG/ddC/-3′ | Sanger (ref. Pak and Fire 2007) |
| RL5 | 5′-AGGGAGGACGAUGCGG-3′ (RNA) | Sanger (ref. Ule 2003) |
| Solexa 3′ linker | 5′-rAppTCGTATGCCGTCTTCTGCTTGT/ddC/-3′ | Solexa |
| Solexa 5′ linker | 5′-/InvddT/GTT*CAGAGUUCUACAGUCCGACGAUC*-3′ (italic = RNA) | Solexa |
| miRCat-33 RT | 5′-CCTTGGCACCCGAGAATT-3′ | Sanger |
| Solexa RT | 5′-CAAGCAGAAGACGGCATAC-3′ | Solexa |
| DP5 | 5′-AGGGAGGACGATGCGG-3′ | Sanger |
| miRCat-33 Rev | 5′-GCCTTGGCACCCGAGAATTCC-3′ | Sanger |
| Solexa PCR Forw | 5′-AATGATACTGCGACCACCGACAGGTTCAGAGTTCTACAGTCCGA-3′ | Solexa |
| Solexa PCR Rev | 5′-CAAGCAGAAGACGGCATACGA-3′ | Solexa |

How they interlock (computed in `tools/crac.py`, which raises if any of these fail): the Solexa RT primer is the reverse complement of Solexa 3′ linker bases 3–21; Solexa PCR Rev is the reverse complement of linker bases 1–21; the 3′ 21 bases of Solexa PCR Forw equal the first 21 bases of the 5′ linker read as DNA. The Solexa 5′ linker sequence equals the Illumina small RNA 5′ adapter (`illumina.TRUSEQ_SMALL_RNA_RA5`) but is a DNA–RNA hybrid with a 5′ inverted ddT. The Solexa 3′ linker is not the Illumina v1 small RNA 3′ adapter. It shares that adapter's P7-complement body, without the leading ATC and with one extra 3′ T.

🟡 Read 1 primer: the SI says only that Solexa sequencing (single-end 50-bp reads) followed the manufacturer's procedure. The Illumina Small RNA Sequencing Primer (CGACAGGTTCAGAGTTCTACAGTCCGACGATC) is the vendor primer for this library end. It lands on the Forw tail plus the copied 5′ linker and ends at the insert. It is drawn as inferred standard vendor chemistry (2026-12-20 user rule).

## Published discrepancy

Table S5 Solexa PCR Forw begins AATGATAC**T**GCGACCACCGA. Illumina P5 and the Illumina small RNA PCR primer 1 begin AATGATAC**G**GCGACCACCGA. The rest of the 44-mer equals the Illumina small RNA PCR primer. The model uses the printed sequence. It is unknown whether the ordered primer carried T or whether this is a typing error; it does not affect the read primer site. Declared as a `SourceDiscrepancy` on the page and in `catalogue/published_discrepancies.md`.

## Step by step (SI Text, Solexa route)

1. Cells in PBS UV-irradiated at 1.6 J/cm² (Stratalinker 1800), lysed with zirconia beads, clarified extract bound to IgG Sepharose, washed, eluted with GST-TEV (2 h, 18 °C). A 2% TEV eluate is separately used for Northern analysis (Fig. 2B).
2. TEV eluate partially digested with RNase-IT (RNase A/T1), 5–20 min at 37 °C; guanidine-HCl to 6 M, NaCl 300 mM, imidazole 10 mM; overnight on nickel agarose.
3. Washes: wash buffer I ×2, 1× PNK buffer ×3. TSAP alkaline phosphatase (8 U, with RNasin) 30 min at 37 °C removes the 2′/3′ phosphates.
4. 3′ linker ligation on beads: 80 pmol Solexa 3′ linker, 40 U T4 RNA ligase, no ATP, 6 h at 25 °C. The preadenylated linker joins the RNA 3′ OH; its ddC blocks the 3′ end.
5. PNK with [γ-32P]ATP (40 min, 37 °C), then 1 mM cold ATP (20 min), phosphorylates the RNA 5′ end.
6. 5′ linker ligation on beads: 100 pmol Solexa 5′ linker, 40 U T4 RNA ligase, 1 mM ATP, overnight at 16 °C. The linker's 3′ OH joins the RNA 5′ phosphate; the inverted ddT blocks concatemers.
7. Elution in 150 mM imidazole, TCA precipitation, 4–12% Bis-Tris NuPAGE, nitrocellulose transfer, autoradiography. The band of the tagged protein and about 0.5 cm above it are excised.
8. Proteinase K (100 µg) in wash buffer II with 1% SDS, 5 mM EDTA; phenol–chloroform extraction, ethanol precipitation.
9. SuperScript III reverse transcription from the Solexa RT primer (manufacturer's procedure). For PCR, the first strand must reach the 5′ linker.
10. PCR: 1 µl cDNA, 50 µl, LA Taq 2.5 U, 0.2 µM Solexa PCR Forw and Rev, 0.25 mM dNTPs; 95 °C 2 min; 20–30 cycles of 98 °C 20 s, 52 °C 20 s, 68 °C 20 s; 72 °C 5 min.
11. 3% MetaPhor agarose; the SI excises inserts of about 10–50 bp, and the main text says products >60 bp were gel-purified. 4–6 pmol PCR product per sample was sequenced (Table S1 legend).

## Final library and read layout

5′-AATGATACTGCGACCACCGACAG · GTTCAGAGTTCTACAGTCCGACGATC (5′ linker copy) · insert · TCGTATGCCGTCTTCTGCTTG-3′ (3′ linker bases 1–21). The read is single-end, 50 bases, and starts at the RNA fragment's 5′ end. The 3′ linker was trimmed before Novoalign mapping. Mapped inserts averaged 22–34 nt (Table S1).

## Linked sources and disposition

- Pak and Fire 2007 (miRCat-33) and Ule et al. 2003 (RL5, DP5): Table S5 cites them only for the Sanger-route oligos. They are not relevant to the Solexa route shown here.
- Rigaut et al. 1999 and Brachmann et al. 1998: tagging and strains, not library chemistry.
- SuperScript III and Illumina Solexa manufacturer's procedures: standard vendor chemistry, no exact revision required (2026-12-20 rule).

No missing-information claim is made. No public reads were sampled.

## History

Earlier capped passes could not obtain the SI. From two Edinburgh theses, they drew miRCat-33/RT and Wlotzka-thesis primers as historical candidates for the Solexa route. Table S5 shows that miRCat-33 belongs to the Sanger route. Those candidates were replaced on 2026-12-22 by the Table S5 Solexa oligos. The DNA/RNA boundary of the 5′ linker was corrected from GTTCA|GAG… to GTT|CAG… by the original italics. Wlotzka's 5′ Solexa PCR primer is identical to Table S5 Solexa PCR Forw, including the T at position 9.

CLASH's defining Methods explicitly cites this CRAC source for purification/library strategy, supporting a scoped CRAC→CLASH edge.
