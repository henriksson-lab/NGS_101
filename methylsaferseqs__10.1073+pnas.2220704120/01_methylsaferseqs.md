# MethylSaferSeqS

Detection of rare mutations, copy number alterations, and methylation in the same template DNA molecules. PNAS (2023), [doi:10.1073/pnas.2220704120](https://doi.org/10.1073/pnas.2220704120).

The schematic follows the whole-genome route. Both strands of each cfDNA duplex receive a shared 14-base UID, and every original strand is copied with a biotinylated primer. The original strands (native methylation) go to the bisulfite-converted **LM** library. The copies go to the unconverted **LA** library. The 48-amplicon and hemi-nested targeted branches are separate validations and are not drawn.

## Sources read

- 🟢 Published article [PMC10104560](https://pmc.ncbi.nlm.nih.gov/articles/PMC10104560/): Results and Fig. 1 (lines 244–274), Library Preparation and Sequencing and Analysis (lines 398–410).
- 🟢 SI Appendix Table S1 (p. 4). The text layer splits some `/iMe-dC/` marks (as `/iMedC/`) and interleaves the purpose column into wrapped WGS rows. The self-test normalizes the text and matches the whole orders.
- 🟢 Delegated method: SaferSeqS, Cohen et al., Nat Biotechnol 2021 ([PMC8627329](https://pmc.ncbi.nlm.nih.gov/articles/PMC8627329/)). The MethylSaferSeqS Methods (line 400) say libraries were “prepared as previously described (1)”, using methylated adapters with “sequences otherwise … identical”. Read: Methods “Library preparation” (line 125), the Fig. 1a legend and Supplementary Note “Library construction” (pp. 9–10). Supplementary Table 7 supplies the blocking oligo #2, which is absent from Table S1.
- The Accel-NGS 2S kit reagents (End Repair 1/2, Ligation 1/2) are proprietary and named as catalysts. Their molecular effects come from the SaferSeqS Supplementary Note.
- Mandatory scraper run on the bundle. The hits were checked in the original table.

## Oligos (SI Table S1, verbatim)

```
3' adapter: /5Phos/ATAAAA/iMe-dC/GA/iMe-dC/GG/iMe-dC/NNNNNNNNNNNNNNAGAT/iMe-dC/GGAAGAG/iMe-dC/A/iMe-dC/A/iMe-dC/GT/iMe-dC/TGAA/iMe-dC/T/iMe-dC//iMe-dC/AG*T*/iMe-dC//3SpC3/
5' adapter: A/iMe-dC/A/iMe-dC/T/iMe-dC/TTT/iMe-dC//iMe-dC//iMe-dC/TA/iMe-dC/A/iMe-dC/GA/iMe-dC/G/iMe-dC/T/iMe-dC/TT/iMe-dC//iMe-dC/GAT/iMe-dC/T
copy primer: /52-Bio/iSp18/TTTTTTTTTTUGACTGGAGTTCAGACGTGTGCTCTTCCGATCT
LA1: ACACTCTTTCCCTACACGACGCTCTTCCGATCT
LA2: /52-Bio/GACTGGAGTTCAGACGTGTGCTCTTCCGATCT
LM1: ACACTCTTTCCCTACACGACGC
LM2: /52-Bio/GACTGGAGTTCAGACGTGTGC
WGS1: AATGATACGGCGACCACCGAGATCTACACNNNNNNNNACACTCTTTCCCTACACGACGCTCTTCCGAT*C*T
WGS2: CAAGCAGAAGACGGCATACGAGATNNNNNNNNGTGACTGGAGTTCAGACGTGTGCTCTTCCGAT*C*T
```

🟢 SaferSeqS Supplementary Table 7 3′ adapter oligo #2: `GCCGUCGUUUUA/33dT/`. The 3′ adapter is a 13-base constant, the N14 UID, then the TruSeq Read 2 arm (`AGATCGGA` landing site plus distal arm). The 5′ adapter is the full TruSeq Read 1 sequence. The N14 UID is not declared methylated, and the Methods treat all UID C as converted (line 408).

## How the molecule is built

1. 🟢 (SaferSeqS) USER pretreatment, then Accel-NGS 2S End Repair 1 and 2 leave blunt, dephosphorylated ends. SPRI ratios are 2.0×, 1.8×, 1.2× and 1.05× after the four reactions.
2. 🟢 Ligation 1: the 5′-phosphorylated, 3′-C3-blocked methylated oligo #1, paired at its constant end with the dU/3′-ddT oligo #2, ligates to each genomic 3′-OH. Each strand now carries its own UID: a on the top strand, b on the bottom strand.
3. 🟢 Ligation 2 (polymerase, cohesive-end ligase, UDG): the methylated 5′ adapter pairs its last 8 bases with the landing site. It is extended across the UID and constant, copying them with unmodified dNTPs, and is sealed to the genomic 5′ end while UDG removes oligo #2. 🟡 Activation of the dephosphorylated 5′ end within the kit reaction is not described. Each original strand is now 5′ adapter · copied UID of the other end · copied constant · genomic · constant · UID · Read 2 arm.
4. 🟢 Three cycles with the single dual-biotin dU primer (5 µM, KAPA HiFi Uracil+). The primer pairs with the Read 2 arm. The last-cycle copy stays hybridized to its original; first- and second-cycle copies are single-stranded. Copies carry no native methylation.
5. 🟢 Streptavidin T1 capture. Two 75 °C water releases (22.5 µL each, 45 µL combined) put the originals in the supernatant, and the copies stay on the beads.
6. 🟢 LM: EZ DNA Methylation CT conversion (50 °C 3 h), binding-plate cleanup and on-column desulphonation, two 21 µL elutions. 🟡 Unmethylated genomic C, the N14 UIDs and the polymerase-copied UID/constant become U. The 5mC adapter arms stay C, so the LM primers still bind. PCR with LM1/LM2 (KAPA HiFi Uracil+) copies U as T. LM2 pairs with the methylated 3′ end, and LM1 with the copy of the 5′ adapter.
7. 🟢 LA: USER (3 µL in 40 µL, 37 °C 60 min) cuts the copy primer at its dU and releases the copy. LA PCR with LA1/LA2 (KAPA HiFi, K2601). LA1 pairs with the copied 5′ adapter at the 3′ end of the released copy.
8. 🟢 Each library: 8 cycles, 180 µL SPRISelect, 100 ng into a 7-cycle Ultra Q5 WGS PCR with WGS1/WGS2. These add P5, P7 and two 8-N well barcodes. WGS1 anneals across the 33-nt Read 1 adapter, and WGS2 across the 32-nt Read 2 arm.

## Final libraries and read layout

🟡 Both libraries: P5 · i5 well barcode · Read 1 adapter · copied UID (other end) · copied constant · genomic · constant · UID (this end) · Read 2 arm · AC · i7 well barcode · P7 complement. 🟢 NovaSeq 6000, 2 × 100 (line 408), standard TruSeq primers (🟡 inferred). Read 1 gives a UID (14) and the constant complement `GCCGTCGTTTTAT` (13), then the fragment. Read 2 gives the other UID and the same constant. Index-read cycles are not reported, though demultiplexing is.

LA reads are grouped into duplex families for mutations. LM reads are aligned with BSMAP to converted hg19 for methylation. Conversion efficiency is estimated from the 14 UID bases. The UIDs and fragment ends link the two libraries.

## Remaining uncertainty

The well-barcode members and index-read cycles are not reported. The proprietary Accel-NGS 2S reagents are named without composition. The 5′-end activation in ligation 2 follows the SaferSeqS description without a chemical mechanism. No published discrepancy was found in the selected route.
