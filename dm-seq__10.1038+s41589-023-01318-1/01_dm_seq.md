# DM-Seq

Defining original: **Zhang et al., Nat. Chem. Biol. (2023)**, DOI [10.1038/s41589-023-01318-1](https://doi.org/10.1038/s41589-023-01318-1). Rebuilt 2026-12-21 from the version of record (`dm-seq.pdf`), the Supplementary Note and Supplementary Table 1 (`MOESM1`), and the ACE-seq Supplementary Protocol 2 for the delegated A3A step.

## What the page draws

🟢 One representative adapter-bearing original strand and its synthetic copy strand: end prep (NEBNext Ultra II), ligation of IDT xGen Y-shaped adapters in which every C is 5-propynyl-C, a fully methylated copy primer (v2) extended by Bst large fragment with dATP, dGTP, dTTP and dmCTP, glucosylation of native 5hmC (βGT, UDP-glucose), Mung Bean Nuclease, carboxymethylation of native unmodified CpG (MBP-M.MpeI-N374K, CxSAM, overnight), Proteinase K, snap-cooling and A3A deamination, qPCR to pick the cycle number, dual-index PCR with KAPA HiFi HotStart Uracil+ and a 75-base single-end NextSeq run of the glioblastoma libraries.

🟢 Copy primer v2 as printed in Supplementary Table 1: `GA/5mC/TGGAGTT/5mC/AGA/5mC/GTGTG/5mC/T/5mC/TT/5mC/GAT/5mC/`. Every C is 5mC, so the body is `GACTGGAGTTCAGACGTGTGCTCTTCGATC`. This is synthetic methylation of the copy, not native methylation. After A3A every 5mC of the copy reads T, so the copy strand has no C left to prime from. It is not physically removed.

🟡 The adapter and indexing primers are standard vendor chemistry (2026-12-20 rule): the supplement names IDT xGen Y-shaped adapters (all C as 5pyC, analogous to IDT 10005974) and NEBNext E7600S dual-index primers but prints no sequence. The page draws the TruSeq-compatible stubby adapter and the NEBNext i5/i7 primers from `lib/illumina.py`, marked inferred, with the index members unassigned.

🟡 The A3A step. The Methods say the 50 µL snap-cooling and A3A reaction was done "as previously described" with ref. 42, Wang et al., Methods Mol. Biol. 2021 (DOI 10.1007/978-1-0716-0876-0_27). That chapter is not open. The same laboratory's ACE-seq Supplementary Protocol 2 (local `ace-seq__10.1038+nbt.4204`) prints the snap-cooling (DMSO, 95 °C, freezing) and the 4 to 50 °C ramp over about 2 h, and the dm-seq Methods state 6 µM MBP-A3A-His under ramping conditions for 2 h. The page uses these and says so. Equality with the chapter text is unverified.

🟢 The Supplementary Note's commercial route (NEB E7125, 20% formamide at 85 °C, 100 µL) is the alternative used for Extended Data Figs. 7 and 8. It is not drawn.

## Published discrepancies (declared on the page and in the central register)

- Copy primer v2 prints `…CTCTTCGATC`; the adapter stem complement in OTR2_TruSeq of the same table, and the TruSeq adapter, is `…CTCTTCCGATC`. The primer is drawn as printed with its 3′ five bases pairing after a one-base bulge.
- Indexing primers: IDT in the Methods, NEBNext E7600S in the Supplementary Note.
- Supplementary Note elutes 10 µL after deamination but the indexing table asks for 19 µL of that DNA (the qPCR also uses 1 µL).

## Open

Index members, whether any index read was acquired for the glioblastoma run, and the text of the ref. 42 chapter.
