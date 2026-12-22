# ProtSeq: barcode-cycle sequencing on a flow cell

Defining original: **ProtSeq: toward high-throughput, single-molecule protein sequencing via amino acid conversion into DNA barcodes**, iScience 25:103586 (2022), DOI [10.1016/j.isci.2021.103586](https://doi.org/10.1016/j.isci.2021.103586). Rebuilt 2026-12-21 from PMC8717419 (published iScience original, not an author manuscript) and Supplementary Tables S1 to S4.

## Scope

🟢 The page draws the **demonstrated DNA-DNA barcode-cycle sequencing** chain, not protein sequencing. Peptide-nanobody capture, thrombin capture and Target-Switch SELEX are separate demonstrations and are not drawn. Reads report observed binding events and can skip cycles.

## The on-chip chain

🟢 Forward and reverse cololinkers (Table S2, 100 nt each; FC 16-nt foundation arm, 20-nt P7 complement, 44 T, 20-nt RC arm; RC 20-nt target arm, 20-nt P7 complement, 40 T, 20-nt FC arm) hybridize a 5′-phosphorylated foundation and a 5′-phosphorylated target in solution (staged 95 to 25 °C). The unit docks on two neighbouring flow-cell P7 oligos through the P7 arms, and T4 ligase joins the foundation and the target to the 3′ ends of the P7 oligos. Formamide removes the cololinkers.

🟢 Foundations are 31 nt: 16-nt base, 8-nt barcode, 7-nt consensus `GATAACG`. Fd7 is drawn as an example. Which foundation and binder pairs were in the measured six-cycle run (Tables S6, S7) was not read.

🟢 Each cycle: a barcoded binder hybridized to the universal bridge (24-nt restriction-spacer complement with one G:G mismatch next to the EcoRI site, twelve 5-nitroindole residues, 9-nt ligation-spacer complement, 7-nt overhang that pairs the foundation consensus) binds the target by its arm, is ligated to the foundation chain, and is cut with EcoRI in the presence of the fully complementary restriction bridge `CTGCGCCTATACGAATTCGTTATC`. EcoRI cuts G^AATTC inside the binder spacer, so the chain keeps the 8-nt barcode and the 7-nt consensus `GATAACG`, which the next cycle's bridge binds. Binder 10 (Table S4) and DNA Target 10 are the drawn example.

🟢 After six cycles, the universal NGS adapter (`/5Phos/AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATT`) is ligated to the chain 3′ end through the 9/5 bridge `TTCCGATCTCGTTA` (9 bases pair the adapter, 5 pair the chain `TAACG`). The adapter carries the Read 1 site complement and the P5 complement, so the chain runs from the P7 oligo to the P5 complement.

🟡 INFERRED: the standard Illumina Read 1 primer is drawn on the Read 1 site complement of the adapter. The Methods describe a modified MiSeq v2 run of 45 to 600 cycles depending on the experiment and name no primer. The setting of the six-cycle run is not stated and is left unassigned.

## Published discrepancies (declared on the page and in the central register)

- Table S4 DNA Binders 10 to 13 print the 8-base barcode directly after the 5′ phosphate, while the Results describe a 9-nt ligation spacer at the 5′ end of every binder and the thrombin binder prints `GCCGTGTCC` there. On the printed bridge the binder 5′ end would sit 13 bases from the foundation 3′ end. The page draws only the contacts that pair in the printed sequences and shows the bridge window unpaired.
- The NGS ligation bridge is 16 nt (7 + 9) in the Results and 14 nt (9/5, `TTCCGATCTCGTTA`) in the Methods. The 14-base bridge is drawn.
- Table S2 prints identical sequences for Fd21 and Fd22.

## Open

Per-cycle binder barcodes and the foundation, target and binder assignments of the six-cycle run (Tables S5 to S8), the six-cycle run's cycle count, and the Mendeley base-call files (not downloaded; no read analysis).
