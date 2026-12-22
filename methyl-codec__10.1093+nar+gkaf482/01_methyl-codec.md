# Methyl-CODEC

Methyl-CODEC enables simultaneous methylation and duplex sequencing. Nucleic Acids Research (2025), [doi:10.1093/nar/gkaf482](https://doi.org/10.1093/nar/gkaf482).

The schematic follows the NA12878 library copied with 5-hydroxymethyl-dCTP from sheared genomic DNA to the paired NovaSeq S4 readout. Each read pair reports both strands of one original duplex: one mate reads a conversion-protected copy and the other the enzymatically converted original strand.

## Sources read

- 🟢 Published article, [PMC12135180](https://pmc.ncbi.nlm.nih.gov/articles/PMC12135180/): Methods (JATS lines 75–99), deduplication (line 111), Results on the strand-displacement adaptation (line 141) and Figure 1 caption (line 145).
- 🟢 Published Supplementary Information: Supplementary Methods (p. 1), Supplementary Figure S1A–C (p. 2) and Supplementary Table S1 (p. 9). The table has no text layer; it was rendered at 400 dpi and transcribed with its modification marks. Supplementary Table S2 (same page) gives read-pair and product-class counts.
- 🟢 NEB E7645/E7103 manual v7.0_9/22, sections 1–2. The Methods name this kit for end preparation and ligation. Step 2.5 adds USER to open the uracil loop of the NEBNext adaptor.
- 🟢 The CODEC paper ([doi:10.1038/s41588-023-01376-0](https://doi.org/10.1038/s41588-023-01376-0)), Methods “CODEC” and Fig. 1b. Methyl-CODEC adapts its quadruplex and strand-displacing extension (main line 141). Its Supplementary Table 5 prints the same base sequences for the -1 quartet without the methylation marks. Methyl-CODEC prints its own table, so nothing is imported from the CODEC model.
- 🟡 Roche KR0408 v8.17 (KK2623) identifies the primer mix as targeting P5 and P7 without printing the oligos. NEB M0515 instructions describe Q5U as an enzyme with a separate buffer.
- The superseded 2024 bioRxiv preprint was not used (published version first).
- Mandatory scraper run on the source bundle. The image-only Table S1 gives no hits, so the rendered table was read.

## Quadruplex adapter (Table S1, index set 1)

🟢 Verbatim orders, as printed (`/mC/` 5-methyl-dC, `*` phosphorothioate, D = A, G or T):

- adap5-1 `AATGATA/mC/GG/mC/GA/mC//mC/A/mC//mC/GAGAT/mC/TA/mC/A/mC/CTTGAACGGACTGTCCAC*T`
- adap7-1 `/5Me-dC/AAG/mC/AGAAGA/mC/GG/mC/ATA/mC/GAGATCACCGAGCGTTAGACTAC*T`
- brid5-1 `/5Phos/GTGGA/mC/AGT/mC//mC/GTT/mC/AAGDDDAGAT/mC/GGAAGAG/mC/GT/mC/GTGTAGGGAAAGAGTGTTTACATAGTTATCCGCTAGACTCTGACGTGTTGATCCTCGAAGC`
- brid7-1 `/5Phos/GTAGT/mC/TAA/mC/G/mC/T/mC/GGTGDDDAGAT/mC/GGAAGAG/mC/A/mC/A/mC/GT/mC/TGAA/mC/T/mC//mC/AGT/mC/A/mC/CAATCTATAAGTTGCTTCGAGGATCAACACGTCAGAGTCTAGC`

The table uses colours to mark the parts of the adapter. In plain bases, adap5 is P5 followed by an 18-nt inline index and a 3′ T, and adap7 is P7 followed by its index and a 3′ T. Each brid 5′ end is the reverse complement of its adap inline index (checked at import), followed by a DDD UMI, the TruSeq Read 1 (brid5) or Read 2 (brid7) site complement, an unmodified spacer and a 30-nt bridge core. The two cores are mutual reverse complements. Three printed duplexes therefore hold the quadruplex together: adap5/brid5 index, adap7/brid7 index and brid5/brid7 core.

🟢 Methylation pattern: every C in the P5/P7 arms, the brid index complements and the read sites is 5mC. The adap inline indexes, spacers and cores carry unmodified C. UMIs contain no C (main line 111).

## How the molecule is built

1. 🟢 Covaris shear to 150 bp mean, AMPure cleanup. E7645 end preparation, then 1.8× AMPure.
2. 🟢 Ligation with 2.5 µL 500 nM quadruplex, 5′-deadenylase and 1 h at 20 °C. 🟡 Each adap 3′ T pairs with a genomic 3′ dA and is sealed to the 5′-phosphorylated genomic end. Each 5′-phosphorylated brid end abuts a genomic 3′ dA and is sealed to it. The result is a top chain (adap5 · top strand · brid7) and a bottom chain (adap7 · bottom strand · brid5) whose bridge cores pair, closing a loop (Figure S1A; CODEC main text “after adapter ligation seals both ends”).
3. 🟡 USER (1.5 µL, 37 °C 30 min) follows the 0.9× cleanup. Table S1 prints no deoxyuridine, so the drawn adapter has no designed USER site. In the E7645 manual, USER opens the uracil loop of the NEBNext hairpin adaptor. The model treats it as that kit step, retained here without changing the drawn molecule.
4. 🟡 Phi29 with dATP/dTTP/dGTP/5-hydroxymethyl-dCTP extends both bridge 3′ ends across the opposite chain. Each chain becomes one original strand, the bridge and a protected copy of the other original strand. The two extended chains are exact complements, and the self-test checks this.
5. 🟢 TET2/BGT oxidation and glucosylation protect 5mC and the copied 5hmC. After a stop step and 0.75× cleanup, formamide and heat separate the two chains, and APOBEC deaminates unprotected C. 🟡 Representative unmodified C in each original strand become U. So do the unmodified C of the adap inline index, spacer and core on the original side. Copies and 5mC arms keep C.
6. 🟡 PCR with Q5U and the KK2623 P5/P7 primer mix, 8–10 cycles. The inferred standard P7 primer (`CAAGCAGAAGACGGCATACGA`) pairs with the protected rcP7 copy at the 3′ end of product 1. The P5 primer (`AATGATACGGCGACCACCGA`) pairs with the rcP5 end of product 2. U is copied as T. Two consecutive 0.65× AMPure cleanups give 20 µL.

## Final library and read layout

🟡 Product 1 (P5 left): P5 · adap5 index (converted) · T · converted original top · A · brid7 index complement · UMI7 · Read 2 site complement · converted spacer7/core7 · copied spacer5 · Read 1 site · UMI5 copy · index 5 · T · protected copy of the bottom strand · A · index 7 complement · P7 complement.

TruSeq Read 1 and Read 2 primers bind inside the bridge and read outward (CODEC design). 🟢 NA12878: NovaSeq S4, 2 × 169, no index cycles (main line 99). Read 1 gives the UMI (3), inline index 5 (18), T and then the insert. Read 2 gives the UMI, inline index 7, T and then the insert. In product 1, Read 1 is protected and Read 2 converted; product 2 swaps them (Figure S1C). Methylation calls compare the aligned mates (Q30, terminal 12 bases ignored).

🟡 An earlier bounded read check of the separate NA12878 5mC library (SRR32914307) found `CTTGAACGGACTGTCCACT` at Read 1 cycles 4–22 and `CACCGAGCGTTAGACTACT` at Read 2 cycles 4–22. Both match index set 1 followed by the adapter T. The selected hydroxy-dCTP record SRR32914310 reports no stored bases, so its index set is unassigned. Set 1 is drawn as the representative.

## Published discrepancies (shown on the page)

- Main Methods: 20 µL converted library into PCR. Supplementary Methods: 16 µL final eluate after APOBEC cleanup.
- Main Methods: 25 µL “Q5U Hot Start High-Fidelity DNA Polymerase (M0515)”. NEB lists M0515 as an enzyme used with a separate buffer. The volume fits a master-mix format.
- Supplementary oxidation recipe prints “1 DTT” without a unit.

## Remaining uncertainty

The sample-to-index-set assignment, the Q5U formulation and the DTT amount are not reported. The KK2623 and sequencing-primer sequences are standard Illumina chemistry and are drawn as inferred. Byproduct classes (Supplementary Table S2) are recorded as unresolved outputs. The methyl-, carboxyl- and propargylamino-dCTP arms and the HCT116 libraries (NovaSeq X, 2 × 161, 8 index cycles) are separate preparations.
