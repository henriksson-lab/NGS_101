# 10x Fixed RNA Profiling (Flex) — research notes

## 1. What it is

This CG000674 variant measures fixed-cell RNA and antibody-tagged proteins in separate libraries. Gene-specific probe halves hybridize on RNA, then are ligated inside GEMs. An antibody-bound oligo is captured in the same GEM; both reporters receive GEM barcode and UMI by gel-bead primer extension.

## 2. Sources read

- 🟢 10x Genomics, *Chromium Fixed RNA Profiling Reagent Kits for Singleplexed Samples with Feature Barcode technology for Protein using Barcode Oligo Capture*, CG000674 Rev C: [support page](https://www.10xgenomics.com/support/cn/flex-gene-expression/documentation/steps/library-prep/chromium-fixed-rna-profiling-reagent-kits-for-singleplexed-samples-with-feature-barcode-technology-for-protein-using-barcode-oligo-capture).
- 🟢 [CG000477 Rev E predecessor PDF](https://cdn.10xgenomics.com/image/upload/v1694503286/support-documents/CG000477_ChromiumFixedRNAProfiling_SingleplexedSamples_ProteinExpression_UserGuide_Rev_E.pdf), pp. 15–19 and Appendix p. 85: independent readers confirmed in-GEM ligation after partitioning. Its gene-expression shell matches CG000674 Rev C, but its TotalSeq-B protein oligo differs from CG000674's TotalSeq-C Barcode Oligo Capture branch.
- 🟢 [CG000621 Rev D custom-probe note](https://cdn.10xgenomics.com/image/upload/v1729114202/support-documents/CG000621_CustomProbeDesign_RevD.pdf), pp. 11–12 Tables 7–8 and pp. 14–15 Tables 12–13: independent readers checked exact custom Flex LHS/RHS configurations, a 5′ phosphate on the RHS, BC001 and multiplex probe barcodes, and six EGFP/RFP examples. It is a custom-probe specification, not the commercial whole-transcriptome probe inventory.
- 🟢 [CG000674 Rev C direct PDF](https://cdn.10xgenomics.com/image/upload/v1729115031/support-documents/CG000674_ChromiumFixedRNAProfiling_SingleplexedSamples_ProteinExpression_BarcodeOligoCapture_UserGuide_Rev_C.pdf), Appendix p. 85, **Oligonucleotide Sequences**, prints the Flex gel-bead primer and both completed gene-expression and protein-expression library layouts. Its sequencing section specifies TruSeq Read 1 / Small RNA Read 2 for gene expression, and TruSeq Read 1 / Nextera Read 2 for protein expression.
- 🟢 [CG000529 Rev C antibody labeling](https://cdn.10xgenomics.com/image/upload/v1719610805/support-documents/CG000529_DemonstratedProtocol_CellSurfaceProteinLabelingforFixedRNA_RevC.pdf), p. 4, prints the antibody-conjugated oligo pattern for this Barcode Oligo Capture variant. [CG000478 Rev C fixation](https://cdn.10xgenomics.com/image/upload/v1676674019/support-documents/CG000478_DemonstratedProtocol_Cell_NucleiFixation_Chromium_FixedRNA_Profiling_RevC.pdf) places optional antibody labeling before fixation. [CG000528 Rev D protocol planner](https://cdn.10xgenomics.com/image/upload/v1694503152/support-documents/CG000528_Chromium_FixedRNA_Profiling_ProtocolPlanner_RevD_swap.pdf) maps CG000674 to the gene-and-protein workflow. Each was independently checked twice; see the source-review checklist for instrument and clogging links.

## 3. Published oligo structure

🟢 The gel-bead primer is `5′-CTACACGACGCTCTTCCGATCT-N16-N12-TTGCTAGGACCG-3′`. Here `N16` is the GEM barcode and `N12` the UMI. The terminal `TTGCTAGGACCG` is printed, and should not be treated as an unknown transfer-oligo sequence.

🟢 The gene-expression library is printed with a 10-base i5 index, TruSeq Read 1 arm, GEM barcode, UMI, the bead-primer terminus, `BC8-NN-TACGTGCTAACCGCGT`, a ligated-probe insert, the Small RNA Read-2-side constant `TGGAATTCTCGGGTGCCAAGGAACTCCAGTCAC`, a 10-base i7 index and P7. `BC8` is a probe barcode window, not an extra GEM cell barcode. The full duplex appears on p. 85 of the guide; these exact constants are now surfaced on the schematic as key oligos.

🟢 The [official human v1.0.1 WTA CSV](https://cf.10xgenomics.com/supp/cell-exp/probeset/Chromium_Human_Transcriptome_Probe_Set_v1.0.1_GRCh38-2020-A.csv), compatible with NextGEM Flex v1, was read twice. Its header identifies GRCh38 2020-A and file format 2.0; all 54,580 rows have a 50-nt `probe_seq`, with 53,444 included in default analysis. The first TSPAN6 spliced target-region record is `GGTGACACCACAACAATGCAACGTATTTTGGATCTTGTCTACTGCATGGC`. The [10x format overview](https://www.10xgenomics.com/support/flex-gene-expression/documentation/steps/probe-sets/chromium-frp-probe-set-files) and custom design note identify this column as the combined target-region probe sequence without handles. The CSV does not itself assign the exact commercial physical LHS/RHS oligos, modifications or chosen specimen barcode mixture; that reconstruction remains blocked. 🟡 The RNA final library is assembled in the model from these p. 85 constants (P5–i5–TruSeq Read 1–N16–N12–`TTGCTAGGACCG`–BC8–NN–`TACGTGCTAACCGCGT`–50-nt insert–Read 2S arm–i7–P7). The guide names Small RNA Read 2 (Read 2S) but does not print the sequencing primer; the model's Read 2S and i7-read primer sites are derived from the printed constant `{{= flex.SMALL_RNA_READ2_ARM }}` (Read 2 primer = its reverse complement) and are labelled as derived.

🟢 The custom Flex design note specifies `5′-CCTTGGCACCCGAGAATTCCA-[25-nt target LHS]-3′` and `/5Phos/-[25-nt target RHS]-ACGCGGTTAGCACGTA-NN-ACTTTAGG-CGGTCCTAGCAA-3′` for singleplex BC001 (Table 7). Table 13 prints the complete example `EGFP-RHS-1` as `/5Phos/gccgtcctcgatgttgtggcggatcACGCGGTTAGCACGTANNACTTTAGGCGGTCCTAGCAA`. The note says the whole-transcriptome probe sets use four distinct physical barcode sequences per barcode ID, so the single custom BC001 string is not a substitute for the commercial barcode mixture.

🟢 CG000529 Rev C p. 4 prints the current protein capture oligo as `/5AmMC12/CGGAGATGTGTATAAGAGACAG-N10-N15-N9-CCCATATAAGAAA` for TotalSeq-C conjugates. `N15` is the antibody feature barcode, and the amino modifier attaches the oligo to the antibody. CG000674 Rev C step 1.1h adds a selected Antibody Multiplexing Barcode AB001–AB016 during hybridization; its GEM section says this oligo attaches to the antibody feature oligo inside GEMs. Appendix p. 85 prints a separate protein final library with GEM barcode/UMI, `AB8`, protein constants, feature barcode and a Nextera Read 2 arm. These segments now form a separate source-backed graph branch and completed protein construct; the drawn barcode windows remain unknown values. The physical AB oligo and its attachment geometry are still unresolved, shown as a validation warning. CG000477 Rev E instead uses TotalSeq-B and TruSeq Read 2, so its protein molecule was not inherited.

🟢 CG000674 Rev C Step 6 Sequencing Parameters (p. 73) recommend, for both libraries, {{= ', '.join(f'{k} {v}' for k, v in flex.READ_LENGTHS.items()) }} cycles (minimum Read 2 76); the model declares these acquired lengths.

🟡 The LHS/RHS hybridization drawing uses the CG000621 Rev D Table 7 custom architecture: LHS `{{= flex.LHS_CONSTANT }}`-[25-nt target], RHS 5′-phosphate-[25-nt target]-`{{= flex.RHS_CONSTANT }}`-NN-BC8-`{{= flex.CAPTURE_SEQUENCE }}`. The gel-bead terminus `TTGCTAGGACCG` is the reverse complement of that capture sequence. The commercial WTA physical oligos are not reconstructed.

## 4. Construct-changing steps

1. Label cells with antibody-oligo conjugates, then fix and permeabilize them.
2. Hybridize target-specific left and right RNA probe halves overnight; wash off unbound probes (CG000674 Rev C p. 15).
3. Add an Antibody Multiplexing Barcode oligo with the RNA probes; partition hybridized cells, bound antibody oligos, that AB oligo and barcoded gel beads into GEMs.
4. Inside GEMs, ligate the RNA probe pair; attach the AB oligo to the antibody feature oligo; extend the bead primer on both resulting reporters.
5. Break GEMs with Recovery Agent, pre-amplify both branches and clean up with SPRIselect; then Sample Index PCR (Dual Index Kit TS Set A) and SPRIselect make distinct gene-expression and protein-expression libraries (pp. 17–18). The model collapses pre-amplification and Sample Index PCR into one PCR step per branch because primer sequences are not printed.

## 5. Evidence boundary

🟢 The current and predecessor manuals establish GEM partitioning, nick sealing and barcode transfer; the current guide and labeling protocol establish the separate protein branch and its oligo pattern. The official v1.0.1 WTA CSV supplies commercial target-region sequences, and the custom note supplies verified physical custom-probe examples. The physical commercial probe inventory, actual barcode choices and AB oligo attachment geometry remain unresolved. 🟡 The gene-expression Read 2S/i7 primer sites are derived from the printed library constant rather than a printed primer; the protein shell follows CG000674 Rev C but uses placeholders for source-variable barcodes and indexes. Round 2026-10-17-breadth-first-06 rechecked CG000674 Rev C pp. 14–19 (workflow), p. 73 (sequencing parameters) and p. 85 (oligonucleotide sequences), CG000529 Rev C p. 4 and CG000621 Rev D Table 7. The linked-source checklist records both reads and the disposition of fixation, planner, instrument and clogging documents.

## Source-owned validation migration, 2026-10-18

Replaced shared PCR-finishing recipe with a local native graph of mixed-population GEM recovery, eight-cycle shared Pre-AmpPrimersC PN-2000953 PCR,1.8×SPRI cleanup, distinct20µl gene/protein aliquots, TS gene-expression versus TN protein-expression sample-index PCR and two separate1.0×SPRI cleanups. The unused reporter aliquots have unresolved fates; physically removed oil/SPRI supernatants are explicit discards. Two binding roles of the one unassigned Pre-AmpPrimersC pool are explicitly role placeholders, not a claim of two known physical oligo species. PCR limitations use the actual recovered/aliquoted precursors, never final libraries. Added the printed gel-bead primer and custom-architecture probe inputs; barcoded RNA reporter is a single strand and mixed-population recovery is drawn as separate population rows. Known NN/N5/N9/N10 and custom25bp target-arm lengths are recorded where printed; commercial WTA probe/AB identities remain unassigned. GEM barcode-resolvability does not create a physical discard. Both source28/10/10/90 sequencing branches are retained.

Source scope: 10x CG000674 RevC original §3.1 recovery lines3640–3680, §3.2 eight-cycle preamp PN-2000953 lines3697–3810, §3.3 SPRI1.8× lines3816–3898, §4.1 TS/§5.1 TN sample-index PCR, §4.2/§5.2 SPRI1.0×, sequencing28/10/10/90 lines4920–4951 and Appendix p85; CG000621 RevD Table7 around1124–1146 custom25bp LHS/RHS architecture; CG000529 RevC p4 around480–494 TotalSeq-C capture oligo.

Deferred: Complete commercial WTA physical LHS/RHS oligos, AB001–AB016 physical assignments and attachment mechanism remain unassigned; Actual Pre-AmpPrimersC and TS/TN sample-index primers and complete preamplification product ends remain unavailable; the corresponding PCR geometries are deliberately source limited; Source fixation guide CG000478 and other revisions were not re-read in this capped pass; their prior scope is preserved. This bounded check establishes neither complete chemistry validation nor confirmed source absence.

## Protein barcode capture-side window

CG000674 Rev C, “Inside Individual GEMs” (text lines 1155–1165), places
gel-bead priming on the Antibody Multiplexing Barcode capture sequence
in the attached complex. Appendix p. 85 gives the corresponding product
constant and the order through AB8. The model checks the primer's 3′ site
and shows the inferred local copy through AB8 with its GEM barcode and
UMI. The physical mechanism of antibody-oligo attachment and the complete
native AB oligo remain unresolved. The local view stops before that
attachment boundary.

🟢 The represented CG000674 Rev C workflow uses 1 µL of 1:80 diluted library for Bioanalyzer sizing in each branch. Appendix quantification starts with 2 µL of stock for KAPA qPCR. Step 6 permits combining gene- and protein-expression libraries according to cell numbers and required read depth, with separate lanes for duplicate sample indexes.

### Filtration after probe washing

CG000674 Rev C, Sample Filtration, specifies a 30 µm filter after post-hybridization washing and before GEM generation. The graph follows the filtered suspension into partitioning with its associated reporter classes. Recovery of individual oligos and the antibody-multiplexing barcode attachment mechanism remain unresolved. [10x Flex guide](https://cdn.10xgenomics.com/image/upload/v1729115031/support-documents/CG000674_ChromiumFixedRNAProfiling_SingleplexedSamples_ProteinExpression_BarcodeOligoCapture_UserGuide_Rev_C.pdf)


The RNA and antibody reporters retain their cell-barcode and UMI
features through the shared GEM recovery, preamplification, and
SPRI cleanup.

## Inferred pre-amplification and sample-index primers (2026-12-20)

🔴 CG000674 Rev C names Pre-Amp Primers C (PN-2000953, §3.2) and the Dual
Index Plates TS (PN-3000511, §4.1) and TN (PN-3000510, §5.1) but prints no
primer sequence (Appendix p. 85 prints only the gel-bead primer, the
antibody oligo and the two finished library shells). 🟡 The graph now draws
inferred primers fitted to the printed constants:

- Pre-Amp Primers C, three inferred contacts in the one stock: partial
  Read 1T `CTACACGACGCTCTTCCGATCT` (gel-bead primer 5′ part), the LHS
  constant `CCTTGGCACCCGAGAATTCCA` (anneals the 3′ end of the barcoded
  probe reporter) and the partial Nextera Read 2 `CGGAGATGTGTATAAGAGACAG`
  (CG000529 Rev C antibody-oligo 5′ end; anneals the 3′ end of the barcoded
  protein reporter). Both reverse contacts are checked on the actual
  recovered reporter strands. Any 5′ extension of the physical primers is
  not disclosed and is not drawn.
- TS and TN i5 primer: P5–N10–`ACACTCTTTCCCTACACGACGCTC` (standard 10x/Illumina
  i5 index primer architecture; overlaps partial Read 1T by 13 bases).
- TS i7 primer: P7–N10–`GTGACTGGAGTTCCTTGGCACCCGAGAATTCCA`, the reverse
  complement of the printed Read 2S arm (TruSeq Small RNA RPI architecture);
  its 3′ 21 bases anneal to the LHS-constant end.
- TN i7 primer: P7–N10–`GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG` (Nextera Read 2
  arm, reverse complement of the printed protein-library constant); its 3′
  22 bases anneal to the partial Nextera Read 2 end. Whether the extra
  `GTCTCGTGGGCTCGGA`-side bases come from this primer or a longer Pre-Amp
  primer is not printed; the finished shell is the same either way.

Both index PCRs now have exact (inferred) geometry on the preamplified
reporter strands. The selected well supplies the ten-base index values.
