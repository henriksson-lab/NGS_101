# CAP-seq (RNA proximity)

Wang et al. (2019), *Mapping spatial transcriptome with light-activated proximity-dependent RNA labeling*. Nat Chem Biol. DOI https://doi.org/10.1038/s41589-019-0368-5 . This RNA assay differs from the unrelated CXXC-affinity DNA CAP-seq and capsule CapSeq entries.

## Sources read

- 🟢 Published article PDF (version of record, obtained 2026-12-21 through institutional access; `s41589-019-0368-5.pdf`): Methods sections "Labeling and purification of cellular RNA for RT–qPCR and next-generation sequencing analysis", "Enrichment of labeled cellular RNA", "RT–qPCR analysis of enriched RNA", "Library construction for next-generation sequencing" and "Next-generation sequencing and data analysis"; main text on the mitochondrial-matrix experiment.
- 🟢 Published Supplementary Information (MOESM15): reagent table, Supplementary Figs. 1–7, 13–20 and Table 3 (qPCR primers).
- 🟢 Published Reporting Summary (MOESM16), Source Data workbooks (MOESM18–22) and the synthetic note (MOESM17).
- Mandatory scraper run on the whole bundle: the only oligos printed are the qPCR primers of Supplementary Table 3. No library adapter or index sequence is printed in the article or its supplements.
- The library is built with a commercial kit (NEBNext Ultra II RNA, E7770); no other procedural paper is cited for library construction. No public read deposit exists: the Methods state that all analysed sequencing data are in the Source Data (gene-level FPKM tables).

## What is new

miniSOG, targeted to a compartment, generates singlet oxygen under blue light. Nearby guanosines are oxidized and react with the amine probe propargylamine (PA), which leaves an alkyne on the RNA. After extraction, click chemistry adds biotin, streptavidin enriches labelled RNA, and sequencing counts the enriched transcripts.

## Step by step (mitochondrial-matrix experiment)

1. 🟢 Cells stably expressing mito-miniSOG are incubated with 10 mM PA in HBSS and illuminated with a blue LED (24 mW cm⁻², 20 min).
2. 🟢 TRIzol lysis, chloroform extraction and isopropanol precipitation give total RNA (RQN > 7 required).
3. 🟢 Mitochondrial-matrix total RNA is fragmented directly (ERM and OMM samples first go through oligo(dT)25 cellulose mRNA isolation) with the NEBNext Magnesium RNA Fragmentation Module, 94 °C 5 min; RNA Clean & Concentrator cleanup.
4. 🟢 DNase I digestion; in the same mixture click with 0.1 mM biotin-azide, THPTA, CuSO4 and sodium ascorbate (10 min); column cleanup.
5. 🟢 2 µg total RNA is set aside as INPUT; the rest is captured on blocked MyOne Streptavidin C1 beads and washed (including 4 M NaCl washes at 50 °C).
6. 🟢 Elution in 95% formamide, 10 mM EDTA, 1.5 mM biotin (65 °C then 90 °C), then TRIzol purification with glycogen gives ENRICH RNA.
7. 🟢 2 µl ENRICH RNA goes to RT–qPCR (random primers, ProtoScript II; Supplementary Table 3 primers). 13 µl ENRICH RNA (or 100 ng INPUT RNA) goes into the NEBNext Ultra II RNA Library Prep Kit for Illumina (E7770): random-primed first strand, second-strand synthesis, 1.8× VAHTS bead cleanup, End Prep, ligation of "Adaptor (linearized)" with Ligation Enhancer and Ligation Master Mix, 0.9× cleanup, PCR with Q5 Master Mix and a "primer mix" (11 cycles INPUT, 15 cycles ENRICH), 0.9× cleanup, optional 0.8×/0.2× size selection.
8. 🟢 Eight libraries are pooled equally (2 ng µl⁻¹) and sequenced 150-base paired-end on the HiSeq X Ten. Reads are mapped with HISAT2 to GRCh38 and counted unstranded with HTSeq.

## Oligos and their interlock

- 🟢 MTND1 qPCR primers (Supplementary Table 3): {{= chem.MTND1_ORDERS[0][1] }} and {{= chem.MTND1_ORDERS[1][1] }}; the model checks that both bind NC_012920.1 4141–4250.
- 🟡 Adaptor: the Methods name only "Adaptor (linearized)" and give no USER step. The schematic draws a linear forked adaptor whose arms equal the NEBNext adaptor after USER opening (Read 1 arm ending in the 3′ T; 5′-phosphorylated truncated Read 2 arm). A hairpin NEBNext adaptor opened by an unreported USER step yields the same PCR product. Standard vendor chemistry, drawn as inferred (2026-12-20 rule).
- 🟡 PCR "primer mix": not named. Drawn as the NEBNext universal (P5 + Read 1) primer and an i7 index primer (P7 + i7 + Read 2) with the index member open. The Reporting Summary states that library indexes were alternated between biological replicates. Whether a dual-index pair was used is not stated.
- 🟡 Final library: P5 – Read 1 site – T – cDNA insert – A – Read 2 site – i7 – P7, non-directional (E7770 has no dUTP marking), so either cDNA strand can face Read 1.

## Representative molecule

🟡 The schematic follows MT-ND1, which Source Data Fig. 2 reports as enriched in the mitochondrial matrix. The RNA fragment is NC_012920.1 4175–4199; G4175 stands in for a labelled guanosine and the copied window is 4180–4199. Both the label position and the fragment ends are illustrative. NEB describes 5′ hydroxyl and 3′ phosphate ends for magnesium fragmentation.

## Read layout

Read 1 and Read 2, 150 cycles each, both read cDNA; analysis is unstranded. Index read cycles are not reported.

## Open questions

- Adaptor identity and whether it was a pre-opened adaptor or a hairpin with an unreported USER step (no effect on the final library structure).
- Index primer kit, member assignments and single versus dual indexing.
- The structure of the PA adduct in cellular RNA and whether reverse transcriptase reads through it.

## History

Earlier capped passes (2026-10-30 onward) had only the supplements and modelled an opaque library boundary. The published Methods were read on 2026-12-21. That pass replaced the boundary with the E7770 steps above. It also corrected the RT–qPCR arm to a separate ENRICH RNA aliquot, rather than a split of library cDNA.
