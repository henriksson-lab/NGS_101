# nCATS — research notes

## Defining source

Gilpatrick T, Lee I, Graham JE, et al. *Targeted nanopore sequencing with Cas9-guided adapter ligation.* Nature Biotechnology 2020. [doi:10.1038/s41587-020-0407-5](https://doi.org/10.1038/s41587-020-0407-5), PMCID PMC7145730.

Sources read (bounded re-read 2026-10-17: JATS Results line 58, Online Methods Guide RNA design to Sequencing lines 102–118; protocols.io V.2 steps 7–21): primary-paper Results, Figure 1 legend and Online Methods (“Cas9 enrichment and library preparation”); PMC7145730 Supplementary Table S1 (`NIHMS1548342-supplement-Sup_Tab1.xlsx`) for the locus-specific guide RNA names, 20-base guide sequences and target positions; the linked author protocols.io Cas9-enrichment protocol. Table S1 is the authority for selecting the relevant guide pair and is separate from the undisclosed ONT adapter.

## Evidence record

- 🟢 About 3 µg HMW genomic DNA is dephosphorylated with Quick CIP for 10 min at 37 °C, then heated for 2 min at 80 °C. Existing DNA ends therefore cannot efficiently accept sequencing adapters.
- 🟢 Preassembled Cas9/gRNA RNP makes fresh targeted cuts. These newly produced ends retain the 5′ phosphate needed for ligation.
- 🟢 Supplementary Table S1 prints each guide RNA's target-specific 20-base sequence and genomic target site. These guide oligos determine where the native DNA is cut; they are not incorporated into the sequenced library.
- 🟢 The same tube receives dATP and Taq polymerase (NEB M0267): 20 min at 37 °C for cleavage, then 5 min at 72 °C for A-tailing (article Online Methods).
- 🟢 **Published discrepancy:** the cited protocols.io V.2 (10 Sep 2019, step 9) gives 37 °C for **15 min** for Cas9 cleavage, versus 20 min in the published Online Methods. Both are the authors' documents and neither says which time each experiment used; the page shows both and the graph fixes only the reaction order.
- 🟢 RNPs: an equimolar crRNA pool (IDT) is duplexed with tracrRNA (IDT 1072532) at 95 °C 5 min, then 10 pmol duplex is combined with 10 pmol HiFi Cas9 Nuclease V3 (IDT 1081060) in CutSmart for 20 min at room temperature. Guide pairs cut complementary strands flanking the region.
- 🟢 Results: after cleavage Cas9 remains bound on the 5′ side of the gRNA, so adapters ligate preferentially onto the 3′ side of the cut; flanking guides therefore give coverage of both strands. The graph's discard reason for outward cut ends now states this instead of attributing their exclusion only to old dephosphorylated ends.
- 🟢 LSK109 sequencing adapters and Quick Ligase are added for 10 min at room temperature. A 0.3× AMPure XP cleanup with two Long Fragment Buffer washes and elution in 15 µL ONT Elution Buffer follows (protocols.io steps 13–20 first dilute the ligation with an equal volume of TE). The graph now draws this cleanup; sequencing buffer, loading beads and tether are then added, and samples run on R9.4.1 MinION or Flongle flow cells.
- 🟢 The native, PCR-free DNA supports simultaneous long-range sequence, structural-variant and CpG-methylation observation.
- 🟡 The page draws a target bracketed by two guide sites because that is the common whole-region design shown in Figure 1. The chemistry also supports one-sided reads and multiplexed guide sets.
- 🟡 SQK-LSK109 AMX arm and 3′ dT are drawn inferred from ONT Dorado 2.1.0 LSK109 recognition motifs (see below). 🔴 ONT does not disclose the rest of the motor-bearing leader, the motor protein or the adapter modifications; that part stays a labelled role.

## Selectivity principle

The guide does not capture DNA by hybridization. Selectivity is encoded chemically: old breaks are 5′-OH after CIP, whereas Cas9 creates new 5′-phosphorylated, subsequently dA-tailed ends. Adapter ligation is therefore concentrated at chosen cut sites.


## Representative guide contact

Supplementary Table 1 lists the human GPX1 guide gpx1_fwd1. The target-engagement step renders that published spacer as RNA and computes a complementary regional DNA view. It leaves the occupied complex and opposite flank open. The cited protocols.io revision identifies the SQK-LSK109 Adapter Mix as AMX. Oxford Nanopore documents AMX-F as a later LSK110 upgrade, so the AMX arm is taken from the LSK109-specific Dorado motifs rather than from the later LA/AMX-F oligos.

## Representative retained ends (sequencing-ends repair, 2026-12-20)

🟡 The library diagram now shows a representative GPX1 target instead of 20-base placeholders. Supplementary Table 1 prints `gpx1_fwd1` (+ strand, chr3:49352525) and `gpx1_rev1` (− strand, chr3:49366169), which face each other across the target. SpCas9 cleaves 3 bp upstream of its NGG PAM. Each retained end therefore begins with the last three spacer bases followed by the PAM: `ACC` + `NGG` on the left, and `CCN` + `ATA` on the right. The adapter-donated dT and the dA tail flank these bases. The PAM N is the genomic base the source does not print, and a blunt cut is assumed; a staggered cut would shift the end bases. The adapter-donated part is described in the next section.

## Inferred SQK-LSK109 AMX ends (2026-12-20 unresolved-primer round)

🟡 Under the 2026-12-20 standard-vendor-chemistry rule the AMX ends are now drawn as inferred bases. ONT's Dorado 2.1.0 custom-primer documentation (`custom_primers.html.txt` lines 1390–1393 and 1449–1476) prints the SQK-LSK109 read-start motif `AATGTACTTCGTTCAGTTACGTATTGCT` and read-end motif `AGCAATACGTAACTGAACGAAGT`. The rear motif is the insert dA followed by the reverse complement of the front motif's `ACTTCGTTCAGTTACGTATTGC`, so that 22-base interval is the AMX duplex arm and the front motif's final T is the adapter 3′ dT ligated to the target dA (the model raises if the two motifs stop agreeing). The library diagram draws this arm on both ends of one doubly adapted molecule and the five extra front-motif bases `AATGT` as single-stranded leader. These motifs are software recognition templates, not oligo orders, and the cited protocols.io revision names the kit (LSK109 AMX) but prints no adapter bases. 🔴 Oxford Nanopore does not publish the remaining AMX leader, the motor protein or the adapter modifications; they remain a role token labelled as not disclosed by ONT.

## ONT adapter strands from the adapter-disclosure report, 2026-12-20

🟡 The AMX top strand now starts with the `AATGT` bases of ONT's Dorado SQK-LSK109 front template (`AATGTACTTCGTTCAGTTACGTATTGCT`, class b: Dorado v0.7.0 `AdapterDetector.cpp` l.49 and the Dorado 2.1.0 custom-primer documentation), followed by the 22-nt arm and the 3′ dT; the 22-nt partner strand comes from the rear template. Drawn inferred for the study's R9-era kit (SQK-LSK109). The separate leader row is replaced by AATGT on both strands of the doubly adapted target.

🔴 Still not published by ONT (class e): the motor protein and its loading, the leader and spacers 5′ of the drawn start, any modifications, and the partner strand's 3′ continuation or tether contact. The WO2018060740 SK007 patent adapter (class c) is not drawn as kit sequence. Evidence and locators: `ref/concepts/ont_adapter_disclosure.md`.
