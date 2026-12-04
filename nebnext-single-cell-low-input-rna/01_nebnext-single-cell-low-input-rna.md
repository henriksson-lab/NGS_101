# NEBNext Single Cell / Low Input RNA

The page selects **Section 1, cells**, from the original **E6420 manual v6.0_01/24**, and its NEBNext adapter route requiring USER. Printed kit and revision identity were checked. The local manifest lacks a populated retrieval row; this reading does not upgrade that historical provenance mapping.

## Source oligos

🟢 RT primer: `AAGCAGTGGTATCAACGCAGAGTAC(T)30V`.

🟢 TSO: `GCTAATCATTGCAAGCAGTGGTATCAACGCAGAGTACATrGrGrG`; its terminal guanosines are RNA.

🟢 One cDNA PCR primer species: `AAGCAGTGGTATCAACGCAGAGT`.

## Actual molecular route

First-strand and switched cDNA are single strands beside independent source RNA and possible cellular DNA. The switched strand enters single-primer PCR; a completed duplex is not substituted for that precursor. The displayed copied TSO boundary and amplicon extent are explicitly inferred model references. RNA, original cDNA and off-target material retain unresolved physical fates.

The first cDNA recovery uses 0.6X beads and elutes 50 µl. Then 45 µl Bead Reconstitution Buffer is added to the eluted cDNA plus the same beads for a second binding/wash/recovery (§1.6.11); it is a separate physical operation.

Ultra II FS fragmentation, repair and 3′ dA addition precede native adapter ligation. The selected NEBNext adapter is processed with 3 µl USER at 37°C for 15 min. The [NEB nonindexed oligo guide, p. 3](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7335.pdf#page=3), identifies a hairpin that ligates to dA-tailed DNA and whose U-containing loop is opened by USER. 🟡 The model derives the complementary 3′ dT end and the two sealed junctions at one representative fragment end. Exact adapter strands, selected oligo kit, opened termini and released fragments remain open. The manual's indexed-UMI adapter route does not require USER and is separate/not recommended for this workflow.

A 0.8X recovery precedes index PCR on actual USER-processed native fragments. Final PCR recovery uses 0.9X beads. The separately purchased oligo kit can supply single- or dual-index arrangements; no generic dual-eight-base shell is assigned.

## Sequencing and deferred work

The manual's typical paired 75-base read length is a recommendation. Actual run/index acquisition, chosen adapter/primer kit, USER-sensitive strand structure, first-copy reaction proof and class-specific RNA/DNA recovery remain unassigned. Source trimming motifs are partial read-through sequences and do not establish complete library ends.

## Bounded migration pass

Read one original, E6420 v6.0_01/24; mandatory bundle scraper hits checked against its oligo table. No newer oligo manual substitutes for the chosen historical kit. Section 2 purified-RNA handling and native unresolved details remain deferred; no absence claim or source-status upgrade is accepted.


## First cDNA amplification contact

NEB E6420 v6.0_01/24 §1.5 adds one cDNA PCR primer species to the
post-switch reaction from §1.4. The manual's sequence appendix places
the printed 23-base primer sequence within both the TSO DNA block and
the RT primer's handle. On a switched first cDNA, the copied TSO
interval is complementary to the PCR primer. The incorporated RT
handle has the same orientation as the primer and can serve as the
reciprocal site only after copying. The schematic shows the initial contact
on a representative strand. Exact extension, full product and the
separate index PCR remain open.
