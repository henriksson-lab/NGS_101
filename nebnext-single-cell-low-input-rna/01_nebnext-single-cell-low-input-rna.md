# NEBNext Single Cell / Low Input RNA

The page follows **Section 1, cells**, from **E6420 manual v6.0_01/24** and selects **E7335 Set 1 with Index 1** as a compatible USER-dependent single-index example. E6420 §1.11 Option A permits the separate universal and i7 primers in this kit. Both manuals print the same adapter read-through motifs. The original E6420 manual is available through the vendor and its cover identifies the selected revision. [NEB E6420 manual v6.0_01/24](https://www.neb.com/en/-/media/nebus/files/manuals/manuale6420.pdf) · [NEB E7335 Set 1 manual v8.0_6/24](https://www.neb.com/-/media/nebus/files/manuals/manuale7335.pdf?rev=4bf1622b342b4d73a2b01443068ed2c5).

## Source oligos

🟢 RT primer: `AAGCAGTGGTATCAACGCAGAGTAC(T)30V`.

🟢 TSO: `GCTAATCATTGCAAGCAGTGGTATCAACGCAGAGTACATrGrGrG`; its terminal guanosines are RNA.

🟢 One cDNA PCR primer species: `AAGCAGTGGTATCAACGCAGAGT`.

The E7335 guide prints the selected adapter and PCR orders. `[dU]` is the deoxyuridine cut by USER and `*` marks a phosphorothioate bond.

- Hairpin adapter `5′-/5Phos/GATCGGAAGAGCACACGTCTGAACTCCAGTC[dU]ACACTCTTTCCCTACACGACGCTCTTCCGATC*T-3′`
- Universal PCR primer `5′-AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATC*T-3′`
- Index 1 PCR primer `5′-CAAGCAGAAGACGGCATACGAGATCGTGATGTGACTGGAGTTCAGACGTGTGCTCTTCCGATC*T-3′`

## Actual molecular route

First-strand and switched cDNA are single strands beside independent source RNA and possible cellular DNA. The TSO’s rG residues pair with a representative terminal dC tract, after which RT can copy the TSO’s DNA block. The one cDNA PCR primer binds that TSO-side copy and can bind the copied RT handle on its daughter. Reciprocal extension gives the illustrated cDNA amplicon, bounded by two copies of the 23-base primer. Two further RT-handle bases are retained next to the RNA-derived interval. The diagram represents a completed template switch and full-length copy. Original RNA, cDNA and off-target material retain unresolved physical fates.

The first cDNA recovery uses 0.6X beads and elutes 50 µl. Then 45 µl Bead Reconstitution Buffer is added to the eluted cDNA plus the same beads for a second binding/wash/recovery (§1.6.11); it is a separate physical operation.

Ultra II FS fragmentation, repair and 3′ dA addition precede compatible E7335 hairpin ligation. The 5′-phosphorylated hairpin has a terminal 3′ dT that pairs with the fragment’s 3′ dA. Two ligation junctions seal at each fragment end. E6420 adds USER after ligation, and USER removes dU to open both loops. The inferred opened arms carry the expected 3′ and 5′ phosphates at the excision site. The E6420 manual treats indexed UMI adapters as a separate option and recommends the USER-dependent workflow for the route shown.

A 0.8X recovery precedes index PCR. Denaturation separates the recovered opened strands. The Index 1 primer has a 32-base contact across the opened 3′ adapter arm and adjacent dA. It supplies P7, the i7 index and the completed adapter arm. Its daughter provides a contact for the universal primer, which supplies the P5 side. The two derived copies account for both library boundaries. Final PCR recovery uses 0.9X beads before a separate analytical Bioanalyzer allocation. E6420 permits repeated cleanup if the analytical profile shows primer or adapter dimers.

## Sequencing and deferred work

The compatible Read 1 and Read 2 sites enter opposite ends of the fragmented cDNA. E7335 Index 1 is ordered as `CGTGAT` in the indexing PCR primer and is read as `ATCACG` in the example. The E6420 manual recommends paired 75-base reads as a typical setting. This vendor protocol supplies an example and does not report an executed sequencing run. Separate dual-index kits are compatible alternatives under their own vendor instructions. [Illumina TruSeq Single Indexes](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/SingleIndexes.htm).

## Bounded migration pass

The current review used the E6420 Section 1 methods and oligo appendix, the E7335 workflow and Set 1 order table, and the Illumina single-index compatibility reference. Section 2 describes a separate purified-RNA workflow. No missing-information claim is made for selectable kit components.
