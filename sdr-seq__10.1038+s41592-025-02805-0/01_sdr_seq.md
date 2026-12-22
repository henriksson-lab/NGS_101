# SDR-seq

**Defining paper:** Lindenhofer et al., *Nature Methods* (2025), doi:10.1038/s41592-025-02805-0. The open article (PMC12510883 JATS) and detailed methods were read; the associated detailed protocol is doi:10.17504/protocols.io.6qpvr9q43vmk/v1.

## Sequenced ends of the V2 iPSC libraries

The open workflow represents the published 120-target panel benchmark in unperturbed human iPS cells. Supplementary Table 3 names `RT_primer_1_8` among its per-well RT oligos. The `S502` and `N701` library PCR primers are representative members of the V2 order sets. The sources checked leave the exact library index assignments and performed run cycles open. The read lengths come from the separate detailed protocol’s recommendations. [Published Methods, Extended Data Fig. 3e and Supplementary Tables 2–3](https://pmc.ncbi.nlm.nih.gov/articles/PMC12510883/)

The named S502 forward primer supplies P5 and i5 on the cell-barcode side of each library. The N701 reverse primer supplies P7 and i7 at the other end. The DNA primer contacts the copied Nextera R2N prefix and the RNA primer contacts the copied TruSeq R2 prefix. Each amplicon already carries the rest of its modality-specific Read 2 arm from droplet PCR. The diagram shows both PCR contacts and traces the full indexed ends through the subsequent cleanup to the readout. The commercial guide independently places the bead-derived R1 arm next to the cell barcode, with P5 transferred by PCR on that side. The assay’s 14-base R1N PCR contact is shown as an inferred bead interval. The complete sequencing Read 1 footprint and instrument-specific i5 primer register remain open. [Tapestri V2 original guide, Fig. 2 and §§5–8](https://crtp.ccr.cancer.gov/wp-content/uploads/2023/10/Tapestri_Single-Cell_DNA_Sequencing_V2_User_Guide_PN_3354G.pdf)

The two aliquots come from the same amplicon mixture. Recovered DNA and cDNA remain together through aqueous phase extraction, digestion and the first AMPure XP cleanup. The modality-specific PCRs produce the enriched library classes. The exact kit cleanup enzyme and bead primer composition remain open. The RNA molecules retain their RT sample barcode, UMI and oligo(dT)-derived tract. [Detailed protocol v1, steps 8–11](https://doi.org/10.17504/protocols.io.6qpvr9q43vmk/v1)

## Molecular boundary

🟢 Fixed permeabilized cells undergo in-situ RT with custom poly(dT) primers that add a UMI, sample barcode and capture sequence to cDNA. gDNA remains in the same cell.

🟢 In Tapestri droplets, multiplex PCR copies a bead cell barcode onto targeted gDNA and cDNA amplicons through complementary capture-sequence overhangs.

🟢 Version 2 reverse primers distinguish the branches: gDNA primers carry Nextera R2N and RNA primers carry TruSeq R2, enabling separate sequencing-ready libraries.

## Evidence boundary

🟢 Target panels and sample-barcode oligos are published in supplementary tables. They vary with the chosen loci and samples; the page models the invariant UMI/barcode/overhang architecture.

## Oligo source audit

🟢 Supplementary Table 1 (proof-of-concept v1) and Supplementary Table 2 (v2) are in `s41592-025-02805-0_supp_41592_2025_2805_MOESM3_ESM.xlsx`, sheets `Supplementary_Table_1` and `Supplementary_Table_2`. These tables give actual primer sequences, not only an assay diagram. The invariant v2 droplet-amplification forward primer is `GTACTCGCAGTAGTCGACACGTC`; the v2 RNA reverse primer is `GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT-cDNA_specfic` as printed, where the locus-specific suffix is a placeholder. The corresponding v2 gDNA primers are `GTACTCGCAGTAGTC-gDNA_specific` and `GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG-gDNA_specific`.

🟢 The same table prints complete v2 RT-primer examples, including `RT_primer_1_8` as `GTACTCGCAGTAGTCGACACGTCTCGCCTTANNNNNNNNTTTTTTTTTTTTTTTTVN`. Its sample-barcode choice changes across the table. Separate i5 primers and branch-specific i7 primers are listed there as full sequences; these are choices from the published index sets, not a single immutable library end.

🟡 The diagram's role-level representation remains appropriate for the variable target panel and barcode/index choices. The source does resolve the common primer handles above; any exact read-placement model should select a stated v1/v2 and sample-index instance rather than treating the variable rows as one molecule.

## Bounded pass 2026-10-17 (round 17)

🟢 Methods "SDR-seq in human iPS cells" (PMC12510883 JATS lines 207–225): glyoxal or PFA fixation/permeabilization; in-situ RT with Maxima H Minus RT and the Supplementary Table 1/2 RT oligos (48 wells × 10,000 cells); Tapestri v2 device; RNA primers from TAP-seq design (150–300-bp products), gDNA primers from Tapestri Designer; V1 gDNA and RNA reverse primers both carry R2N (POP only), V2 gDNA R2N and RNA R2; V1 libraries per the Mission Bio user guide, V2 libraries built separately with Supplementary Table 2 primers. Results "Droplet-based SDR-seq" (line 109): first droplet = lysis, proteinase K and reverse primers; second droplet = CS-overhang forward primers, PCR reagents and barcoding bead.

🟢 Supplementary Table 2 (MOESM3 sheet `Supplementary_Table_2`): the V2 RNA forward primer `Droplet_amplification_fwd` (`GTACTCGCAGTAGTCGACACGTC`) equals the 5′ handle of every V2 RT primer, so the RNA branch uses one universal forward primer on the RT handle while gDNA targets use `GTACTCGCAGTAGTC`-tailed specific forward primers. i5 primers `Nextera_R1N_S50x` are shared by both libraries.

🟢 Methods "SDR-seq data analysis" (line 237): read barcode structure is cell BC1, variable 14–17-bp linker, cell BC2, 15-bp constant linker, then sample BC and UMI (RNA only). 🟡 That the 15-bp constant linker is the 15-nt capture sequence is inferred.

Model corrections: RT-handle order fixed to CS handle → sample BC → UMI → T16VN → cDNA (previously UMI/sample BC were placed after the cDNA target or before the CS); cell barcode split into BC1/linker/BC2/constant linker with part features; proteinase K lysis step in first droplets; universal RNA forward primer as an exact input; emulsion-breaking cleanup; named i5/i7 primer families; Maxima H Minus RT.

🔴/discrepancy: Supplementary Table 3 lists the V1 POP RT primers as `RT_primer_1_8`–`RT_primer_4_8` (V2 names, with the `GACACGTC` spacer), whereas Supplementary Table 1 lists V1 `RT_primer_1`–`RT_primer_4` without it. Shown on the page; unresolved.

Not found in the inspected sources: sequencing instrument, read lengths and index cycles (main text and Peer Review File grep); Mission Bio bead oligo bases. Deferred: protocols.io 10.17504/protocols.io.6qpvr9q43vmk/v1 (not on disk), Mission Bio Tapestri v2/v3 user guides, SDRranger repository (github.com/hawkjo/SDRranger) for barcode backbone sequences.


## Native graph migration — 2026-10-18 batch11

Source scope (3 originals, capped): PublishedPMC12510883 Methods199–221 (historical readstructure declarations retained, not re-read); citedprotocols.io detailedv1 printedAugust11,2025/intID119358, overview98–109,RTmaterials/oligotable126–187 and RTmastermix960–1070, Steps9–11 approximately1219–1504; publishedMOESM3Tables1–3 V1/V2 RT,indexprimerfamilies andPOP naming.

LocalV2 native graph removes role_library/readout recipes. ActualssRT preserves originalgDNA/RNA; sourcephysicalRTpool/pellet, firstdropletlysis, secondfusion, explicitUVboundary andmixedmultiplexPCR precede emulsionbreak/cleanup. Samephysicalrecoveredmixture supplies15µl inputs tobothdistinctoverhangPCRs; otherclasses are notpurifiedbyaliquoting or nonamplification. SourceV2RTsample8/N8UMI and multipartcommercialcellID remain structured. LocalexactP5/i5,R2N-i7 andR2-i7 sourceexamples replace genericmatchedlibrary roles; onlypreferentiallyamplifiedclasses installtheirindex lineage. Detailedv1recommendedDNA161/161 andRNA76/46,8+8indices areexplicit. PublicV1POPnaming,RNAindexPCRR2N/R2,dNTPmM/µM andMaxima catalogidentity differences remain qualified.

Deferred scope: ExactnativeTapestribeadbases/linker/photo-releasechemistry/PCRenzyme andunreadv2guide detailedStep6/7.7recoveries staybounded, notinvented kitdefaults. Panel-specifictargets and actualstudy-specificrunmasks remainunassigned; sourcev1runrecommendations are not auniversalempiricalrun. V1POPbarcode/spacer discrepancy andsourceRTcatalogEP0751/EP0752identity unresolved; no absence acceptance.

Verification: 4 originalV2primer tests;17steps/20unresolved0contradictory. Allfourpages build; sourceguard17checked/0failed/9unassigned; pairing0; review schema checked. No sourceabsence/status upgrade follows.

The detailed v1 protocol names emulsion breaking before PCR product cleanup (primer section and step 8), then directs readers to the Tapestri v2 guide for indexed-library cleanup (step 10.3). The graph preserves the mixed molecular state during emulsion breaking and distinguishes cleanup waste from the retained mixture. The Tapestri V2 original names the aqueous elution, kit digestion and AMPure XP recovery. The composition of its fractions remains open. Quantification and normalization follow indexed-library cleanup.


Step 10.3 of the cited SDR-seq protocols.io v1 shows a Bioanalyzer trace for each cleaned library. The graph allocates analytical aliquots from each modality and carries the retained stocks to sequencing. Aliquot volumes, normalization targets and the historical Tapestri UV linker chemistry remain open.

## Constant linker drawn as the common sequence (2026-12-20)

Round `2026-12-20-unresolved-primers`. The 15-base constant linker after cell BC2 is now
drawn as the common sequence `GTACTCGCAGTAGTC` (🟡 inferred) instead of an unassigned
placeholder. Basis: Methods "SDR-seq data analysis" gives a 15-bp constant linker after
BC2; Tapestri V2 User Guide PN 3354G Figure 2 (p.9) draws the bead oligo as R1–BC–CS and
the product with one CS between barcode and gene-specific forward arm; every V1/V2
droplet forward primer and RT handle starts with this 15-nt CS (Supplementary Tables
1–3). The RNA copy therefore continues CS → V2 spacer `GACACGTC` → sample BC → UMI. The
Methods wording places the sample BC directly after the 15-bp linker, which matches V1
RT primers; in V2 the 8-nt spacer intervenes (a version difference, not a published
error). Open: the Mission Bio bead bases between the R1N contact and the CS and both
cell-barcode widths (proprietary bead oligo; not printed by the study or the Tapestri
guide).
