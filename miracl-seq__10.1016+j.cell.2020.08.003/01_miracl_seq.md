# MIRACL-seq — droplet overloading for rare-cell RNA-seq

## Sources read

- 🟢 Drokhlyansky *et al.*, “The human and mouse enteric nervous system at single cell resolution,” *Cell* (2020), DOI `10.1016/j.cell.2020.08.003`, PMCID `PMC8358727` (defining paper and STAR Methods).
- 🟢 10x Genomics GemCode Single Cell 3′ v2 chemistry, the commercial chemistry named by the paper.
- Bounded pass 2026-10-17 (round breadth-first-13): published PMC8358727 JATS STAR Methods lines 1074–1103 (droplet RAISIN RNA-seq; MIRACL-seq overloading), 1127–1145 (Cell Ranger v2.0 processing), 1595–1625 (heterotypic-droplet removal), Results 442–470, Key Resources 2963–2972 (10X Chromium Single Cell 3′ Kit Cat#120237; NextSeq 500 high output v2 75-cycle kit); 10x CG000108 Rev A technical note (in the `10x-chromium-single-cell-3-ge-v2` source bundle) lines 1–36 and 60–139 for the v2 gel-bead oligo, TSO, cDNA primers, Read 2 adapter, sample-index PCR primers and final library. Figures S1–S7 and Tables S1–S6 remain PMC download-gated (unread).

## Molecular interpretation

- 🟢 MIRACL-seq means **Mining Rare Cells**. It applies droplet-based RAISIN RNA-seq to unsorted material while deliberately loading more nuclei than the nominal single-cell regime.
- 🟢 The defining experiments tested overloading coefficients from 2× to 8×. Rare cells are recovered more efficiently; because they are rare, rare-cell/rare-cell homotypic multiplets remain unlikely. Heterotypic contaminated droplets are identified computationally and removed.
- 🟢 Molecular capture itself uses the GemCode Single Cell Platform with v2 Gel Beads, Chip and Library kits: GEM lysis, bead-barcoded reverse transcription, amplification, shearing, 5′ adapter attachment and sample indexing.
- 🟢 Droplet RAISIN RNA-seq loads 7,000 RAISINs per channel (resuspended in ST buffer); MIRACL-seq overloads this 2×–8× (Methods lines 1079–1080, 1098). The per-experiment coefficients are in Table S2, which was not readable.
- 🟡 The paper does not list the kit steps beyond “amplification, shearing and 5′ adaptor and sample index attachment … following the manufacturer’s protocol”. CG000108 describes template switching, cDNA PCR, enzymatic fragmentation, size selection, Read 2 adapter ligation and sample-index PCR; which CG00052 user-guide revision was followed is not stated, so the graph identifies the kit intermediates as inferred.
- 🟡 MIRACL-seq does not introduce a new oligo architecture. The schematic therefore reuses the standard GemCode v2 endpoint and represents the named innovation at the partition-loading step.

## Final readout

Read 1 contains the 16-nt GemCode cell barcode and 10-nt UMI; Read 2 reports transcript-derived sequence and i7 identifies the library. 🔴 The paper prints neither the acquired read configuration for the droplet libraries (only “Illumina NextSeq 500” and Cell Ranger v2.0) nor the sample-index members used; an earlier model value of 26 Read 1 cycles was a vendor-style assumption and has been removed. A barcode can describe several nuclei in an overloaded GEM, so molecular barcoding alone does not resolve multiplets.

## Catalog-linked v2 preparation

PMC8358727 STAR Methods lines 1074–1086 name GemCode v2 and the
manufacturer workflow, and Key Resources lines 2968–2972 identify
Chromium v2 kit PN-120237. CG00052 Rev D lists that same kit. Its GEM-RT
and library preparation sections and CG000108 Rev A Figure 4 supply a
reference for the staged model. The study's working guide revision
remains unassigned.

The diagram follows template switching within GEM-RT, recovery and cDNA
amplification, then fragmentation and end preparation within one reaction.
The size-selected reference retains the bead identifiers. The source
adapter has a 12-base stem and a 3′ dT, and the model marks the bond to
the selected dA-tailed fragment. The actual representative adapter-ligated
state feeds indexing. The first cDNA amplification now follows the reference copy below. Paired index sites
and study-specific index choices remain open.

## GemCode v2 cDNA first amplification cycle, 2026-12-04

The defining STAR Methods name the GemCode v2 library preparation and delegate amplification to the manufacturer. The CG000108 Rev A technical note, steps 1.5 and 2.2, prints specific sequences for the switched first strand and both cDNA primers. In the conditional kit view, the reverse primer docks on the copied template-switch handle of the recovered first strand. A selected full extension reaches the bead-derived end and creates the complementary forward-primer site while preserving the original cell-barcode and UMI feature identities in the copy. The actual recovered cDNA node remains single-stranded. The graph now shows the checked first extension as part of the one vendor PCR, then passes its representative duplex into subsequent cycling with both primer sites verified. The reverse-primer contributions come from the same stock. Actual pool occupancy, the subsequent index-PCR geometry, working manual revision, and acquired index and read layout remain open. No reads were sampled in this pass. [Defining STAR Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC8358727/) · [Original 10x CG000108 Rev A technical note](https://raw.githubusercontent.com/Teichlab/scg_lib_structs/master/data/10X-Genomics/CG000108_AssayConfiguration_SC3v2.pdf)

### Fragmentation and end preparation

The defining Methods assign GemCode 3′ v2 library preparation to the manufacturer. The [Chromium Single Cell 3′ v2 guide CG00052 Rev D, step 3.1](https://assets.ctfassets.net/an68im79xiti/UhAMGmlaEMmYMaA4A4Uwa/274a813b81e42cba81345d49380432d7/CG00052_SingleCell3_ReagentKitv2UserGuide_RevD.pdf) uses one fragmentation mix under sequential incubation conditions for fragmentation, end repair and A-tailing. The representative cDNA duplex has opposed 3′ dA overhangs. The selected duplex enters the adaptor ligation view alongside the vendor reference dT adaptor. Actual occupied ends and the index primer sites remain unassigned.


The first cDNA amplification copy remains paired with the original
barcode-bearing strand in the representative view. The subsequent
PCR checks both printed v2 primer contacts on this copied daughter.
The graph does not assign that geometry to every molecule in the
study's pooled cDNA.

### Sample-index PCR contact

Figure 4 of CG000108 Rev A prints the PN-220111 and PN-220103 guide primer
classes. The PN-220103 3′ arm pairs to 21 bases on the retained Read 2
adapter of the representative post-ligation strand. The forward founder
contact, study-specific index member and qPCR oligo identities remain
open.
