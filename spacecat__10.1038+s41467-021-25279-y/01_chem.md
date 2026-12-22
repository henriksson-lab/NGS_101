# SPACECAT: live-cell photo-tagging before Seq-Well

Genshaft et al. (2021), **Live cell tagging tracking and isolation for spatial transcriptomics using photoactivatable cell dyes**. [Defining DOI](https://doi.org/10.1038/s41467-021-25279-y). Mandatory [publisher correction](https://doi.org/10.1038/s41467-021-25672-7), PMC8417131, was read **before** mainPMC8371137. It removes two accidentally introduced white dots in Fig3C furthest-right panel; the correction states an image change, not a chemistry change. Two originals read. Main staining258–262/tissue298–308 and read processing312 establish the selected calcein-NVOC tissue-to-Seq-Well route. Mandatory scraper0sequences/0sequence-positive files establishes no oligo absence.

🟢 Live~1mm lung-tumor sections are stained≥30min37°C5%CO2. The source prints6M calcein-NVOC stock inDMSO, diluted1:100PEG200 and then1:5000fortissue. That unit is preserved without molarity normalization or a new dye-synthesis model.405nm12s pulses at4×mark selected ROIs. After gentleMACS dissociation, calcein-violet1:1000marks viability; SonySH800Z selects both viable andNVOC-positive cells using non-photoactivated negative controls. Collect500ulRPMI/10%FBS onice. Optical dyes encode sorting history, not a DNA spatial barcode. Cultured-cell/SMART-seq2 and organoid routes remain separate from this selected tissue case.

🟢 Seq-Well capture beads enter PDMS nanowells;15000cells or all recoveredFACS cells settle by gravity. Wash, seal0.01um-pore membrane40min37°C, lyse20minRT in5Mguanidiniumthiocyanate/EDTA/betaME/sarkosyl, hybridize40minRT in2MNaCl/8%PEG and recover beads. RT/TS uses200ul mix containingMaximaHMinus,5ul100uMSeq-WellTSO, dNTP/RNaseinhibitor/PEG:30minRT thenovernight52°C. Bead primer is already present, not an invented second stock. Wash TE-SDS/TE-TW, ExoI1h37°C, wash,0.1MNaOH5minRT, wash. Klenow/randomdN-SMRT second-strand synthesis37°C1h follows, not a borrowed unmodified Drop-seq recipe.

🟢 After washes,240ul beads are distributed24×10ul. Each well receives40ul premix (25ul2×KAPA,14.6ulwater,0.4ul100uMISPCR). SourceWTA:95°C3min;4×98°C20s/65°C45s/72°C3min;12×98°C20s/67°C20s/72°C3min;72°C5min. Subsequent parallel-product collection follows the cited earlier SMART-seq2 workup, with exact pooling transfer left unassembled. AMPure0.6×then0.8×, separate Tapestation/QubitQC; take900pg for historicalNexteraXT and retain unused WTA stock. FinalAMPure0.6×then0.8×; pool three independently prepared array libraries. NextSeq500/550v2, R1=20/R2=50/I1=8, customCR1P. Main312assignsR1cellbarcode12nt+UMI8nt; filtering/UMI merging is computational.

This remains a private molecular model. The bounded follow-up below resolves the WTA oligos and representative amplification geometry. Historical Nextera XT ends, exact specimen assignments and complete sequencing-primer placement remain open.

The graph distinguishes the shared nucleotide supply for RNA copying and template switching from fresh nucleotides in the later Klenow reaction. The compact library route shows the first inferred ISPCR copy between the Klenow duplex and WTA product. [Published Methods, Seq-Well library preparation](https://pmc.ncbi.nlm.nih.gov/articles/PMC8371137/)


## Supplementary Table 1 and Seq-Well WTA

The [published supplementary PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC8371137.1/41467_2021_25279_MOESM1_ESM.pdf)
contains the Seq-Well TSO, dN-SMRT, ISPCR, and custom Read 1 primer. The file is
127,535,647 bytes and is now available in the source bundle. The journal's
figure correction changes the two white dots in Fig. 3c.

The [cited Seq-Well S3 original](https://doi.org/10.1016/j.immuni.2020.09.015)
describes the ChemGenes bead handle copied during Klenow extension. In the
representative SPACECAT cDNA, ISPCR first binds that copied handle and extends
toward the dN-SMRT handle at the other end. The resulting duplex has two inward
sites for the same ISPCR oligo. The model checks both sites within the original WTA
operation. The random priming register varies by transcript. The bead product and
capture-handle structure are representative of the cited method and the paper's
12-base cell barcode and 8-base UMI, with the exact bead lot open. The final
Nextera XT library geometry remains outside this local review.

## Seq-Well library finishing

The downstream model concerns endogenous mouse cellular RNA from
the sequenced lung-tissue preparation. The published *Generation of
scRNA-seq libraries using Seq-Well* section specifies a selected
900 pg cDNA portion for Nextera XT tagmentation. The graph now
distinguishes tagmentation, library amplification, and the two
successive final AMPure XP recoveries before the three-array pool.
The sequencing endpoint records the reported 20-base Read 1,
50-base Read 2 and eight-base index acquisition. The exact
historical Nextera adapter and amplification primers, occupied
contacts and final sequencing-primer placement remain open.
[Published article, Seq-Well Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC8371137/)

## Nextera XT finishing and the Read 1 end (2026-12-21)

The earlier hold covered the Nextera XT kit and the occupied sequencing
template. This pass reread the published Methods (lines 298–312),
Supplementary Table 1, the formal correction (PMC8417131) and the
Nextera section of the cited Seq-Well S3 master protocol.

- 🟢 Supplementary Table 1 prints CR1P as
  `GCCTGTCCGCGGAAGCAGTGGTATCAACGCAGAGTAC`. A custom Read 1 primer with
  this sequence requires the library's barcode end to carry GCCTGTCCGCGG,
  then the SMART handle, then the bead AC, upstream of the cell barcode.
- 🟡 The cited Seq-Well master protocol amplifies Nextera XT fragments
  with the New-P5-SMART PCR hybrid oligo
  (`AATGATACGGCGACCACCGAGATCTACACGCCTGTCCGCGGAAGCAGTGGTATCAACGCAGAGT*A*C`)
  and a Nextera N70X primer. The schematic draws both, marked inferred.
  The N7xx primer and Nextera XT tagmentation are standard vendor
  chemistry (2026-12-20 rule). The final library is P5, CR1P landing
  site, cell barcode, UMI, poly(dT), transcript, mosaic end, S7, i7, P7.
- The N7 index member remains a read limitation.
