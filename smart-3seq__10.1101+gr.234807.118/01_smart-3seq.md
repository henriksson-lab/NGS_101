# SMART-3SEQ

[Published defining article](https://doi.org/10.1101/gr.234807.118).

🟢 Two originals: published main and its SupplementalFile2, printed revisionJanuary8,2019. Selected standard nondegradedRNA / pre-SPRI pooling option2. FFPE/LCM variants and their distinctlysis/cyclechoices are not substituted. Main referenceRNA runs used this branch. Upstream cell collection/extraction is outside this selected purifiedRNA preparation.

🟢 Start1µltotalRNA. Add4µlfragmentationmix:2µl5×SMARTScribebuffer,1µl10mMeachdNTP,0.5µl20µM1S,0.5µl80mMMgCl2. RNA fragmentation80°C5min **precedes RT**. At42°C add5µlTS-RTmix:2µl5MTMG,1µl20mMDTT,0.5µl20×RNaseinhibitor,0.5µl20µM2S,1µl100U/µlSMARTScribe;42°C30min/70°C10min. Whole fragment positions, RNA/cDNA occupancy and template-switch products remain unassembled.

🟢 Actualwholeoligos verified originalPDFp10: 1S `/5Biosg/GTGACTGGAGTTCAGACGTGTGCTCTTCCGATC`+T30+V. 2S `/5Biosg/CTACACGACGCTCTTCCGATCT`+N5+`rGrGrG`. N5 is the source explicitly assigned randomUMI introduced beforePCR; terminalthreeG are not UMI. 5′biotins retained. SingleindexP5=`AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATC*T`; P7=`CAAGCAGAAGACGGCATACGAGAT`+[6nti7]+`GTGACTGGAGTTCAGACGTGTGCTCTTCCGATC*T`. Actual firstprintedindex `CGTGAT` retained as representative; study-specificindex allocation unassigned. PS bonds are not extra bases.

🟢 Add2.5µl2µMeachPCRprimerpair and12.5µl2×KAPAHiFiHotStartReadyMix,25µlfinal.98°C45s,cycles98°C15s/60°C30s/72°C10s,final72°C60s. Cyclecount depends on totalRNAinput and pooledsamplecount (sourceformula), not hardcoded asLCM25cycles. Model both same-source prepared template/PCR-stock components without freshduplicateenzyme/primeradditions.

🟢 Option2 physically combines indexedPCRproducts beforeSPRI. Add15×Nµlbeads/5minRT, discard actualsupernatant; resuspendin96µlRe-SPRImix(60water+36beadsorbindingbuffer),5minRT, then retain the magnetic pellet and discard the supernatant. Wash the retained pellet twice with 1 mL of 80% ethanol and air-dry it for 2 min. Resuspend off the magnet in 10 µL DNA Storage Buffer for 30 s, return the tube to the magnet, and transfer the supernatant to a new tube. Supplemental File 2, “Option 2: Pre-SPRI pooling,” steps 2–16, distinguishes the bead pellet carried through cleanup from the final library supernatant. Other indexedlibrary contributions are explicit source preparations; no assertion of equimolar firstpool. Main reports subsequentTapeStation/qPCR and equimolarsequencingpooling; exact normalization relationship to already-prepooledbatches remains unassembled. Actualselectedloadingaliquot andstockremainder are retained. Addactual1%PhiXDNA controlstock; NextSeq500R1=86/I7=6 forreferenceRNA (LCMR1=76 andMiSeq169 comparator notmixed). Sourcefirst5readbasesUMI/next3G, completewholeproduct/primerlanding unassembled.

🟡 Deferred: exact studysampleindex/cycleallocations, complete heterogeneouspolyA/fragmentedRNA/TSjunctions; dualindexalternative andLCM/FFPE recipes outside selectedgraph. Two originals closed with reviewer slot reserved; no missing-information claim.


## Representative switched duplex

Figure 1 and Supplemental File 2 support a 2S-derived region, the five-base UMI and representative GGG switch junction, a symbolic transcript interval and the copied 1S tract. The two published indexing primers land inward on this derived duplex. The 1S-side PCR footprint includes the first T of the 30-base 1S tract. The PCR product preserves the UMI and leaves the selected i7 value open. TapeStation and qPCR allocations are QC terminals separate from the retained sample. The NextSeq 500 reference-RNA run acquires 86 Read 1 bases and six i7 bases.

The representative indexed library now stays visible through pre-SPRI
pooling, cleanup, the separate qPCR aliquot and sequencing loading. This
view follows one library through the mixture. The other indexed samples,
PhiX stock and exact analytical qPCR contacts remain separate.

### Acquired and processed Read 1

The reference-RNA run acquires 86 bases in Read 1. The released parser
moves bases 1–5 to the read name as the UMI, drops bases 6–8 of the
template-switch G overhang and writes the remaining sequence for alignment.
[Author Read 1 preprocessor](https://github.com/jwfoley/3SEQtools/blob/f10b68a6036d0f7eb3548ff99626e34cbafba04e/extract_umi.py#L48-L87)

## Library quantification qPCR (2026-12-20)

Foley et al. cite Quail et al. (2008) for the dual-labeled probe qPCR. 🟢 Quail Supplementary Protocol 11 prints c_qPCR_v2.1 `AATGATACGGCGACCACCGAGATC`, PE_qPCR_v2.2 `CAAGCAGAAGACGGCATACGAGATC` and DLP `[6FAM]CCCTACACGACGCTCTTCCGATCT[TAMRA]`. 🟡 The model uses them as inferred inherited oligos because Foley et al. print no qPCR orders of their own. The 3′ C of PE_qPCR_v2.2 pairs with the first base of printed index 1 (`CGTGAT`), the drawn representative. See `01_chem.md` for details.
