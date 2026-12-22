# scComplete-seq

[Published defining article](https://doi.org/10.1093/nar/gkaf699).

🟢 Published main and its SI (TableS2originalp2/FigS1p4 rendered and independently readable). Selected preparedPBMC frontend with sourcehashtag and surfaceADTstocks; stimulation/tissuepreparation outside graph. Biological captured classes are totalRNA (polyadenylated and nonpolyadenylated) and oligonucleotide reporters attached to proteins/hashtags, not genomicDNA. No claim of identical yield or complete recovery across allRNAclasses.

🟢 PreparedPBMCconditionstocks blocked/hashtaglabeled0.5µgeachpermillioncells,4°C30min/wash2×,equalcellnumberpool (16000loaded). Source45µl0.02%FBS/PBSbuffer+5µlFcblock/0.125µgeachTotalSeqAantibodypermillioncells,4°C40min/wash3×/PBS. Actualantibody/tagwholeorderings unassembled, structuredprotein/hashtagmeaning retained; no canonicalCITErecipe borrowed.

🟢75µlmodifiedv3.1mix:18.8RTReagentB,2ReducingB,8.7RTEnzymeC,3µl100µMLNA-TSO,3µl50U/µlPAP,18µl10mMATP,21.5µlcells. ChipGencapsulation;37°C25min then53°C45min then85°C5min. SourcePAP/ATP permits RNApolyadenylation before RT/TS; beads/wholecapturearms remain historicalv3.1unassembled. ActualATP is molecularsubstrate, no freshbead/primerRTadditions between stages.

🟢LNA-TSO whole TableS2 `/5Biosg/UGACUGGAGUUCCUUGGCACCCGAGAAUUCCArGrG+G`: literalUs retained, finalGisLNA; body sugar partition is not inferred from U spelling alone. No silent U-to-T conversion. UDGsource37°C30min/85°C5min followsdemulsify/Dynabeads/silaneworkup:30µlelute+7µlmix(3.5enzyme+3.5buffer). The source labels UDG-DNA glycosylase and removalofunreactedTSO; cleavagepositions/completereactionproducts remain unassembled, not silently inferred as fullTSOremoval.

🟢Whole37µl into100µlpreamplification with50µl2×AmpMix,1.5µMforward,1.5µMreverse,0.005µMHTOadditive.12cycles98°C15s/63°C20s/72°C1min (initial98°C3min/final72°C1min). Sourcewholeforward `CTACACGACGCTCTTCCGATCT`; reverse `GTGACTGGAGTTCCTTGGCA`; HTOadditive `GTGACTGGAGTTCAGACGTGTGCTCTTCCGAT*C*T`.

🟢Actual100µlproduct split into fourequal25µlaliquots: two stored−20°C, one1×SPRI smallcDNA fraction, one0.6×pelletlargecDNA plus supernatant→2×SPRIprotein/HTOfraction. Proteinpool allocates5µlHTO and5µlADTplusremainder. FigS1confirmsrRNAdepletion AFTER indexedlibraryproduction in bothsmall/largeRNAcDNAbranches; no suchstepinADT/HTO. Largebranchfragment/end-repair/dAtail/ligation/indexing delegates historicalv3.1recipe and remainsopaque. SmallPCR11cyclesforPBMC (12celllines); ADT15cycles60°Canneal; HTO15cycles64°Canneal. AlluseKAPAHiFi/1µMforward+reverse; knownsamepreparedreactionNTs/catalysts represented as components rather than extra freshstocks.

🟢Libraryforward `AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGC*T*C` (terminalC retained). Short/ADTreverses canonicalP7+[8nti7]+`GTGACTGGAGTTCCT`; HTOreverseP7+[8nti7]+`GTGACTGGAGTTCAGACGTGTGCTCTTCCGAT*C*T`; longreverseP7+[8nti7]+`GTGACTGGAGTTCAGACGTGT`. Fullhistoricalbeadarm/cellbarcode/UMI/readlandings unassembled. SourceFigureS1assignscellbarcode/UMI meanings but not lengths here.50ngselectedRNAcDNAlibraryinputwithtwoSEQuoiaRibodepletionreactions anduntransferredstock retained; see the ribosomal cDNA depletion section for the revised vendor workup. BioanalyzerQC thenactualindexed4librarypool/selectedaliquots+remainders; NovaSeq6000PE150. Stoichiometry/indexselection/completephysicalreadmask unassigned.

🟡Deferred: directly linked historical 10x v3.1 manual and study-specific SEQuoia settings, wholebeadbarcodes/UMI/capturearms/ADTHTOconjugates, occupiedTS/copyproducts. Two publishedoriginals closed; no predecessorconstructorimport or acceptedabsenceaudit.

## Same-GEM RNA preparation and representative preamp site

Published Methods (PMC12276002 JATS lines 72–76) distinguish
polyadenylation and reverse transcription within the same GEM program.
The graph now uses the co-present enzyme and capture stocks for the two
phases. The printed reverse preamplification primer in Supplementary
Table S2 supports a checked conditional 19-base 3′ footprint on a
copied LNA-TSO body. The forward site and complete RNA, ADT and HTO
products remain unresolved.

## Ribosomal cDNA depletion

The historical [Bio-Rad SEQuoia RiboDepletion instructions](https://www.bio-rad.com/sites/default/files/webroot/web/pdf/lsr/literature/10000132295.pdf), catalog 17006487, document 10000132295 Ver B (May 2024), describe two serial hybridizations with biotinylated probes and two streptavidin-bead captures on already indexed cDNA. Each capture removes the bead fraction and advances the supernatant. PCR consumes the second supernatant before SPRISelect cleanup. The revised graph follows those steps on the small and large cDNA branches. It treats the study's parallel reactions collectively at each step. The reporter libraries bypass depletion.

The published Methods report two reactions for 50 ng of input. The reviewed vendor revision gives 0.1–20 ng per reaction in Table 4. The model preserves the study's combined allocation and uses the vendor guide for the reaction order and fraction fates. The exact reaction loads, guide revision used by the authors, PCR cycle count, primer and probe sequences, and study-specific cleanup ratio remain open. Public reads remain unsampled.

The private model shows one representative small-cDNA PCR duplex with
ends derived from the two Table S2 primers. The reverse primer contributes
the inverted index region on the displayed strand. The index value,
native primer registers and intervening sequence remain open.

## Transcriptome acquisition

The published “Library indexing, sequencing, and data analysis”
Methods (JATS line 89) specify NovaSeq 6000 paired-end 2 × 150 bp
sequencing of the indexed pool. Supplementary Figure S1B (PDF p. 4)
shows the cell barcode and UMI in Read 1 and transcript-derived
sequence in Read 2 for both the short and long RNA libraries. It
also labels a sample-index region, while Table S2 specifies
an 8-base i7 in the indexed reverse-primer families. The publication
does not establish the acquired index cycle mask.

The 10x Chromium Next GEM 3′ v3.1 dual-index reference guide
(CG000315 Rev E, “Sequencing”) describes its own 28-base Read 1
and 90-base Read 2 configuration. The model uses the reported
150-base mates for the local study. Exact local primer contacts
and identifier cycle boundaries remain unresolved. No reads were
sampled.

### UDG treatment and separate heating

The study names NEB M0280S for treatment of unreacted template switch
oligonucleotide at 37 °C and reports a subsequent 85 °C incubation.
NEB describes hydrolysis of the uracil–deoxyribose bond in susceptible
DNA and warns that some enzyme activity persists after heating. The
graph uses two operations in the reported order. It leaves the
uracil sugar partition of the printed oligo, the backbone structures
of remnants and enzyme carryover open. [Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12276002/) · [NEB M0280S](https://www.neb.com/en-us/products/m0280-uracil-dna-glycosylase-udg)

The readout separates the large and small transcript libraries from the
ADT surface-marker and HTO sample-reporter libraries. The published
Figure S1B assigns both RNA layouts. Exact mate and identifier boundaries
for the reporter libraries remain open. The study's Data processing
section identifies all four separately indexed contributions in the
sequencing pool.

### Remaining large-RNA preparation assignment

The study's Methods (PMC12276002 JATS line 81) delegate the large-cDNA
fragmentation, end preparation and indexed library finish to the Chromium
v3.1 protocol. The article does not identify the kit SKU or single-index
versus dual-index guide edition. The graph's large-RNA ligation stage is
conditional on CG000204 Rev D §3.3, which names Adaptor Oligos PN 2000094.
CG000315 Rev E is a separate dual-index reference, and CG000317 Rev B
supports the post-GEM recovery comparison. Table S2 gives the study's
fragmented-library reverse primer but does not establish the kit adapter
strand, covalent junction, or both occupied PCR contacts for the large
fraction. That delegated assignment remains open before public promotion.
[Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12276002/) · [CG000204 Rev D](https://cdn.10xgenomics.com/image/upload/v1660261285/support-documents/CG000204_ChromiumNextGEMSingleCell3_v3.1_Rev_D.pdf) · [CG000315 Rev E](https://cdn.10xgenomics.com/image/upload/v1660261285/support-documents/CG000315_ChromiumNextGEMSingleCell3-_GeneExpression_v3.1_DualIndex__RevE.pdf)

### Selected PBMC deposit and the additional read

GSE261371 links the selected long-RNA preparation GSM8141551 to
SRX23907415/SRR28298574 and the HTO preparation GSM8141552 to
SRX23907416/SRR28298573. In both SRA descriptors, the three read
positions have lengths 8, 150 and 150 with zero reported standard
deviation. The short-RNA entry SRX23907414 reports exactly 308 deposited
bases per spot in aggregate. The two fixed layouts establish the
additional 8-base read in long RNA and HTO. Table S2 describes an
8-base i7 in the indexed reverse primer families, while the inspected
archive descriptors leave the physical read assignment open. The
large-RNA kit and occupied-end source hold remains. No reads were sampled.
[GEO GSE261371](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE261371) · [Long RNA](https://www.ncbi.nlm.nih.gov/sra/SRX23907415) · [HTO](https://www.ncbi.nlm.nih.gov/sra/SRX23907416)

## Retained short-RNA branch

The default route follows the template-switched cDNA through its checked
preamplification contact, retained small-cDNA aliquot and index PCR.
Ribosomal cDNA depletion then retains the second capture supernatant
for post-depletion amplification and cleanup. The two parallel reagent
allocations remain in the full route. ADT, HTO and large RNA are separate
paths. Supplementary Fig. S1B supplies the paired RNA read assignments.
The unnamed 8-base archived field does not establish a physical index role.

## Rebuild 2026-12-21: bead arm and large-cDNA branch

🟡 The graph now carries the Chromium v3.1 gel-bead oligo on every drawn cDNA and library: partial Read 1 `CTACACGACGCTCTTCCGATCT` (identical to the study's printed preamplification forward primer), a 16-base cell barcode, a 12-base UMI and the poly(dT)VN tract, from 10x CG000204 Rev D (appendix, Oligonucleotide Sequences). The barcode and UMI bases are placeholders. The bead oligo itself is not printed by this study, so it is inferred vendor chemistry.

🟡 Large-cDNA branch (the study delegates to "10x Chromium v3.1"): the barcode-proximal fragment is end-repaired and dA-tailed, the Adaptor Oligos PN-2000094 (partial Read 2 stem and arm, 3' T) are ligated to the dA end, and the Table S2 library forward and indexed reverse primers amplify it. The reverse primer 3' tail `GTGACTGGAGTTCAGACGTGT` equals the CG000204 Rev D sample-index PCR primer layout, which supports the single-index v3.1 guide as the delegate; the study does not name the guide revision or kit SKU. The drawn library is P5 + partial Read 1 + barcode + UMI + poly(dT)VN + insert + dA + adaptor + i7 + P7.

🔴 Published discrepancies declared on the page and in the central register: (1) CG000204 Rev D draws the Adaptor Oligos top strand ending CAGTCA but its ligation-product drawing ends CAGTCAC; the model uses CAGTCAC. (2) Study Methods give two depletion reactions for 50 ng, whereas the Bio-Rad guide Table 4 gives 0.1–20 ng per reaction; the model keeps the study allocation.

🔴 The post-depletion PCR primers (SEQuoia kit reagents) are not printed; recorded in `PCR_PRIMER_EXCEPTIONS`. The Bio-Rad guide is a manual-download row in the source manifest, so the earlier source review (not this pass) is the only read of it.

🟡 Reads: the sequencing plan stays a limitation-based plan without an exact primer geometry. The short-RNA reverse primer tail (`GTGACTGGAGTTCCT`, from the TSO) shares only its first 12 bases with the standard TruSeq Read 2 primer, so the Read 2 primer for the short library is not assigned; Supplementary Fig. S1B only labels Read 2 as transcript sequence.
