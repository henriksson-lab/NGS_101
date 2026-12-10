# CAT-ATAC

[Published defining article](https://doi.org/10.1016/j.crmeth.2025.101222), *Simultaneous capture of single cell RNA-seq, ATAC-seq, and CRISPR perturbation enables multiomic screens to identify gene regulatory relationships* (2025).

🟢 Two published originals: PMC12859477main122/STARoligotable379–425/Methods486; DocumentS1MethodS1actualp16–20. Originalp16/p19 tables were rendered and read; mandatory whole-bundle scraper pointers verified. Otherguide-panel workbooks and combinedarticlePDF are not added as new chemistry sources. Prepared perturbed cells/nuclei, rather than lentiviral construction or editing treatment, are the graph boundary.

## Capture and GEM programme

🟢 Source nuclei extraction/tagmentation delegates to10xMultiome. Preanneal sourceRTprimer andLNAsplint bylinkedIDTannealing protocol. RTprimer: `/5Phos/TCGTCGGCAGCGTCAGATGTGTATAAGAGACAGNNNNNNNNNNNNTTGCTAGGACCGGCCTTAAAGC`. ItsN12 is explicitly aUMI and the finalCS1-complementary part primes gRNA. Splint: `TGACGCTGCC+G+A+C+G+ACAGACGCG/3Phos/`; fiveLNA residues and3′P are preserved, not represented as ordinary unmodifiedDNA chemistry. Exact local15bp RT/splint complementarity is computable; occupied bead/gRNA strands, complete junctions and LNA thermodynamics remain unassembled.

🟢 Source64µlGEMmix:49.5barcodingreagentmix,1.1templateswitcholigo,1.9reducingagent,1µlRTsplintduplex describedas0.5µM,7.5barcodingenzymemix,3µlHi-T4ligase. The0.5µM descriptor is retained without silently deciding stock versus final convention.25°C30min precedes53°C45min, then25°C30min/4°Chold. Main122 states that priorATAC-fragment ligation prevents loss of capture at the higherRTtemperature; Hi-T4remains available after53°C. The source's hypothesis about RT filling ends is not asserted as a complete sideproduct prediction. Co-retained original primers/ligase are not freshly added at each thermal step.

🟡 The graph distinguishes extraction of nuclei from GEM formation. GEM
formation is a physical assembly of nuclei, beads, and the prepared barcoding
mix. The resulting preparation enters the first incubation with these
reagents already present. The historical extraction fractions and GEM
occupancy remain open.

🟢 PostGEMcleanup replaces1.8×beads with3.2×SPRI(160µl)+1.8×isopropanol(90µl), intended to retain single-strandedgRNAcDNA. Actual molecular recovery/classes remain unassigned. SourcestandardATAC/GEX library production is a separate opaque historical10xroute, not imported currentkitconstructors.

## CRISPR library branch

🟢 Take40µlpreamp plus60µlEB; first60µlSPRI then40µlSPRI remove largecDNA/retain selectedsmaller material; elute30µl. Otherpreamp/ATAC/GEX allocations remain source-qualified/opaque; the removed large fraction is not automatically the GEXproduction branch. FeaturePCR uses5µltemplate in100µl:50KapaHiFiHotStartReadyMix,4µl10µMpartialP5(oligo8),4µl10µMR2TSOprimer(oligo5),37water.10cycles98°C20s/58°C5s/72°C5s after98°C45s; final72°C1min. Actual2µlTapeStationQC precedes0.8×–0.9×SPRIcleanup/elute30µl; secondQC amount is not stated. Sourceprimer8 `AATGATACGGCGACCACCGAGA`; primer5 `GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCTAAGCAGTGGTATCAACGCAGAG` is a PCRprimer, not automatically theGEMtemplateswitcholigo.

🟢 IndexPCR:5µltemplate/100µl, same50/4/4/37 stock layout withpartialP5 and one of sixP7-i7-R2 choices.9cycles98°C20s/60°C30s/72°C20s after98°C45s; final72°C1min. Actual1µlQC,0.7×–0.8×double-sidedSPRI/elute30µl,1µlpostcleanupQC. SourcewholeP7primerfamily consists of canonicalP7 +one8ntindex+TruSeqRead2. Six sourcei7values: TTCGCAGT,CGAGACTA,ACAGCTCA,AAGTGTCG,AGTAAACC,CCGTTTAG. The published next-page sample-sheet values are reverse complements, retained separately; actualindexchoice per study sample remains unassigned here. Full guide/cellbarcode/readcycle mapping remains unassembled.

🟢 Main486: NovaSeqX GEX28×10×10×90; actualATAC:CRISPRpool5:1 (ratio basis unassigned), run151×8×24×151. SI19 recommends100×8×24×100 and at least75bpPE for protospacer; these are retained as sourceactual/recommended run descriptions, not silently normalized. The schematic labels a16ntBC in thei5position; this is not assumed to be a standalone sampleindex or equal to the24cyclephysicalindexread. ATAC/CRISPR andGEX are actual separate readout pools.

## Deferred

LinkedIDTannealing and historical10xcell-line/Multiome manuals are directly linked but ordinary unread, beyond the selected two-original pass. Full bead arms/cellbarcodes/ligatedsubstrates/templateswitch products/PCRproducts and chemistry-specificLNA thermodynamics remain unassembled. No complete reaction, corrected-source or accepted missing-information audit is claimed. Biologicalpanel/drug/timepoint comparisons remain variants of this preparation.

## Gene-expression library finishing

The Gene Expression workflow of the Multiome CG000338 Rev. B guide
separates fragmentation and end conditioning, adapter ligation,
index PCR, and their cleanups. The local host transcriptome branch
now shows these stages at guide scope and declares the study's
28/10/10/90 acquisition. Exact study guide revision, ordered stocks,
native primer contacts, and index members remain open.
[10x Multiome guide, GEX workflow](https://teichlab.github.io/scg_lib_structs/data/10X-Genomics/CG000338_ChromiumNextGEM_Multiome_ATAC_GEX_User_Guide_RevB.pdf#page=16)
[Defining article](https://pmc.ncbi.nlm.nih.gov/articles/PMC12859477/)

## Host chromatin library finishing

CAT-ATAC Supplemental Methods S1, step 7, delegates the host ATAC
library to the 10x Multiome protocol. In CG000338 Rev. B, steps 5.1
and 5.2 identify the ATAC SI-PCR Primer B, Sample Index N from Set A,
and Amp Mix. The guide then transfers the first size-selection
supernatant and recovers DNA from the second bead fraction. The graph
now shows these stages before the host chromatin library contributes
to the study pool. The exact study guide revision, primer sequences and
occupied PCR contacts remain open.
[10x Multiome guide, ATAC library construction](https://teichlab.github.io/scg_lib_structs/data/10X-Genomics/CG000338_ChromiumNextGEM_Multiome_ATAC_GEX_User_Guide_RevB.pdf#page=48)
[Published article and supplement](https://pmc.ncbi.nlm.nih.gov/articles/PMC12859477/)

### Pooled library acquisition

The pool itself supplies the ATAC and guide-readout NovaSeq X run at
151/8/24/151 cycles. It contains selected aliquots of the two library
classes, with unused stock tracked separately. The basis of the reported
5:1 mixing ratio, the exact sample-index choices and the full primer
contacts remain unresolved.
[Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12859477/)

## Native host gene-expression readout

The selected host readout uses the standard gene-expression library described in
STAR Methods. The paper reports programmed R1, i7, i5 and R2 cycles of
28, 10, 10 and 90. GEO identifies the reference example as K562 DMSO replicate
1 (GSM8780566). Its ENA experiment identifies the gene-expression run
SRR32265752 as paired on NovaSeq X. The exact SRA record contains two fixed
101-base stored fields. Separate index-read delivery and the exact correspondence
between reported cycles and stored fields remain open.

The internal R1, R2, cell barcode, UMI and index arrangement is marked inferred
from the manufacturer’s CG000338 Rev. B Appendix p. 80. The inferred layout
leaves the outer arms, study-specific index words and exact native molecular
contacts open. This preview follows the host expression route.

[Published article](https://pmc.ncbi.nlm.nih.gov/articles/PMC12859477/)
· [GEO sample GSM8780566](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8780566)
· [ENA run SRR32265752](https://www.ebi.ac.uk/ena/browser/view/SRR32265752)
· [Manufacturer guide CG000338 Rev. B](https://teichlab.github.io/scg_lib_structs/data/10X-Genomics/CG000338_ChromiumNextGEM_Multiome_ATAC_GEX_User_Guide_RevB.pdf#page=80)

## Independent host chromatin archive

The vehicle-treated K562 replicate 1 chromatin library, GSM8780558,
has its own NovaSeq X record SRR32265760. It stores three fixed fields
of 100, 24 and 100 bases. The exact SRA record supplies no field-role
specification. The paper's combined ATAC run specifies 151/8/24/151
cycles. The two records establish separate source and archive
observations, with no inferred correspondence between fields and
acquired cycles. [GEO sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8780558),
[Run metadata](https://www.ncbi.nlm.nih.gov/sra/SRR32265760)
