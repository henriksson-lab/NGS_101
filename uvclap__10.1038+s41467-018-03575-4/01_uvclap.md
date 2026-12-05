# uvCLAP: source-qualified private model

Maticzka, Ilik, Aktas, Backofen and Akhtar (2018), **uvCLAP is a fast and non-radioactive method to identify in vivo targets of RNA-binding proteins**, Nature Communications9,1142. [Defining method article](https://doi.org/10.1038/s41467-018-03575-4).

Positive preparation: stringent tagged-protein tandem affinity purification replaces antibody-specific isolation/membrane selection; adapter-tagged RNA is copied with barcoded RT primers, relevant cDNAs are pooled before gel fractionation, circularized, restriction-linearized and jointly amplified. This combination differs from merely changing a CLIP target or computational normalization. Earlier2017roX2 experiments cited in this article used uvCLAP; they do not create a second counted method or permission to import an unreviewed recipe.

Two originals inspected: final published PMC5861125 Results45–53/Methods171 and183–201; publishedSI/MOESM1 FigS1 originalPDFp2 and Table7originalp12, both rendered. MainXML/PDF describe the same original; source-text primer hits were followed to main187. Scraper reports5candidate hits/3files, including the same published main in two formats and Table7's concatenated tags. It is not evidence that other oligos are unpublished. Other figures, tables, peer-review material, linked studies and vendor protocols remain unreviewed. No directly linked original was chased in this pass.

🟢 The selected human-cell path begins with a source tagged RBP, whose upstream cell-line construction is unassembled. Main171 prints UV-C~254nm with **0.15mJ/cm²**; the model retains that unit rather than substituting0.15J/cm². Source harvest/pellet/snap-freeze/thaw and0.5mlHislysis/mildsonication precede HisTagDynabead10min capture. Imidazole250mM releases material before MyONEC1streptavidin capture and stringentSDS/NaCl/LiDS/LiCl washes. FLAG capture1h/peptide-elution is an alternative path, not silently mixed into the selected His path. Biotin is on the tagged protein, not a molecular DNA barcode.

🟢 NDB/TURBODNase/RNaseI37°C3min followed by immediate cooling trims RNA. T4PNK in MESpH6.0/NaCl/MgCl₂/Tween/RNasin treats cyclic-phosphate ends37°C20min. FigS1 explicitly names pre-adenylated3′linkers; main names T4RNAligase1. The regional view shows a ligation-competent RNA 3′ hydroxyl, the linker’s activated 5′ end and the resulting junction. The linker sequence and full product population remain unresolved. Excess-adapter washing precedes proteinaseKrelease and ZymoDNA CleanandConcentrator purification. Complete free/partly processed RNA and reagent classes remain unresolved in the mixture; a wash is not a perfect background classifier.

🟢 SSIII/barcodedRT produces cDNA. Relevant condition/replicate/control cDNAs physically pool before6percent/6MureaPAA size fractionation. CircLigase circularization and restriction linearization precede joint PCR. Exact circle/RT/linker/cut-site geometry, enzyme identity for restriction, PCRcycles/catalyst, fraction/run assignments and complete final library remain unassembled. Paired-end sequencing is the declared default; no exact cycle count is inferred from genomic analysis. Background peak rejection and UMI deduplication are computational, not chemical destruction of template DNA.

🟢 Three tagging levels are distinct. Main183–193: custom5′condition tags, semi-random3′replicate patterns, and ScriptSeqPCRindexes identifying size fractions. The first source Table7condition tag is `AGTCA`; source pattern is `NNN[T1T2T3T4T5]NN`. The two separated random blocks are one logical UMI group with distinct segment identities. Replicate patterns `DRYYR` and `DYRRY` specify replicate classes, while variation within a class also increases molecule discrimination. The local `TagLayout.replicate_meanings` declares both meanings; complete shared read-span/rendering support for overlapping meanings is not claimed. Caller-selected prototype windows default to inferred and never assign an actual specimen or complete oligo.

Whole publishedPCRpatterns,5′→3′:

- Forward: `AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT`.
- Indexed reverse: `CAAGCAGAAGACGGCATACGAGATNNNNNNGTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT`.

The model imports canonical Illumina bodies and marks the six-positionPCRsampleindex placeholder as a fixed sample identifier whose actual value is unassigned, not a UMI. Main187's line-wrap spaces were removed for comparison, not interpreted as extra bases. Source-verifiedPCRpatterns alone do not establish RT/circle/PCR landing geometry. The single displayed condition-tag prototype likewise does not complete the full barcode/UMI/read plan.

The private graph preserves actual captured/unbound/matrix/gel fractions and source joint pooling. Source details beyond the selected outline, the full original-linked methods/vendor inventory and exact operational oligos remain ordinary unreviewed targets, not confirmed absent disclosures. No public schematic, complete-source review or two-reader absence claim is made.

## Joint PCR precursor and product

🟡 The PCR input shows a representative strand from the source restriction-
linearized cDNA. Native primer footprints remain open. The product shows the
ScriptSeq primer-derived ends and six-position PCR sample index, with the
intervening cDNA and native primer overlaps left symbolic.

The related roX2 study identifies CircLigase II and BamHI for its Drosophila
MLE libraries. The uvCLAP article describes restriction linearization for the
represented human preparation without naming the enzyme in that Methods
section. The model leaves the human enzyme and opening site open. No
Drosophila restriction geometry is assigned to the human route.
[uvCLAP article](https://doi.org/10.1038/s41467-018-03575-4)
[Related roX2 Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC5710142/)

### Representative inline tags and paired reads

The PCR product now shows the two parts of the five-base UMI
flanking a five-base condition tag. The other end includes the
five-base replicate tag, whose within-family variation also
contributes to molecular identity. This arrangement follows
the article's barcode design and mate-specific trimming description.
The example leaves actual tag combinations, index acquisition,
sequencing-primer contacts and run lengths open.
[Published barcode and read-processing Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC5861125/)

## cDNA circle closure

The published human Methods and Supplementary Figure 1 place CircLigase after the denaturing cDNA gel and before restriction linearization. The private model follows one circle-competent cDNA class whose ends are compatible with the CircLigase requirement for a 5′ monophosphate and 3′ hydroxyl. Their covalent closure remains part of the reaction mixture. How the study installed those ends, the exact sequences at the closure and the human restriction opening remain unresolved. [Published uvCLAP Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC5861125/) · [Period CircLigase manual, p. 2](https://biosearchtech.a.bigcontent.io/v1/static/manual_NXGENZ-002_circligase-ssdna-ligase#page=2)

### Pooled cDNA gel recovery

The published human uvCLAP procedure places the mixed RT products
on a denaturing gel with 6% polyacrylamide and 6 M urea. The model
now distinguishes selection of the pooled cDNA fractions from
recovery into the CircLigase reaction. The native fragment ranges,
gel extraction conditions and circle junction remain unassigned.
[Published human uvCLAP Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC5861125/)
