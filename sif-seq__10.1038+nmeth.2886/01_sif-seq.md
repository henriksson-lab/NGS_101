# SIF-seq — integrated reporter selection and DNA recovery

[Function-based identification of mammalian enhancers using site-specific integration](https://doi.org/10.1038/nmeth.2886), Dickel et al., NatureMethods11,566–571(2014). The published Nature Methods PDF (`nmeth.2886.pdf`, user browser download 2026-12-20, md5 eccbc388…) was read in the 2026-12-20 recovered-sources round: its Methods ("Constructing plasmid libraries", "Sorting", "PCR amplification of inserts and sequencing", "Data analysis") match the associated author manuscript PMC4008384/EMS57097 on every step modelled here (BAC shear, size selection, End-It, Klenow exo− dA-tailing, Y-adaptor ligation with 2 µM adaptors, AMPure 35 µl per 50 µl for hNANOG/mNanog, 5 x 50 µl Platinum Taq HF genomic PCRs, AMPure, PacBio RS). 🟢 The published article also prints the 0.4-µm strainer and 1% w/v saline; the literal wording is retained (no 40 µm repair). Nothing in the published text assigns SMRTbell finishing, sequencing primer, index or read length: the sentence is only "PCR amplicons were sequenced using a PacBio RS". Analysis: reads aligned with SMRT Portal RS_Resequencing.

Closed source set: published-main identity/access attempt; associated mainMethods113–145/Results82–86; published SpringerSI19 FigS1 actualp2, TableS2 actualp9 firstsixwholeoligoorders/roles, and technicalNote/vector-role discussionp10–12. This is two actual preparation originals plus a conservative failed published-identity slot. AMsupplement and ZIP20 were not inspected. Sources provide a real PacBioRS recovery endpoint, so this is an NGS assay with upstream construct building and FACS, not invented sequencing of a construction-only product.

🟢 Select the mNanog BAC library, RP24-73P7, assayed in undifferentiated E14Tg2a.4 male mouseES cells. The source uses insulated pSKB1-Venus-H19 for this library. The alternative mSall1/ultraconserved uninsulated vector and differentiatedcardiac/neural workflows are not merged. SourceSI notes both vectors share Hprt homology arms, Gateway site, minimalhsp68 promoter and VenusYFP; H19 adds an insulator near the Hprt promoter. A full H19 vector sequence is supplied in the SI, but full coordinates/Gateway recombination products/actual genomic integrations remain unassembled here rather than substituted with an inferred canonical vector.

🟢 ShearBAC DNA using sourceBioruptorXL orSonifierII450, select~1–1.6kb by agarose gel and QIAquickextract. End-Itend-repair/QIAquickPCRpurify; then50µlA-tail reaction with1×NEBuffer2/15UKlenowexo−/.2mMdATP,37°C30min, QIAquickpurify. Anneal equimolar HPLC-purified adaptor strands by95°C/slowcool. Ligate2µMcloningadaptors using NEBNextQuickLigationModule. The selected mNanog branch uses35µlAMPureXP per50µlligation to remove unligatedadaptors, rather than the alternative gel route. QubitDNAHS QC is an actual analytical allocation.

PublishedTableS2 wholeorders:

- Adaptor-attB1: `GGGGACAAGTTTGTACAAAAAAGCAGGCTCGCTCTTCCGATC*T`.
- Adaptor-attB2: `/5Phos/GATCGGAAGAGCGACCCAGCTTTCTTGTACAAAGTGGTCCCC`.
- attB1F: `GGGGACAAGTTTGTACAAAAAAGCAGGCT`.
- attB2R: `GGGGACCACTTTGTACAAGAAAGCTGGGT`.

🟢 `*` is a phosphorothioate bond immediately before adaptor-attB1's terminalT, not a blocked or extra nucleotide. Adaptor-attB2 has a source5′phosphate. 🟡 Literal whole orders give a14bp paired core, two28nt unpairedY arms and one3′T protrusion on attB1, compatible with source3′A-tailed DNA. The local Scene computes pairing. A source-derived completed-adaptor PCR reference preserves both complete arms around an unspecified BAC insert; its occupied context is inferred by default. Both primer landings are computed on that completed reference. Initial Y arms are not presumed already copied into duplex: a separate local view checks attB2R against the known B strand, while full first-cycle/two-primer initiation geometry remains unassembled. This is not a claim of complete ligation yield or a known genomic insert. Original adaptor PS/5P marks are not blindly propagated into newly synthesized PCR copies.

🟢 Select5–10ngofadaptedDNA for50µlPfuUltraII FusionHS PCR withattB1F/attB2R;95°C2min,20cycles95°C20s/65°C20s/72°C15s,72°C3min. Select1–1.6kb on1%agarose/QIAquickelute25µl. Useup100ngofPCRlibrary+200ngpDONR221+3µlBPClonaseII in15µl,RT~20h. Transferactual10of15µlBPmixture toLR with2µl150ng/µlpSKB1-Venus-H19+3µlLRClonaseII,RT~20h; remainingBPstock is separate. Transformactual1µlLRmixture into50µlTOP10electrocompetentE.coli;30minSOCrecovery, then500mlLB/200µg/mlampicillin37°C~12.5h. SourceplasmidMaxipurification, PmeIlinearization, phenol/chloroform/70%ethanol recovery andTris/EDTAresuspension precede ES transfection. Sourcekit/component inventories are real supplies with unassigned packaging unless an actual prepared enzyme mix is named.

🟢 Each library uses **ten actual transfections**, each~20µglinearizedDNA into1–1.5×10⁷EScells in.8mlHEPESbufferedsaline,250V/500µF. The graph allocates template **before** these distinct reactions; it does not relabel one completed transfection as ten replicates. HATselection begins24h later for3–10days, thenHTmedium for2days. Each selected cell population receives HT-supplemented medium before pooling. The same-library pool is then expanded on fresh plates, and the expanded population supplies the unsorted control and the cells for sorting. Intended single-copy Hprt targeting restores the deficient locus; exact recombination junctions, off-targets and per-cell copy distributions remain unassembled.

🟢 Remove an actual unsorted control aliquot before sorting. The sorting branch usesPBS/trypsin/pelleting/wash, source1%w/vsaline and the literal **0.4µmstrainer** wording; the executed strainer specification is unassigned, without a silent40µm replacement. FACS selects robustVenusYFP-expressing cells using separately prepared positive/negative controls for calibration. Reporter selection is a physical cell partition, distinct from downstream enrichment statistics. Unselected cells and unsorted input remain separate.

🟢 QIAampDNA Mini isolates genomicDNA independently from YFP-positive and unsorted populations. For each sample, perform **five actual50µlPlatinumTaqHF PCR reactions**, each withup100nggDNA andattB1F/attB2R. Programme94°C2min,30cycles94°C30s/55°C30s/68°C90s. Allocate DNA before the five reactions; pool their actual products, thenAMPurepurify. Whole integrated-template/Gateway scar geometry is not borrowed from a reference vector; these genomic-PCR geometries stay unassembled while exact source primers are preserved.

The source positively states PacBioRS sequencing of these amplicons. ExactSMRTbell/finishing chemistry, sequencing adapter modifications, index/read-primer landing, polymerase/loading doses and run lengths remain unassembled; no current PacBio kit is substituted. Actual template/library aliquots, untransferred stock, QC and loading contributions are separate. Input and selected libraries are not physically pooled without evidence. Statistical normalizedcoverage comparisons and enhancer calls are computational fates, not purification operations.

TableS2's `YFP_F` (`GAAGCGCGATCACATGGT`) and `YFP_R` (`CCATGCCGAGAGTGATCC`) are validationRT-PCR primers, not NGS recovery primers. Other validation-locus primers and experimental differentiation branches remain outside this selected model. No sequence/reagent absence or complete chemical/source audit is claimed.

## Local BAC end preparation and adaptor joins

The End-It kit specification establishes a selected blunt BAC duplex
with phosphorylated 5′ ends. The subsequent Klenow exo-minus treatment
supplies opposing 3′ dA overhangs. The graph shows one end aligned to
the Y-adaptor 3′ dT, then marks each covalent junction on the selected
product. The adaptor retains the phosphorothioate bond preceding the
terminal T and its two unpaired arms. The rest of the BAC sequence and
the distribution of joined products remain open.
[Associated manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC4008384/) ·
[Published Supplementary Table 2](https://doi.org/10.1038/nmeth.2886) ·
[Epicentre End-It catalogue, printed page 41](https://www.genetargetsolutions.com.au/wp-content/uploads/2014/06/Epicentre-Featured-Products-Catalogue.pdf#page=43)

The associated manuscript also separates trypsin release of the ES
cells from the following pelleting and PBS wash. The production graph
shows those boundaries before resuspension for sorting.
[Associated manuscript, Sorting](https://pmc.ncbi.nlm.nih.gov/articles/PMC4008384/)

## Genomic DNA recovery from sorted and unsorted cells

The associated manuscript names the QIAamp DNA Mini Kit for both populations.
The June 2012 handbook's cultured-cell procedure directs readers to the spin
protocol after preparing the cells and adding protease. The reference workup
now shows protease-assisted lysis, ethanol-assisted membrane loading,
separate AW1 and AW2 washes, and DNA elution. The load filtrate and wash
fractions leave each sample's DNA route separately. Each eluate feeds
the five PCR allocations for its own population. The study's handbook
revision, input amount, eluent and exact settings remain open.
[QIAGEN handbook, June 2012](https://ptacts.uspto.gov/ptacts/public-informations/petitions/1550143/download-documents?artifactId=uGAy1mb5oXS2g9nk5ICMCcrbXbWv-3F4kYgICrtMfuePqrlni20w3_E#page=51)


The selected and unsorted amplicon preparations enter separate PacBio RS sequencing handoffs after their unresolved historical finishing stage (PMC4008384, Methods JATS line 145). Loaded strand and adapter geometry remain unassigned.
