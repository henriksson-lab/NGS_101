# SMAdd-seq

[Published defining article](https://doi.org/10.1093/nar/gkaf671), *SMAdd-seq: probing chromatin accessibility with small molecule DNA intercalation and nanopore sequencing* (2025).

🟢 Two originals read: publishedPMC12276009 Methods84–98/Fig1 and publishedSI FigS1/S2 captions. Mandatory scraper run (one low-scoring figure sequence, not adopted as a library oligo). Unread table workbooks remain uninspected, not missing chemistry evidence. No preprint or whole historical ONT recipe inheritance.

## Source-specific preparation

🟢 Nuclei and spheroplasts are source branches of one method, not new methods. Upstream preparation is delegated to source reference30 and is outside this partial graph. Spheroplasts from250ml log culture are washed twice in TMSorbitol and resuspended500µl; add50µl10mMangelicin in490µlbuffer, incubate5minRT. Source declares500µM final. Literal volumes instead total{{= chem.TOTAL_UL }}µl and calculate {{= chem.LITERAL_CALCULATED_UM }}µM; retain both source statements, without silently repairing volumes/concentration. Select three250µl wells; untransferred nominal{{= chem.UNTRANSFERRED_UL }}µl remains unassigned. Nuclei branch pools two~5×10^8 aliquots, resuspends400µlTM, adds40µl10mMangelicin in360µlTM, selects three250µl wells and leaves nominal50µl untransferred.

🟢 Place wells on ice/water; seven5min365nmUVA exposures alternate with5min dark ice/water incubations. Angelicin contributes a physical covalent tag, not just a buffer condition. Accessible thymine-adduct distributions remain populations, not guaranteed base-specific conversion. SI FigS2 reports minor crosslink sideclasses; no assertion of pure monoadducts or perfect accessibility specificity.

🟢 Pool actual threewell contents and source100µlbuffer wash recovery (per-well allocation unassembled). NEBMonarchHMWTissueT3060L extraction uses widebore tips. Actual Qubit BroadRange andTapeStationQC aliquots remain separate from retained DNA stock. Select3–4µg for historicalONT SQK-LSK110/R9.4.1(FLO-MIN106); exact internal ligation ends/stock formulation unassembled. Select approximately1.5µg finishedlibrary forMinION24h, MUXscan6h, retaining untransferred stocks. No equimolar library pool is inferred.

🟢 Purified~6µgHMWDNA angelicin/UV and ethanol/UV controls train NEMO; these are distinct controlpreparations, not the selected nuclei/spheroplast input. Computationalbasecalling/NEMO/kmer/filtering is not physical DNA cleanup. Exact downstream ONT kit/capture geometry remains unassembled, not confirmed absent.

## SQK-LSK110 library handoff, 3 December 2026

The named genomic DNA kit guide supports a representative end-prepared dA-tailed duplex followed by Adapter Mix F ligation and bead cleanup. The graphic footprints are inferred for the study’s selected DNA aliquot. The exact study revision, optional preligation cleanup, wash-buffer choice and adapter junction remain open. No vendor example loading amount is assigned to the study. [Oxford Nanopore genomic DNA guide](https://nanoporetech.com/document/genomic-dna-by-ligation-sqk-lsk110/)

## HMW extraction-to-QC handoff

The published Methods identify Monarch T3060L for extracting DNA from
irradiated yeast spheroplasts and report wide-bore handling before Qubit
and TapeStation sampling. The T3060 vendor manual's yeast workflow,
“Part 3 HMW gDNA Binding and Elution,” supports a representative
capture-and-wash step on glass beads and a separate eluate recovery.
The model carries the eluate into QC and separately tracks removed
capture, wash and bead material. The paper does not identify the manual
revision or the upstream lysis and clarification settings. The model
starts with the paper's irradiated spheroplasts and leaves the exact
extraction settings, recovery and nanopore adapter geometry open.
[Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12276009/)
[Monarch T3060 manual, yeast route](https://www.neb.com/en-us/-/media/nebus/files/manuals/manualt3060.pdf?rev=667e1391e07b4684a8ca19682aac7c5d#page=25)


## Spheroplast archive layout

The submission alias for SRX28217673 identifies the aligned yeast spheroplast library. Its run SRR32943364 is recorded as single-read MinION and is distinct from the aligned nuclei replicates. This record supports sample identity and layout. Its archive files were not sampled. [ENA experiment](https://www.ebi.ac.uk/ena/browser/view/SRX28217673)

## Sequenced molecules and the signal measurement

The source reports T3060L HMW extraction. The NEB yeast comparator
supports the lysis, glass-bead capture and elution order. The exact
native revision and study settings remain open. The SQK-LSK110 readout
draws the paired DNA interior and an inferred adapter-bearing end, with
its physical junction unresolved. Neither unknown region supplies a
known sequence interval for publication.

The nucleotide read aligns to yeast. Nanopore current supplies the
signal from which the assay infers modification and accessibility.
Original SRX28217673 describes the aligned BAM for SRR32943364. Its
single populated stored field has variable length with mean 11,177.65
bases. The archive description refers to recovery from two wells. The
published spheroplast preparation uses three. [Exact run](https://www.ncbi.nlm.nih.gov/sra/SRR32943364)

## ONT adapter strands from the adapter-disclosure report, 2026-12-20

🟡 The SQK-LSK110 AMX-F adapter is drawn with the `CCTGT` start of ONT's Dorado LSK110 template (class b) and the 27-nt partner printed as the Kit 14 Ligation Adapter bottom strand in CHTD_500 rev AV section 15 (class a), assumed unchanged since LSK110 and marked inferred. Applied to the adapter stock state (disabled page).

🔴 Still not published by ONT (class e): the motor protein and its loading, the leader and spacers 5′ of the drawn start, any modifications, and the partner strand's 3′ continuation or tether contact. The WO2018060740 SK007 patent adapter (class c) is not drawn as kit sequence. Evidence and locators: `ref/concepts/ont_adapter_disclosure.md`.
