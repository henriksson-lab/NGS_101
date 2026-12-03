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
