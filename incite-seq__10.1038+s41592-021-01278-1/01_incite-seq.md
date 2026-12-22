# inCITE-seq: intranuclear protein/RNA preparation

Chung et al., *Joint single-cell measurements of nuclear proteins and RNA in vivo*, DOI10.1038/s41592-021-01278-1(2021). Current selected recipe is associatedNIHMS1745895/PMC8532076.1; full final-body equivalence is unverified. PublishedMOESM1 is a reporting summary, not an oligo table, and is recorded as such after inspection.

🟢 Main173–209 establishes intranuclear fixed/permeabilized antibody-DNA staining with optimized dextran-sulfate blocking and simultaneous nucleus hashing before historical10X3primev3 RNA/antibody-tag capture. This is a preparation adaptation beyond changing a protein panel: surface-only CITE handling is not substituted. Antibodies are sourceTotalSeq-Aformat; whole molecular conjugate/primer/index/barcode orderings remain unassembled, not source-absent.

🟢 EZnucleus extraction uses2mllysis/douncing24A+24B, additional3mllysis,5minice/pellet500g5min4°C, repeat5mllysis/ice/pellet, then1mlPBS/Mg/RNaseinhibitor and35umfilter. Source3ml1.33%FA-NT is added to1mlnuclei,10min4°C;3ul1Mglycine and20umfilter precede850gpelleting.500uloptimizedblockingbuffer15min4°C is followed by200ulstainingbuffer1h4°C. Source1%BSA/FcX carrier/blocking components belong to those actual buffer additions; they are not silently omitted or added twice. Two PBST/RNaseinhibitor washes precede sequencing; secondary fluorophore/DAPI validation is a separate branch.

🟢 Simultaneous reverse-crosslinking/RNA RT and DNA-tag copying occur in sourceGEM workflow53°C45min→85°C5min. AMP mix includes HTOadditive0.1uM and ADTadditive0.2uM.0.6xSPRI split physically retains WTA on beads and antibody-tag products in supernatant. WTA is eluted40ul;10ul selected for historicalGEX construction, remaining30ul retained. Supernatant1.4xcleanup yields24ul; separate6ul aliquots enterHTO andADT indexPCRs, with12ul remainder. Each uses sourceNEBNext2xMastermix,21cycles and2.0xcleanup/elution20ul. No whole contemporary10X or CITE constructor is imported.

🟢 GEX/ADT/HTOlibraries receive Qubit/TapeStationQC, then selected-library pools are sequenced onNextSeq500 with sourceR1:28/I1:8/R2:55. The source75cyclekit descriptor is not forced into a new cycle mask. Full oligos, sourcebarcodevalues and primer landings remain unassembled. No source absence/full chemistry validation or public schematic readiness is claimed.

Sources inspected: associated `s41592-021-01278-1_PMC8532076.xml` selectedMethods173–209 and declaredTotalSeq-Aformat197; published `s41592-021-01278-1_41592_2021_1278_MOESM1_ESM.pdf` reporting-summary identity/antibody/study scope only. Historical10X/vendor/nucleus-hashing predecessor references remain ordinary unreviewed.

## Selected source scope

- s41592-021-01278-1_PMC8532076.xml: AssociatedNIHMS1745895identity; selectedMethods173–209, TotalSeq-Aformat197, directnuclearstaining/capture/physicallibraryfractions.
- s41592-021-01278-1_41592_2021_1278_MOESM1_ESM.pdf: Published reporting-summary identity/study/antibody/flowcytometryscope. Verified reportingsummary, NOTan oligotable or central chemistryrecipe.
- s41592-021-01278-1.html: Published finalNatureidentity/abstract/EDcaptions read; actualfullMethods notexposed: subscriptionpreview.

Capped positive/component review only; ordinary unread references and unavailable sources do not establish source absence.

## HTO and ADT indexing review, 3 December 2026

The author-hosted version of record confirms two 6 µl aliquots from the 24 µl tag preparation. They enter separate PCRs with modality-specific index primer mixes and NEBNext M0541L. The graph types both reactions as PCR and keeps their precursor footprints and primer orders open. [Published Methods](https://static1.squarespace.com/static/652ddea794883939116cbf3c/t/652df744f4bc4b6dfbfae416/1697511251521/inCITE_paper.pdf)

## Gene expression library finishing

The associated publication Methods assign a 10 µl aliquot of the
40 µl WTA eluate to standard Chromium Single Cell 3′ v3 gene
expression finishing. The private RNA model represents host cDNA
from the reported HeLa nuclear preparation. The historical
CG000183 Rev A guide, steps 3.1–3.6, separates the
fragmentation/end-conditioning reaction and double-sided size
selection, adaptor ligation, post-ligation cleanup, sample-index PCR,
and the final double-sided cleanup. These operations are now shown
separately. The reported sequencing endpoint acquires R1, I1 and R2
at 28, 8 and 55 cycles, respectively.

The guide establishes the kit-family operations. The exact study
revision, adaptor orderings, selected i7 member, and molecular
primer contacts remain open. The HTO and ADT fractions still enter
their separate, source-specified PCRs.
[Associated article, inCITE-seq Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC8532076/)
· [10x Chromium v3 guide, CG000183 Rev A](https://raw.githubusercontent.com/Teichlab/scg_lib_structs/master/data/10X-Genomics/CG000183_ChromiumSingleCell3__v3_UG_Rev-A.pdf)

## Reference indexing contacts

The final author-hosted version of record (Methods, p. 11) confirms
the 10 µl HeLa WTA aliquot, standard Chromium 3′ v3 gene-expression
library finishing, and recovery in 30 µl of elution buffer. The
CG000183 Rev A Appendix (pp. 54–55) gives the bead-derived arm,
ligation product and partial Read 1 and Read 2 regions of the
indexing primers. The model checks both opposed contacts on a
conditional Rev A gene-expression duplex. The study does not
name that exact revision, index member or occupied primer
contacts, so the actual precursor retains its unresolved
geometry. These reference contacts apply to gene expression
only. No reads were sampled.
[Published GEX Methods](https://static1.squarespace.com/static/652ddea794883939116cbf3c/t/652df744f4bc4b6dfbfae416/1697511251521/inCITE_paper.pdf#page=11)

## Published HeLa library handoffs

The typeset article's Methods confirm that the selected HeLa
preparation used Chromium 3′ v3. After cDNA amplification, the
SPRIselect split retains the whole-transcriptome fraction on the
beads and the tag-derived fraction in the supernatant. The gene
expression, HTO and ADT libraries follow separate paths before
pooling. The recovered article supports those process stages and
the reported NextSeq schedule of 28/8/55. The nearby v3.1 protocol
is the separate mouse snRNA-seq comparison.

The private view shows the guide-qualified gene expression library
with its nucleus barcode, UMI and sample index. Exact study guide
revision, antibody-tag orders and complete native ligation, PCR and
feature read contacts remain open.
[Published article](https://doi.org/10.1038/s41592-021-01278-1)

## Tag libraries and disabled-protocol review (2026-12-21)

inCITE-seq names only "a unique HTO or ADT index primer mix" (published Methods, author-hosted version of record, p. 11) and cites ref. 39 for nucleus hashing. That method (Gaublomme et al. 2019, [PMC6606589](https://pmc.ncbi.nlm.nih.gov/articles/PMC6606589/)) prints 🟢 the hashtag oligo handle `GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT` with a 15-base barcode and poly(A) (MOESM8), the HTO additive `GTGACTGGAGTTCAGACGTGTGC*T*C`, D701 `CAAGCAGAAGACGGCATACGAGATCGAGTAATGTGACTGGAGTTCAGACGTGT*G*C` and SI PCR `AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGC*T*C` (Supplementary Methods), and lists the TotalSeq-A hashtags 0455 `ATGATGAACAGCCAG` and 0456 `CTCGAACGCTTATCG`, matching BioLegend 682213/682215. The p65 antibody is a custom TotalSeq-A conjugate; its handle `CCTTGGCACCCGAGAATTCCA` and the RPI arm come from the CITE-seq supplementary protocol (ref. 13). The page now draws 🟡 inferred hashtag and antibody-tag libraries (SI-PCR with D7xx or RPI-x) with exact PCR contacts on the bead-copied tag cDNA, and the standard 10x v3 SI and i7 primers for gene expression (2026-12-20 vendor rule). Still open 🔴: the p65 barcode, every index member, and the primers that read the ADT RPI arm (Index 1 and Read 2 for that class). The bead T30VN is drawn as priming at the tag's B/poly(A) junction.
