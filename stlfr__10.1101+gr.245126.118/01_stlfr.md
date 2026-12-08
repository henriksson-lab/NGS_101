# stLFR — research notes

Defining source: Wang *et al.*, [10.1101/gr.245126.118](https://doi.org/10.1101/gr.245126.118).

## Sources and selected route

🟢 The original final article (PMC6499310, Results/Figure 1 and Methods) and Cheng *et al.* [10.1038/protex.2018.116](https://doi.org/10.1038/protex.2018.116), original October 2018 manuscript, describe two routes. The page selects the single-Transposon1T, 3′-branch-ligation route used for stLFR-1–3. It does not combine this with the two-transposon route used for stLFR-4.

The protocols.io import explicitly warns that its internal references may differ from the original. The original manuscript is attachment 5, the original assembly figure attachment 6, and Supplement_0.xlsx attachment 7. The workbook is also available as bioRxiv supplement `324392_324392-2.xlsx`; these copies are identical.

🟢 Original manuscript steps 61–81 (pp. 9–10) give capture/barcode ligation, Exonuclease I + III adapter digestion, SDS treatment, UDG + APE1 excess-capture-oligo digestion, ET SSB binding, 3′-branch ligation, then PCR1/PCR2. The Exonuclease I treatment of the separate two-transposon route is not added to the UDG/APE1 stage here.

🟢 The original workbook provides the common-bead, RNA bridge, transposon, PCR, branch, BGI readout and alternative Illumina oligos, with their modifications. Each of its three barcode sets contains 1,536 ten-base members. The page displays their architecture; the source workbook remains the authoritative member list. Its alternative Illumina PCR2 contains literal `[i5]`, with no index width assigned here.

🟢 The cited [3′-branch-ligation study](https://doi.org/10.1093/dnares/dsy037), Methods §2.1/§2.3 and Figure 1 caption, describes joining a blunt donor's 5′ phosphate to a recessed, nicked or gapped acceptor's 3′ hydroxyl without requiring complementary ends. Its Supplementary Table S1 contains its own test substrates and adapters. Those experimental oligos are not assigned to stLFR merely because the mechanism is shared.

## RNA-splinted co-barcode transfer

🟡 The ordered workbook prints the bead capture flank, RNA bridge and 5′-phosphorylated Transposon1T. Their local alignment puts 15 bead-flank bases and 28 transposon-tag bases opposite the bridge. The bead 3′ hydroxyl meets the tagged DNA 5′ phosphate at one nick. The seal view joins the same DNA strands and retains the RNA bridge in the drawing. The surrounding native genomic break geometry and later recovery of the RNA remain unassigned.

## Published PCR-programme difference (round 2026-10-17-breadth-first-19)

🟢 Final article Methods, "stLFR with 3′ branched adapter ligation" (PMC6499310 JATS line 212), gives Exonuclease I + III in TA buffer 10 min 37°C, 1% SDS stop/Tn5 removal, UDG + APE1 30 min 37°C, 300 pmol second adapter with 4000 U T4 ligase 2 h, and states that the PCR mix and conditions were the same as the two-transposon process (line 208: PfuCx, 400 pmol each primer, 10 min 72°C then 12 cycles). The article Methods does not mention the SSB binding step that the original manuscript step 74–75 includes; this is treated as an omission in the summary, not a conflict.

🟢 Original manuscript step 80 (p. 9) instead gives 95°C 3 min then 10–12 cycles of 95°C 10 s / 58°C 30 s / 72°C 2 min for the branch route; the 72°C 10 min first step appears only in two-transposon step 58. The page shows this published difference; the model selects neither programme nor a cycle count.

## Published common-primer variants

🟢 Original Supplement_0.pdf Figure 1 prints bead-common top `/52-Bio/AAAAAAAACCCGTAGCCATGTCGTTCTG`: eight A bases followed by `CCCGTAGCCATGTCGTTCTG`. Original Supplement_0.xlsx instead prints `/52-Bio/AAAAAAAAAATGTGAGCCAAGGAGTTG`: ten A bases followed by `TGTGAGCCAAGGAGTTG`, with matching PCR1 `TGTGAGCCAAGGAGTTG`.

The model uses the ordered workbook and its matching PCR1. The original manuscript pp. 5–6 (text lines 194–195) explicitly allows changes to the common-adapter PCR sequence for different sequencing technologies. Thus these are unresolved source variants, not a demonstrated publication error. The sources inspected do not establish which physical preparations used each common region. The difference is also shown on the public schematic.

## Barcode assignment and sequencing

🟢 Barcode assignment is statistical. The final article reports multiple long molecules per barcode and condition-dependent uniqueness; the original protocol likewise describes most beads capturing fewer than ten long molecules and gives its uniqueness estimate for a specified DNA/bead condition. Capture does not physically reject molecules merely because their barcode will be shared.

🟢 The original manuscript's demultiplexing section (text 356–368) specifies paired-end 100-base genomic sequencing and expects a 42-position barcode/common-adapter string appended to Read 1 in the demultiplexer input. That file convention leaves its physical cycle placement unassigned. The three ten-base codes are separated by two six-base linkers. The workbook separately labels the two-transposon and branch-route sequencing primers.

🟢 The [current author demultiplexer repository](https://github.com/stLFR/stLFR_read_demux), master README retrieved 2026-10-16, describes paired-end inputs with barcode appended to Read 2, plus 42- and 54-position variants; its examples use paired-end 54 and single-end 42RC scripts. This is a versioned processing declaration, not proof that the legacy protocol's physical readout should be relabelled. The page preserves both scopes.

## Model limits and remaining source review

🟡 The graph follows the selected published reactions and renders all declared waste products. Its reported adapter ends do not establish a complete base-resolved capture/branch junction. The washed branch-ligation population feeds PCR with one checked PCR2 contact. The complete genomic-to-branch-adapter junction remains open. A source-primer-derived partial daughter reference is distinct from retained original molecules. Circularization is a bounded native-source step, followed by a separate DNB-extension step; neither a complete circular assembly nor its native priming chemistry is assigned.

The final article cites [Drmanac 2010](https://doi.org/10.1126/science.1181498) for circularization. Its [supporting methods](https://arep.med.harvard.edu/Drmanac_som_2009.pdf), §1 pp. 4–5, separate strand selection, circle closure, removal of uncircularized DNA, and nanoball generation. The precursor describes a distinct adapter architecture. The strand selection method and exact closure and DNB priming reagents for the stLFR BGISEQ-500 branch remain unassigned.


## Bounded native migration (2026-10-18, batch07)

Inspected 3 originals: Published PMC6499310 Methods193–214; original Cheng2018 ProtocolExchange manuscript attachment5 pp9–10, steps61–81/text317–365 and demultiplexing; genuine original ordered workbook 324392_324392-2.xlsx Commonadapter/Transposon/Branch/PCR rows and barcode architecture. Mandatory bundle scraper reviewed.

Replaced shared factory with local native graph. Separate DNA/dU transposon donor, RNA bridge and bead populations; source BranchB terminal ddG contributes its physical G without inventing a copied internal base. Capture/ligation, washes, Exo/SDS, UDG/APE1, ETSSB, branch ligation and actual washed PCR precursor are explicit. Hydrolysis products retain unresolved fate separately from physical wash waste. Primer-derived daughter reference loses original biotin/A10 prefix; circle and DNB chemistry remain bounded. Published PCR programme discrepancy retained; historical Figure1/common-adapter and author-demultiplexer variant scope is not newly reread.

Deferred: Drmanac2010 circularization precursor and complete native circle/DNB priming geometry; Full barcode/genomic branch junction and platform-native sequencing primer geometry; historical Figure1 and current repository variants not freshly reread. This capped pass does not establish complete review or source-wide absence.

## Independent implementation correction (2026-10-18)

Reviewed source selected3-prime branch route, TransposonB DNA/dU versus RNAbridge, physical BranchB11nt+terminalddG geometry, actual washedbranch PCR template and original/blocked-strand fates. Corrected physical readout representation: unknown native circle and DNB stages now retain all three structured barcode identities without assigning native strand/repeat positions or multiplicity. DNB is not represented by the readout-reference duplex. The source42position barcode architecture remains a separately labelled single-string reference panel. No source-original rereading or biological gap-filling was done.

## PCR primer orientation on the selected lineage

The covalent BranchT terminus contains the complete complement of PCR2. After denaturation, PCR2 can bind that strand and extend toward its bead-linked end. On a complementary daughter that reaches the bead-side common region, PCR1 can bind and generate the illustrated amplicon strand. The model computes both footprints and the copied interval from the source branch strand and workbook primers. This conditional lineage places BranchB’s ddG outside the copied strand and leaves genomic break geometry, the actual initial cycle sequence, and product yield open. [Published stLFR Methods](https://doi.org/10.1101/gr.245126.118), [branch ligation original](https://doi.org/10.1093/dnares/dsy037)

Wang et al. (Results, “stLFR library process”) place single-stranded circles
upstream of solution-phase DNA nanoballs and loading onto patterned
nanoarrays. The directly cited Drmanac et al. original (p. 80) identifies
rolling-circle replication as the nanoball-generation mechanism. The graph
now separates replication and array loading. The older paper describes a
different adapter workflow, so the stLFR-specific strand selection,
circularization junction and occupied priming sites remain unresolved.
[Drmanac et al., Science (2010)](https://www.genome.gov/Pages/About/NACHGR/May2010DirectorsDocs/Complete_Genomics_Science.pdf)
