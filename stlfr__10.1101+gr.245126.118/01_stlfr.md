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

🟡 The graph follows the selected published reactions and renders all declared waste products. Its reported adapter ends do not establish a complete base-resolved capture/branch junction. The washed branch-ligation population feeds PCR with one checked PCR2 contact. The complete genomic-to-branch-adapter junction remains open. A source-primer-derived partial daughter reference is distinct from retained original molecules. The DNB diagram carries a candidate copy of the workbook-derived core. The full circular seam, retained strand and occupied native priming sites remain unassigned.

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
draws the reported single-stranded circle before replication and array
loading. Its marked closure and corresponding repeat junction have
unassigned sequence and length. The historical adapter workflow leaves
stLFR-specific strand selection and occupied priming sites open.
[Drmanac et al., Science (2010)](https://www.genome.gov/Pages/About/NACHGR/May2010DirectorsDocs/Complete_Genomics_Science.pdf)


## Native BGISEQ-500 candidate read contacts

The 2018 workbook's common and branch sequences support two compatible
contacts on a complementary copy of the modeled PCR1-oriented daughter.
The full 39-base BGI Read 2 primer matches the transferred arm. The
3′ 23 bases of the BGI co-barcode primer match the contiguous PCR1 and
first barcode flank. Its 5′ 11 bases remain unplaced. The three
ten-base bead code intervals and two six-base linkers are carried into
the candidate repeat. The reported string in a demultiplexing file is
described separately from the physical molecular view.

The two workbook oligos labeled BGI MDA primers have full complementary
matches on the PCR1-oriented strand within the transferred-arm and
capture-tag region. This makes complementary-strand resynthesis a
compatible candidate without resolving the loaded strand, closure
or which oligos occupied the study's DNB. The branch-specific
`R1 Seq Primer Gap` does not match the assembled PCR daughter or the
bare end-to-end circle of either polarity. Its 3′ subregion is the
basewise complement of PCR2 in printed order. A matching form of the
junction or a different loaded reader requires original evidence.
The model preserves the printed order and leaves Read 1 entry open.
[Cheng et al. original oligo workbook](https://www.biorxiv.org/highwire/filestream/99369/field_highwire_adjunct_files/1/324392-2.xlsx)

The MGI BGISEQ-500RS High-throughput Sequencing Set (stLFR), manual A0
and kit V1.0, pp. 3, 5–7 and 9, specifies two 100-base template reads
and a separate 42-base barcode length for a 242-cycle commercial
recipe. It names instrument-stage MDA reagents as well as reagents for
making DNBs in solution. Its preparation and recipe are a period
comparator. Wang et al. Supplemental Table S2 reports 254 total cycles
for stLFR-1–4, so the exact allocation beyond the two genomic outputs
remains unassigned for the 2019 study. The manual's indexed PDF was
read. The listed direct vendor URLs return HTTP 404 and the public
web archive has no capture of these locators.
[MGI sequencing-set original](https://en.mgi-tech.com/Uploads/Temp/file/20191231/5e0b086c38d24.pdf) · [Wang et al. Results and Table S2](https://doi.org/10.1101/gr.245126.118)

## Archived stLFR-1 and stLFR-3 short-insert pairs

The first 2 MiB of each submitted mate yielded 25,869 matched pairs from
stLFR-1 and 22,021 matched pairs from stLFR-3. Both mates have 100 calls.
The split-read headers encode numeric barcode tuples. The 42-base field
described for the demultiplexer is absent from the called inserts in this
subset. The exact instrument cycle layout remains open.
[ENA original submitted runs](https://www.ebi.ac.uk/ena/browser/view/PRJEB27414)

Exact ENA run records list two submitted `split_read` FASTQ files for
each preparation. The linked stLFR-3 experiment (ERX2768246) identifies
the 3′ branch-ligation library on BGISEQ-500 and records `NOMINAL_LENGTH=264`
in the paired library descriptor. The descriptor supplies no cycles or
preprocessing recipe. The stLFR-1 run record carries missing count
sentinels. The stLFR-3 run reports 117,375,657,200 bases and 1,173,756,572
spots, a 100-base aggregate ratio. The paired files and the two 100-base
mates observed in the earlier sample are reported separately from those
aggregate counts. No read contents were newly sampled.
[stLFR-1 run](https://www.ebi.ac.uk/ena/browser/api/xml/ERR2755195) · [stLFR-3 run](https://www.ebi.ac.uk/ena/browser/api/xml/ERR2755200) · [stLFR-3 experiment](https://www.ebi.ac.uk/ena/browser/api/xml/ERX2768246)

At Q20, 592 and 502 Read 1 records contain the full reverse complement of
the workbook Read 2 arm. Of those, 42 and 37 call all 34 following
bases predicted by the transferred tag and capture flank. In 550 and 438
matched pairs, Read 2 begins with the exact reverse complement of the
Read 1 interval that precedes the adapter signal. This supports the two
observed directions through the insert.

At that reciprocal insert boundary, 370 and 308 pairs carry
`TCTGCTGAGTCGAGAACGTCTC` followed immediately by the 23-base workbook
common segment. A subset also calls `CGACGGCCACGAAGC` beyond the common
segment. That continuation does not match the ordered set of first bead
codes. The 22-base interval includes the 11-base workbook co-barcode
primer prefix and an additional intervening C. The native stock or
instrument-stage copying that produced this interval stays unassigned.
The physical closure, the occupied Read 1 contact and the location of
index cycles still require source evidence.

The three published BGISEQ-500 platform studies describe distinct
libraries. Huang et al.’s published correction and dated documents
distinguish rolling-circle amplification for nanoball formation from
the earlier library PCR. Their conventional prep can explain the broad
platform route, while the stLFR workbook and the archived pairs supply
the technical intervals shown for this preparation.
[Huang et al. erratum](https://doi.org/10.1093/gigascience/giy144) ·
[BGISEQ-500 sequencing original](https://doi.org/10.17504/protocols.io.pq7dmzn) ·
[BGISEQ-500 WGS preparation original](https://doi.org/10.17504/protocols.io.ps5dng6)

## Inventor disclosure and cycle-count comparisons

The published EPO patent EP3790967B1 identifies NA12878 stLFR-1 to
stLFR-3 as the branch-ligated preparations in §1.2. Table 6 independently
prints the workbook’s BGISEQ-500 Read 2, co-barcode and MDA primer
orders, plus the 3′-branch Read 1 Gap order. The latter still leaves
the native occupied Read 1 register open. The observed 22-base
read-through interval shares the co-barcode primer’s 5′ eleven-base
sequence. The remaining bases and the extra C at the join leave its
physical origin unassigned.

Wang et al. describe a branch-adapter option that places a separate
sample barcode next to genomic DNA. The inventor report, paragraphs
0022 and 0052, places that optional insertion between the 5′ phosphate
and printed BranchT sequence. The selected workbook BranchT order has no
such insertion, and the archive metadata leaves its use in these runs open.
The recurrent 22-base Read 2 read-through occurs next to the bead-common
arm, at the opposite end of the insert in the model.
[Paper Results](https://doi.org/10.1101/gr.245126.118) ·
[Inventor report](https://patentimages.storage.googleapis.com/92/c5/98/0534aaf8e394b9/EP3790967B1.pdf)

The patent’s §3.4 describes a 42-base FASTQ input field appended to
Read 1. Its software assigns three numeric barcode IDs to the read
header. This corroborates the input/output format distinction in the
study records. It leaves the instrument’s read order and cycle mask
open. The related post-PCR bead cleanup is now visible before the
purified amplicon enters circularization.
[EPO patent, §§1.2 and 3.4, Table 6](https://patentimages.storage.googleapis.com/92/c5/98/0534aaf8e394b9/EP3790967B1.pdf)

MGI’s September 2025 T7RS instructions, SOP-013-B01-080 v10.0,
Table 1, total 254 cycles for their commercial stLFR PE100 recipe.
The table gives one calibration cycle per 100-base mate, a 42-base
barcode read, and a 10-base dual-barcode read. This documents how
the same total can arise on a later instrument. Neither it nor the
commercial BGISEQ-500RS recipe assigns Wang et al.’s actual BGISEQ-500
cycle mask.
[MGI T7RS instructions, printed p. 2](https://global-mgitech.com/wp-content/uploads/Documents/SOP-013-B01-080-10.0-DNBSEQ-T7RS-High-throughput-Sequencing-Set-Instructions-For-Use-1.pdf#page=11)

## PCR-product recovery and the commercial preparation

Cheng’s original step 81 directs the branch-ligated preparation back
to steps 59–60. The 20 ng portion taken for the gel assay is a
separate analytical sample. The remaining amplified product proceeds
to preparative bead cleanup and then sequencing-library finishing.
[Cheng et al., original manuscript](https://content.protocols.io/files/szaycicn7.pdf)

The MGI human stLFR Library Prep Kit manual A0, kit V1.0, identifies
product #1000005622 and pairs its cleaned library with either BGISEQ-500RS
sequencing set #1000011543 or MGISEQ-2000RS set #1000011545. It describes
on-bead PCR and supernatant recovery in §3.8, bead purification in §3.9,
and compatible sequencing sets in §4.1. The commercial guide uses a
different PCR program and names packaged stocks. It supplies no primer
register, circle seam, or run mask for the original HG001 study.
[MGI A0 original, distributor copy](https://shop.helicon.ru/upload/pdf/MGI-stLFR-%D0%BC%D0%B0%D0%BD%D1%83%D0%B0%D0%BB.pdf)

## Matching the original CNSA and ENA deposits

The authors’ public CNSA project CNP0000066 was released on 1 July 2018
and cross-references PRJEB27414. Its experiment table identifies
NA12878 stLFR-1 as CNX0005843/CNR0006054 and stLFR-3 as
CNX0005848/CNR0006059. Both are paired BGISEQ-500 libraries. Each of
the four split-read mate files has the same name and MD5 as its ENA
submission under ERR2755195 or ERR2755200. The CNSA table also describes
separate aligned BAM records. Its FASTQ records specify neither a third
index file nor an acquisition-cycle mask. The matched original FASTQs
have already passed through the split-read workflow and cannot provide
a second acquisition record. Native adapter register and circle closure
remain open. [CNSA original project](https://db.genomics.cn/cnsa/ajax/project/public_view/?q=CNP0000066) ·
[CNSA experiment export](https://ftp.cngb.org/pub/CNSA/data7/public_info/CNP0000066/metadata_CNP0000066_experiment.tsv)
