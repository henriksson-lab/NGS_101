# fCAB-seq

Defining DOI: https://doi.org/10.1016/j.cell.2013.04.001.

## Inspected source scope

- `j.cell.2013.04.001_PMC3657391.xml.txt`: Associated manuscript NIHMS463944; base-resolutionResults, Methods140–148 and Fig6. EtONH2 chemistry, comparison/ampliconNGS and distinctChIP-fCAB/fC-Seal branches established.
- `https://pmc.ncbi.nlm.nih.gov/articles/instance/3657391/bin/NIHMS463944-supplement-01.pdf`: ActualassociatedSI01/ExtendedExperimentalProcedures. StandardfetcherPreparing-downloadgate; source notread.
- `https://pmc.ncbi.nlm.nih.gov/articles/instance/3657391/bin/NIHMS463944-supplement-02.pdf`: ActualassociatedSI02. StandardfetcherPMCdownloadgate/notinCloudlicenceTDM; source notread, noabsenceconclusion.

## Source-known preparation and readout

🟢 Associatedmain148:10mMO-ethylhydroxylamine/100mMMESpH5 at37C2h onsynthetic76mer,sonicatedgenomicDNA~400bp orChIPDNA; Qiagennucleotideremovalkit thenEpiTectBisulfitekit withthermalprogramtwice. Fig6B/C establisheshighthroughputbisulfiteampliconNGS; Fig6D/E separatelyestablishes H3K4me1-ChIP-fCAB sequencing. The local selectedampliconbranch declares bothprotected andordinarybisulfitepreparations through sourceknownNGScontinuation, with preciseprimers/library/end/run geometry opaque behindgatedExtendedExperimentalProcedures.

O-ethylhydroxylamine forms aprotected5fC oxime class; chemicalidentity isnot replacedbyC justbecause subsequentcopiesareC-like. Unprotected5fC can becomeU-like afterordinarybisulfite; protectedversusordinaryreadoutcomparison is computational and doesnot establishperfectprotection/deamination at everybase. Local FormylDNA records actualC-originsites/reference separately fromselectedchemicalclass andsource-reportedclass. Physicalpossibledegradation/reagentcarryover is retained until reviewedcleanup; no modernkitrecipe used.

This chemistry differs from redBS-seq NaBH4reduction-to5hmC and from fC-Seal glucosylation/reduction/azide-biotine affinitycapture (anothermethodinthesamepaper). Thoseare not substituted into fCAB. ChIP-specificprecursor/isolation andsourceSI01/02, historicalEpiTectedition/fullampliconoligos are genuine deferredtargets. No primersequence is takenfroma source drawnpage or inferredbyIlluminaendpointresemblance. Two actualsupplementtargets were gated; no missingsequence/reagent absence accepted.

## Limits

Mandatorywholebundlescraperrun. Hitsareverifiedsourcepointers, notabsenceevidence. Cappedfirstsource/modelpass, nottwo-readerabsenceaudit; no missingclaimsaccepted. Privateincompletegraph/preview retainsunreviewedSourceItems andnofinishedmarker.


## Bounded publication review — 2026-10-30

The actual O-ethylhydroxylamine contribution is now a physical molecular input, separate from the MES/pH/temperature programme. Source protection remains a 5fC-derived oxime class, not chemical replacement by cytosine because sequencing reports C-like bases. Main148 states that the general bisulfite thermal programme was run twice or high-throughput bisulfite amplicon sequencing was used, referring to Extended Procedures. The selected high-throughput branch therefore no longer asserts that twice-program applicability is established for its protected and ordinary samples. This is an unresolved source-branch applicability question, not a declared publication error or a silently selected recipe. Protected/ordinary preparations remain distinct; no fC-Seal reduction/affinity or ChIP-fCAB precursor is imported. Original required `gated_si` remains unchanged and uncovered: actual ExtendedExperimentalProcedures/SI01/02, full amplicon/library producer, historical kit applicability and read scope are unreviewed. No new originals or acquisition occurred during implementation.

This capped pass accepts no missing-information claim. The private preview is not eligible for publication while the original source obligations remain unmet.

## Bounded amplicon handoff review — 2026-12-03

The defining paper's single-base-resolution Results and Figure 6B–C identify bisulfite amplicons from selected endogenous loci, including the Epcam and Ace examples, as the material subjected to high-throughput sequencing. The model now gives the protected and ordinary routes separate locus-amplicon intermediates. Each feeds its own sequencing-library continuation. The two graph entries describe material provenance and leave open whether the original amplification incorporated sequencing handles or a later preparation added them. The 76-mer calibration and the ChIP route are separate source demonstrations.

The Extended Experimental Procedures download still presents a browser challenge, leaving primer bodies, amplification geometry and library preparation unresolved. The original source-coverage and private-publication blocks remain open.
## Selected bisulfite amplicon duplex

Figure 6B–C gives Epcam and Ace examples of the endogenous amplicon
comparison. The schematic marks a representative physical 5fC before protection,
the retained oxime after protection and the uracil produced by ordinary
bisulfite treatment of an unprotected 5fC site.

The published Extended Experimental Procedures establish the endogenous
library recipe and primer orders. The companion Figure S6E–G gives
additional endogenous amplicon results. Figure S6I–J covers the separate
ChIP comparison. [Published Extended Experimental Procedures, pp. S8–S10 and Table S6](https://www.ebi.ac.uk/biostudies/files/S-EPMC3657391/NIHMS463944-supplement-01.pdf) [Published Supplemental Figures](https://ftp.ebi.ac.uk/pub/databases/biostudies/S-EPMC/391/S-EPMC3657391/Files/NIHMS463944-supplement-02.pdf)

## Accession scope for the targeted bisulfite comparison

The paper names GSE41545. Its sample inventory includes genome-wide profiling and a different ChIP-Methyl-seq/ChIP-fCAB-seq branch. The GEO chemistry describing Illumina genomic DNA adapters in the 5fC-enrichment sample GSM1019068 supplies no assignment for the separate Figure 6B–C Epcam and Ace deep-amplicon reactions. The Extended Experimental Procedures remain the pertinent source for the finishing reaction. No sequencing reads were examined.
[GEO series inventory](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE41545) · [GSM1019068](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1019068)

## Nucleotide Removal kit before bisulfite comparison

The defining Experimental Procedures names a QIAGEN Nucleotide Removal
kit after hydroxylamine treatment. The [July 2002 QIAquick handbook,
Nucleotide Removal protocol pp. 21–22](https://kirschner.med.harvard.edu/files/protocols/QIAGEN_QIAquickSpin_EN.pdf#page=21)
supports a conditional flow through Buffer PN binding, Buffer PE washing
and eluate collection. The protected DNA is kept separate from column
losses and from the untreated control. The study kit edition remains open. The original extended procedures
now establish the downstream amplicon preparation.

## Published endogenous-amplicon library preparation

Supplementary Table S6 on printed page S24 lists the chr17:88039496–88040025
forward primer `TTTATAGTAAGTTTGGGAGGAGGATAA` and reverse primer
`AAAAACTCACTCACTAAATCCTCAC`. Both full footprints map exactly to
one C-to-T-converted plus-strand candidate in mm9 at chr17:88039663–88039882
(zero-based, end-exclusive). The diagram shows physical uracil in the
converted footprints and ordinary T in copied DNA. The site marked 5fC is an
illustrative internal CpG. Actual sample calls, interior states and primer
occupancy remain open. [Published supplement, Table S6](https://www.ebi.ac.uk/biostudies/files/S-EPMC3657391/NIHMS463944-supplement-01.pdf#page=24) [UCSC mm9 reference sequence](https://api.genome.ucsc.edu/getData/sequence?genome=mm9;chrom=chr17;start=88039350;end=88040150)

On printed pages S9–S10, the published procedure pools the amplicons by
genotype and treatment. It describes end repair, adenylation, attachment of
NEBNext Multiplex adapters, library PCR, MinElute cleanup and KAPA
quantification. The same section reports paired 101-cycle MiSeq reads and one
index read. Its analysis keeps the higher-quality interval where mapped mates
overlap. The exact historical NEBNext revision, ordered library oligos,
physical index sequence and index cycle count remain open. The preceding
76-mer calibration has a separate library and readout.
[Published supplement, pp. S9–S10](https://www.ebi.ac.uk/biostudies/files/S-EPMC3657391/NIHMS463944-supplement-01.pdf#page=9)

The GSE41545 family records annotate the paired fCAB and bisulfite samples
as H3K4me1 ChIP preparations. A matched deposit for the selected endogenous
amplicon preparation remains open. [GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE41545)
