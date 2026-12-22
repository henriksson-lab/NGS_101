# MINCE-seq

Defining DOI: https://doi.org/10.1016/j.cell.2016.02.062.

## Inspected source scope

- `j.cell.2016.02.062_PMC4855302.html.txt`: Associated manuscript NIHMS772603; initialResults/Fig1B and Methods1194–1198. Complete front-end and separately sequenced input/output established; historical library/end geometry behindSI.
- `https://pmc.ncbi.nlm.nih.gov/articles/instance/4855302/bin/NIHMS772603-supplement-Supp_Info_and_tables.docx`: ActualchemistrySI and tables named by mainMethods. Standardfetcher returnedPMCdownloadgate; original notread. Otherfigure/legendfiles also gated, noabsenceaccepted.

## Source-known preparation and readout

🟢 Associatedmain1194: selectedS2 route labels10µMEdU10min; separate chasecondition20µMthymidine1h.1%formaldehyde15min→250mMglycine5min→threePBSwashes→0.25%Triton30minRT/BSAwash. ClickbiotinTEGazide100µM,ascorbate10mM,CuSO4 2mM1hRT inthatorder; threePBSwashes, SDSlysis10minice/dilution/sonication40stotal30%power2.5son/5soff.37C5minprewarm precedesMNase; source titrates enzyme/time to retain di-/trinucleosomes, no fixed dose invented.

🟢 EGTA2mM/SDS0.9%/PK20µg/ml and65C12h stopMNase, reversecrosslinks and digestproteins. Physicalpeptides remain untilPCI extraction. RNaseA acts on recoveredaqueousphase37C30min, thenanotherPCI extraction; isopropanol/NaOAc/glycogenprecipitation,75%ethanolwash/0.1xTE. ReserveinputDNAaliquot BEFORE M-280streptavidin capture; input/controlDNA is not collapsed into enrichedmaterial. Capturedbeadwashes then1%SDS/PK20µg/ml65C15min,PCI andDNAprecipitation. This is protein/physicalworkup, not a presumed covalentbiotin-cleavingreaction. Exact affinitydissociation and recovery unassembled.

SourceResults describes separate input/pulldown libraries capturing25–500bpfragments, and acknowledgments stateIlluminasequencing. Exact adapters, runlayout and detailedlibrary reactions remain in actualgatedSupp_Info_and_tables.docx; the model retains a named opaque continuation throughNGS. No falsePCR-free/PCR/paired-end claim. OptionalBG3/chase and tandemH3-ChIP validation are separate branches, not newentries.

Biotin is a chemical affinitytag onclickedEdU-bearingDNA, not an index. MNase fragments/physicalcoverage are distinct from computational nucleosome/transcriptionfactor interpretation, with no perfect labeling/protection/capture claim. Main explicitlyadapts Sirbu2012 DOI10.1038/nprot.2012.010 (nascentprotein-isolationstrategy) andSkeneHenikoff2015 DOI10.7554/eLife.09225 (crosslinkingMNase) but exact linkedcomponents/versions are deferred; no complete recipe inherited. StandardXMLrouteHTTP500 did not prevent reading availablePMC HTML.

## Limits

Mandatorywholebundlescraperrun. Hitsareverifiedsourcepointers, notabsenceevidence. Cappedfirstsource/modelpass, nottwo-readerabsenceaudit; no missingclaimsaccepted. Privateincompletegraph/preview retainsunreviewedSourceItems andnofinishedmarker.


## Bounded publication review — 2026-10-30

The selected associated NIHMS772603 main supports the S2 front-end but does not replace its gated detailed sequencing SI or the cited Henikoff2011 library original. The source cells are now biological primary input. EdU, formaldehyde, glycine and Triton are explicit physical molecular contributions rather than condition-only labels; fixation/quench programmes remain distinct conditions. The BSA/PBS wash consumes an actual BSA protein contribution with physical removed wash fractions, leaving residual carryover unassigned and adding no fictitious BSA stock at later capture. Click consumes the actual three source additions in order: biotin TEG-azide, sodium ascorbate, CuSO4; no prepared click premix is asserted. The source pre-extraction proteinase K allocation is explicit alongside EGTA/SDS contributions and the 65°C programme, rather than hiding a known enzyme in a condition label. These are input/provenance corrections, not established complete covalent adducts, reaction yields or whole libraries. Input and captured-DNA libraries remain separate, and their historical production remains opaque/unreviewed. Original required `gated_si` is unchanged and uncovered; full actual producer scope, kit applicability, QC, pooling/loading and read geometry are not waived. No new originals or acquisition occurred during implementation.

This capped pass accepts no missing-information claim. The private preview is not eligible for publication while the original source obligations remain unmet.


## Publication readiness

The MINCE-seq Results explicitly link both sequenced libraries to the fragment-recovery method of Henikoff et al. (2011). The cited *Solexa Sequencing and Analysis* section names Illumina PE-930-1001 and describes modifications to preserve short inserts. Illumina's 2015 oligo reference, document 1000000002694 v00, p. 30, supplies the legacy PE Read 1 handle. The local interval shown on both library preparation steps is inferred from that source relationship. It does not assign the complete ordered adapters, the occupied polymerase geometry, original sample indexes or a MINCE-seq-specific run mask. [Henikoff et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC3215028/) · [Illumina oligo reference](https://dnatech.ucdavis.edu/sites/g/files/dgvnsk15531/files/inline-files/illumina-adapter-sequences_1000000002694-00.pdf)

The source inventory now covers the reviewed S2 pulse steps and both sequencing outputs. The original MINCE-seq [Supplemental Information and Tables](https://pmc.ncbi.nlm.nih.gov/articles/instance/4855302/bin/NIHMS772603-supplement-Supp_Info_and_tables.docx) remains unread. The full Henikoff 2011 supplement, historical capture reagent instructions and exact library operations remain follow-up obligations. The local model remains a private preview.

## Bounded follow-up

The defining manuscript’s supplementary-material index identifies the
Supplemental Information and Tables DOCX by name. A direct attempt to open
that linked file through the web reader could not retrieve it. The cited
Henikoff 2011 PMC article opened to a browser challenge on this pass. The
existing review of its Solexa method therefore still applies within the scope
recorded above.

The defining manuscript names GSE76120. The study record GSM1974529 reports
mapping paired-end 25 bp reads for its one-hour thymidine chase. The selected
pulse-only input and pull-down are separate samples. Direct GEO access for
GSM1974516 and GSM1974517 did not return those records in this pass, and the
family SOFT request failed DNS resolution. The chase metadata does not assign
the pulse-only run mask. The authors’ 2018 methods chapter describes
paired-end sequencing but is a later protocol version. No read sequences
were sampled while the defining library-method supplement remained unread.

[Defining manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC4855302/) · [Chase sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1974529) · [Later methods chapter](https://research.fredhutch.org/content/dam/stripe/henikoff/files/2018_Protocol_MINCE-SeqMappingInVivoNascentC.pdf)
## Legacy paired-end ligation reference

The cited Henikoff et al. 2011 *Solexa Sequencing and Analysis*
section (p. 18323) identifies Illumina PE-930-1001 and describes its
short-fragment recovery changes. Illumina guide 1005063 Rev. B for
that kit separates blunt-end repair, 3′ adenylation and ligation
to a complementary 3′ dT adapter. The private model now follows
that local end geometry for the matched input and pull-down,
with unassigned insert sequences and complete adapter strands.
This is a guide-scoped reference for the cited route. The defining
MINCE-seq Supplemental Information and Tables DOCX remains unavailable
through the PMC route. The published MINCE-seq supplement and the
Henikoff SI Experimental Procedures are now available. Native
MINCE primer and index assignments remain open. No reads were sampled.
[Cited predecessor](https://pmc.ncbi.nlm.nih.gov/articles/PMC3215028/)
[Illumina paired-end sample preparation guide](https://mmjggl.caltech.edu/sequencing/Paired-End_SamplePrep_Guide_1005063_B.pdf)

## Published sequencing supplement recovered, 2026-12-04

The journal-hosted Cell Volume 165 supplement is now archived. Its independent “Sequencing” subsection reports FHCRC cluster generation and 25 cycles per end on an Illumina HiSeq 2500. The private S2 pulse graph declares the two 25-base genomic reads for its independent input and streptavidin pull-down library contributions. This source gives the study sequencing configuration directly. The earlier GSE76120 chase-sample check remains specific to that chase sample. [Published Supplemental Information](https://ars.els-cdn.com/content/image/1-s2.0-S0092867416302124-mmc1.pdf)

The published supplement also contains a separate tandem H3-MINCE-ChIP procedure and Tables S1–S2 for spike-in and qPCR primers. Those sequences do not establish the pulse library adapter and primer orders. The cited Henikoff 2011 main paper identifies its Illumina kit and short-fragment modifications. The detailed SI Experimental Procedures have since been recovered. The selected MINCE adapters and primer contacts, index acquisition and sample-to-lane assignments remain open. No reads were sampled.

## Short-fragment library PCR source

The MINCE-seq Results cite Henikoff et al. 2011 for the library
preparation applied to both input and pull-down DNA. The 2011 “Solexa
Sequencing and Analysis” section identifies a 60 °C extension and
10–25 µL PCR reactions in its modification of PE-930-1001. Both
private library branches now record those conditions as predecessor
references. MINCE-seq’s actual programme, volumes and oligo orders
remain open. The linked 2011 SI PDF did not open through either the
PMC or publisher link in this pass.
[MINCE-seq Results](https://pmc.ncbi.nlm.nih.gov/articles/PMC4855302/) ·
[Henikoff et al. 2011](https://pmc.ncbi.nlm.nih.gov/articles/PMC3215028/) ·
[Linked SI PDF](https://www.pnas.org/doi/suppl/10.1073/pnas.1110731108/suppl_file/pnas.201110731SI.pdf)

## Short-fragment cleanup between library reactions

Henikoff et al. 2011 describes replacing standard kit cleanups with phenol/chloroform extraction and S-300 spin-column purification. The related author protocol by Teves et al., §§3.4–3.5, places those workups after end repair and after A-tailing. Both MINCE-seq library branches now show these transfers as a conditional reference for the cited short-fragment method. The paired DNA and its end geometry are retained through each recovery. The 2011 study’s detailed SI and the same study’s GEO-described `Solexa_library_protocol_GEO.pdf` were inaccessible through the tested routes. Exact MINCE-seq adapter and primer assignments remain open. No reads were sampled. [Henikoff et al. 2011](https://pmc.ncbi.nlm.nih.gov/articles/PMC3215028/) · [Teves et al. 2012](https://doi.org/10.1016/B978-0-12-391938-0.00007-0) · [Predecessor GEO sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM754367)

The defining MINCE Experimental Procedures distinguish stopping MNase with
EGTA from the ensuing heated SDS/proteinase K treatment. Both are now
visible before the first organic extraction, with the clicked DNA retained
in the treated mixture. The later authors' methods chapter also separates
the quench, SDS/proteinase K addition and incubation.

The GEO family export confirms the matched S2 pulse samples GSM1974516
(input) and GSM1974517 (pull-down). Their four runs, SRR3030191,
SRR3030193, SRR3030194 and SRR3030195, are paired HiSeq 2500 runs with
a mean of 48 bases per spot. The published supplement and GEO describe
25 bases per mate. The graph retains that reported method and records
the difference in the archive without assigning a cause. No reads were
sampled.
[NCBI run metadata](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRX1490051%2CSRX1490052)

### EdU pulse and lysate handoff

The original Experimental Procedures separate EdU incorporation from
rapid harvest and the cold PBS wash. After click labeling, SDS lysis
releases chromatin that still includes the selected biotin–EdU DNA
class. The lysate is diluted and then sonicated. The recovered
fractions and unlabelled material remain unquantified.
[Original Experimental Procedures](https://pmc.ncbi.nlm.nih.gov/articles/PMC4855302/)

## Volume reduction in the delegated small-fragment library procedure

MINCE-seq delegates small-fragment library construction to Henikoff
et al. 2011. The cited Methods, “Modification of the Solexa Library
Preparation Protocol for MNase Mapping,” specifies SpeedVac volume
reduction after phenol/chloroform and S-300. Both reference routes now
show the repaired and dA-tailed eluates continuing from concentration.
There is no inferred change to DNA sequence, final volume, or study-lot
primer occupancy.
[Henikoff et al. 2011, p. 18323](https://pmc.ncbi.nlm.nih.gov/articles/PMC3215028/)


### Checkpoint 4360

Henikoff et al. 2011 Experimental Procedures confirms the PE-930-1001 workflow and its local changes. The linked SI Experimental Procedures were unavailable in that pass. The original has since been recovered. The MINCE-seq supplement separately identifies HiSeq 2500 cluster generation and paired acquisition.

The matched input runs SRR3030191 and SRR3030193 and the pull-down runs
SRR3030194 and SRR3030195 have ENA application-read starts at bases 1
and 25. The ENA spot descriptor says 96 bases, while RunInfo averages
48 bases per spot. The schematic retains the published 25 cycles per
mate. Fixed deposited mate lengths remain unassigned.
[Input ENA run](https://www.ebi.ac.uk/ena/browser/api/xml/SRR3030191) · [Pull-down ENA run](https://www.ebi.ac.uk/ena/browser/api/xml/SRR3030194)

## Pulse libraries and short-fragment recovery

The 2016 Experimental Procedures recover total S2 pulse DNA before taking
the saved input. Streptavidin selection and a second DNA recovery produce
the enriched library input. The open diagram follows that recovered duplex
through the legacy paired-end library reference. The saved input and the
earlier capture preparation have separate disclosures. Insert lengths,
MNase cut ends and the distribution of EdU–biotin adducts remain open.
Both libraries have the reported HiSeq 2500 PE25 readout. [MINCE-seq Results and Experimental Procedures](https://pmc.ncbi.nlm.nih.gov/articles/PMC4855302/) · [Published supplement, Sequencing](https://ars.els-cdn.com/content/image/1-s2.0-S0092867416302124-mmc1.pdf)

The published supplement specifies the Skene and Henikoff wash procedure
for tandem H3-MINCE-ChIP. Skene and Henikoff’s detailed X-ChIP-seq
supplement places MNase before sonication, while the selected plain MINCE
preparation sonicates before MNase. The X-ChIP-seq immunoprecipitation and
short-insert selection therefore supply no steps to the plain MINCE
library shown here. The recovered 2011 PNAS original supports the
short-fragment library comparison. The native oligo and index assignments
remain open.
[Skene and Henikoff, Materials and methods](https://elifesciences.org/articles/09225) · [Supplementary file 1](https://cdn.elifesciences.org/articles/09225/elife-09225-supp1-v2.pdf) · [Henikoff 2011 supplement](https://www.pnas.org/doi/suppl/10.1073/pnas.1110731108/suppl_file/pnas.201110731SI.pdf)

## Recovered library preparation reference

The original Henikoff et al. Supporting Information, p. 1, names
Illumina PE Primer 1.0 and 2.0 and gives the dNTP and Phusion
contributions in step 5. End repair and A-tailing use distinct
nucleotide supplies and workups. The reference PCR volume is
10–40 µL. The MINCE-seq model now shows those legacy stocks
as a conditional reference for both libraries. The opposite
occupied MINCE adapter and run index geometry remain open.

## Source status, 2026-12-21

The previously gated author-manuscript supplement (NIHMS772603 Supp_Info_and_tables.docx) is now on disk from BioStudies S-EPMC4855302. Its text matches the published Cell supplement (mmc1): 25-cycle paired-end HiSeq 2500, library method delegated to Henikoff et al. 2011. Tables S1 and S2 list qPCR primers only. The defining text read so far is the PMC author manuscript. The Cell version of record (https://doi.org/10.1016/j.cell.2016.02.062) is not on disk and the publisher returned a Cloudflare challenge, so the page stays disabled until it is read. The legacy Illumina PE-930-1001 adapters and primers fall under the standard-vendor rule of 2026-12-20, so the library-geometry hold can then be discharged from `illumina.py`.
