# CUT&RUN.ChIP — bounded source notes

Defining DOI: https://doi.org/10.1016/j.molcel.2018.10.046

Associated author manuscript PMC6475595 main107–129; one original. Published-final equivalence not established.

🟢 Native yeast nuclei factory:500mlYPD30°C/OD~.7, ~5e9cells; Zymolyase/Ficoll, ten frozen aliquots~5e8cells each. The selected graph begins with one thawed aliquot. Formaldehyde belongs to the first referenceDNA preparation, not the experimental yeast nuclei.

🟢 ~200ulConA captureRT≥5min, DigWash+2mMEDTA wash, mouseantiFLAG2h–overnight4°C. AssociatedAM extraction literally says1:2 00 final dilution; ratio is left unassigned, not silently normalized or called a publication error. RemoveEDTA thereafter; rabbitantiMouseIgG1:1001h4°C; pA-MN source360ugml,1:400 descriptor1h4°C with intervening washes.1.2mlDigWash/0°C then2mMfinalCaCl2 onice5min.

🟢 Add1.2ml2xSTOP(150mMNaCl/20mMEDTA/4mMEGTA/50ugmlRNaseA/40ugmlglycogen) including5–50pgml mostlymononucleosome DNA from formaldehyde-crosslinked MNase Drosophila chromatin. Descriptor concentrations are retained without silently imposing stock/final conventions.37°C20min;FLAGpeptide13ugml;5min13000rpm4°C; collect released supernatant on magnet. Nuclear/bead residue is excluded physically.

🟢 Split supernatant into7–8ChIP aliquots and save input4°C. Source lists IgG/H2B/H2A.Z/H4ac/H3K4me3/H3K36me3 without a complete mapping of7–8allocations; graph models selectedH3K4me3 and input, preserves other real aliquots unresolved. HistoneAb1:100overnight4°C;20ulProteinA for rabbitpolyclonals orProteinG for mouseH3K36me3,4°C15min; wash once with Wash(noDigitonin)+.05%Tween20. This is a second **physical immunoprecipitation**, not ordinary CUT&RUN or computational histone assignment.

🟢 ChIP extractionbuffer150mMNaCl/10mMEDTA/2mMEGTA/.1%SDS/.2mgmlPK/40ugmlglycogen plus second5–50pgml mostlymononucleosomeS.pombeDNA. Input receives matched SDS/PK/secondreference concentrations and bypasses serialIP.50°C20min;bufferedPCI thenphase-lockCHCl3; fresh2ul2mgmlglycogen(4ug) incollectiontube;2–2.5volEtOHovernight−20°C/13000rpm10min4°C/100%EtOHwash/airdry/resuspend25ul.1xTE. Drosophila and S.pombe can exchange first/second roles; graph selects source-described order without treating spike genomes as identifier oligos.

🟢 The manuscript names KAPA Hyper Prep and TruSeq adapters, reports AMPure XP removal of unligated adapters and specifies no size selection. The 25 paired-end cycles refer to sequencing. The cited Skene and Henikoff 2017 eLife Methods, “Sequencing libraries” (v3 JATS text line 376), describes the kit and amplification strategy. Its PCR-cycle choices remain predecessor-specific.

🟡 The KAPA Hyper Prep KR0961 v5.16 technical sheet (p. 2 and pp. 10–12) supports an inferred regional 3′ dA/dT adapter junction, drawn separately for the histone ChIP product and the saved input. Each branch carries the adapter-ligated DNA through AMPure XP cleanup to PCR. The exact study kit revision, ordered adapters, complete native template, primer landings and PCR cycle count remain unassigned.

🟡 The private graph preserves the released supernatant, second physical ChIP, saved input, two reference DNA additions and carrier glycogen stages.

This bounded pass inspected the associated manuscript, the eLife predecessor's library Methods and the manufacturer's family data sheet. The bundle primer scraper ran. No missing-information claim is made.

Deferred originals and applicability questions:

- The final article version and Skene et al. 2018 detailed CUT&RUN procedure remain outside this pass.
- The study's exact KAPA revision, ordered TruSeq-family adapters and indexing primers remain open.

The private schematic now separates warming the stopped material from
FLAG-peptide displacement and magnetic collection. It also distinguishes
protein digestion from the solvent workup in the ChIP and input preparations.
The associated manuscript's native workflow controls the order. The exact
study adapter and primer assignments remain open, and the schematic does
not yet meet the visible-sequence publication requirement.

## ConA support before primary antibody incubation

The associated manuscript’s CUT&RUN.ChIP Methods (PMC6475595, line 123)
equilibrates the ConA beads in binding buffer before mixing them with the
thawed yeast nuclei. The model now follows the equilibrated beads into
nuclei binding, then carries the magnet-retained, washed preparation into
anti-FLAG incubation. Binding occupancy, carried soluble material and the
exact final-published version remain open.

## Two-ended DNA preparation and cited library protocol

The cited Skene et al. 2018 procedure, steps 38–41, documents
KAPA Hyper Prep as a compatible library workflow and discusses
a short combined PCR annealing/extension step. The associated
CUT&RUN.ChIP manuscript identifies KAPA, TruSeq adapters, AMPure
removal of free adapter, and its own paired 25-cycle sequencing
run. It does not assign that predecessor's PCR program to the
serial histone or saved-input libraries.

The model now shows the inferred paired yeast DNA fragment with
5′ phosphates and opposite 3′ dA overhangs at end preparation in
both branches. The adapter junction remains regional. Exact study
adapter oligos, PCR contacts and the final defining Methods remain
open. No reads were sampled.
[Skene et al. 2018, library preparation](https://www.fredhutch.org/content/dam/stripe/henikoff/files/2018%20targeted%20in%20situ%20genome-wide.pdf)

### Local bonds at both adapter junctions

The associated Methods (PMC6475595, text line 127) specify TruSeq adapters
and AMPure removal of unligated adapters. The KAPA Hyper Prep KR0961 v5.16
technical data sheet describes compatible dA/dT cohesive ligation. The
private schematic follows both inferred contacts on the same duplex and
marks the two sealed strand junctions at each end. It carries that
regional product through adapter cleanup to PCR. The distal adapter
arms, ordered study oligos and occupied primer sites remain open.
[KAPA Hyper Prep technical data sheet, v5.16](https://rochesequencingstore.com/wp-content/uploads/2017/10/KAPA-Hyper-Prep-Kit-1.pdf#page=2)

Both the histone ChIP preparation and saved input proceed through independent DNA precipitation, ethanol pellet rinses, drying and TE dissolution. The retained material from each wash feeds that branch’s library preparation. The original methods name the TruSeq and KAPA families. The cited Skene et al. procedure, Steps 38–41, delegates library construction to the kit and gives a cycling strategy without assigning the oligo stock used in the serial ChIP study. [Associated article, Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6475595/).

### Checkpoint 3920 source follow-up

All 63 budding-yeast GSE116853 archive records report paired HiSeq 2500 sequencing and 50 mean deposited bases per spot, consistent with the published 25 cycles per mate. These series-level fields leave the exact native adapter, primer contacts and index mask open. [Official NCBI RunInfo](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=GSE116853)

## PCR contributions from the named KAPA kit

The associated Methods names the KAPA Hyper Prep library procedure.
[KAPA Hyper Prep technical data sheet v5.16, Library
Amplification](https://rochesequencingstore.com/wp-content/uploads/2017/10/KAPA-Hyper-Prep-Kit-1.pdf#page=2)
identifies a single HiFi HotStart ReadyMix stock with catalytic,
nucleotide and buffer functions. Both physical library branches
receive those co-present contributions. Oligo identities, separate
study primer contacts and the precise kit revision remain unresolved.

## Native yeast capture, input and sequencing

The associated Methods distinguish the washed anti-FLAG-bound nuclei,
the nuclease retained for calcium-triggered release and the first reference
DNA added at the stop. The graph now checks those supplies at their stated
operations and checks the independent library-preparation supplies for the
histone ChIP and saved-input branches. The private page opens with the
paired 25-base readout, then follows histone-selected DNA through library
preparation. The saved-input route remains separately expandable. The
archived manuscript gives the adapter family. Exact native adapter orders,
primer contacts and the instrument index mask remain open. No reads were
sampled. [Associated manuscript, Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6475595/)

## Exact serial ChIP deposit and the shared adapter arm

GSM3262853 identifies Sth1/H3K4me3 replicate 1 and links SRX4373869
to the paired HiSeq 2500 run SRR7504519. NCBI reports 25 bases with
zero standard deviation for each deposited mate, consistent with the
25-cycle paired acquisition in the associated manuscript. The matched
deposit covers the selected serial ChIP library. The saved input
is a separate graph branch. [GEO GSM3262853](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3262853)
[NCBI SRA XML for SRR7504519](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR7504519&rettype=full&retmode=xml)

The authors’ dated July 6, 2018 GEO extraction protocol links both
the ChIP and input to separate dissolved DNA fractions. It identifies
the second spike-in as the reference used to normalize the reported
plots. The author deposit lists approximately 5 × 10⁷ cell equivalents
and 300 µL ConA beads per aliquot. The associated manuscript gives
approximately 5 × 10⁸ cell equivalents and 200 µL ConA beads. The
extraction document ends at the DNA
recovery step, leaving library construction to the article’s account.
The associated Methods identify TruSeq adapters and KAPA preparation.
The private view now shows a conditional common TruSeq adapter interval
beside the ligating dT. It carries that selected arm through PCR. The
other fork arms, exact native oligo orders and primer sites remain open.
No reads were sampled.
[Author-deposited extraction protocol](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE116nnn/GSE116853/suppl/GSE116853_CUT_RUN.ChIP_protocol.pdf)
[Associated Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6475595/)
[Illumina TruSeq Universal Adapter](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/SingleIndexes.htm)

## Matched saved-input and serial ChIP libraries

GEO lists H3K4me3 replicates GSM3262853 and GSM3262854 separately
from saved inputs GSM3262849 and GSM3262850. Their original SRA
records identify HiSeq 2500 runs SRR7504519 and SRR7504520 for
the serial ChIP material and SRR7504515 and SRR7504516 for the
saved input. Each mate has a mean of 25 bases with zero standard
deviation and a read count matching the spot count. The private
view assigns these runs to their corresponding sequencing
outputs. The main workflow follows the selected recovered
H3K4me3 DNA through marked dA/dT adapter contacts, removal of
free adapters and amplification. Study stock orders, PCR
contacts and index acquisition remain open. No reads were sampled.
[GEO study](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE116853)
[Saved-input replicate 1](https://www.ncbi.nlm.nih.gov/sra/SRX4373865)
[Saved-input replicate 2](https://www.ncbi.nlm.nih.gov/sra/SRX4373866)

## Published version check, 21 December 2026

The published Molecular Cell supplement was retrieved from the Cell CDN
and read. It contains Figures S1–S5 and their legends, with no library
or adapter chemistry. The published article itself returned HTTP 403 from
cell.com and ScienceDirect. These notes still rest on the PMC author
manuscript, which cannot stand in for the version of record. The
protocol stays disabled until the published Methods have been read.
The TruSeq adapter and KAPA library steps count as standard vendor
chemistry and can then be drawn as inferred.
[Published article](https://doi.org/10.1016/j.molcel.2018.10.046) ·
[Published supplement](https://ars.els-cdn.com/content/image/1-s2.0-S1097276518309407-mmc1.pdf)
