# Rend-seq

🟢 Lalanne et al., 2018, [defining publication](https://doi.org/10.1016/j.cell.2018.03.007), Cell173,749–761.e1–e28. The final author-hosted PDF has the printed Cell citation/date/DOI; selected Methods1549–1568 and1966–1989 were read. Associated author manuscript PMC5978003 Methods150–156/294–306 was read first; the selected preparation agrees with the final. Two originals total.

The preparation introduces sparse zinc-mediated RNA fragmentation and selects short15–45nt products, retaining original RNA termini more often than individual internal positions. That enrichment is a population property; the physical tube includes native-end fragments and internal fragments. It is not a computational removal of all internal RNA.

🟢 The selected baseline extracts bacterial RNA after cold-methanol harvesting using RNAeasy/on-column DNase. MICROBExpress rRNA depletion occurs **before fragmentation**, followed by isopropanol precipitation into40µl Tris. A separate5′-monophosphate-sensitive Terminator branch instead treats7.5µg total RNA in20µl at30°C60min and precipitates; the paper expressly omits rRNA removal for these samples. These are branches of one method.

🟢 RNA is preheated95°C2min, cooled≥1min on ice, receives4.4µl10×fragmentation buffer on ice and is fragmented at95°C25sec in the selected baseline. Five microlitres stop buffer and ice stop the reaction; isopropanol precipitation precedes15%TBE-urea PAGE selection of15–45nt RNA. The source's25/50/100/200sec titration and105sec deletion-strain condition are variants, not additional protocols.

🟢 The source expressly inherits the remainder of its same-article ribosome-profiling preparation except rRNA removal timing: T4PNK20U,37°C1h for3′ dephosphorylation;3pmol RNA ligated to100pmol **5′-adenylated,3′-blocked DNA linker1** using truncated T4RNA ligase2K277Q,37°C2.5h/25%PEG8000;10%TBE-urea PAGE; SuperScriptIII/ocj485,50°C45min;10%TBE-urea cDNA PAGE; CircLigase100U initially plus100U after1h,60°C2h; inherited isopropanol cDNA precipitation; Phusion/o231/indexing primers6–10PCR cycles;8%TB PAGE. The circularized substrate is single-stranded **cDNA**, not RNA. No post-circularization rRNA capture is imported into Rend-seq. HiSeq2000 or NextSeq500 sequencing is explicitly stated in the Rend subsection; run length remains unassigned.

🟡 The private graph preserves both actual front-end branches and physical cleanup fractions. TableS4 identities are referenced, not guessed from other ribosome-profiling models; exact oligos and full endpoint geometry remain unassembled. Biological end enrichment, RT non-template-addition handling and subsequent alignments are separate from chemical product claims. No accepted absence claim or public schematic.

## Fragmentation and the linker1 junction

The final Cell Methods (cached author-hosted PDF text lines 1966–1989)
describes the heat-activated fragmentation step and delegates the
downstream join to its ribosome-profiling procedure (lines 1553–1560).
The regional join shows the dephosphorylated RNA 3′ hydroxyl joining
the 5′-adenylated DNA linker, with the linker's distal 3′ block retained.
The representative product marks that bond and keeps reaction companions
in the same preparation pending gel recovery. Full linker and primer
sequences remain outside this pass.

The private graph shows the representative RNA 3′ hydroxyl after PNK and
the two specified linker modifications on the input stock. The
[Table S4 workbook](https://pmc.ncbi.nlm.nih.gov/articles/instance/5978003/bin/NIHMS964513-supplement-Table_S4.xlsx)
is listed in the associated manuscript. The file is absent from the local
source bundle after a download gate, so its oligo rows still need review.

## Fragmentation quench

The model follows the documented wild-type *E. coli* K-12 MG1655 route
from extracted RNA. It now shows the stop-buffer addition and return
to ice between zinc-mediated fragmentation and isopropanol recovery.
The quench hands the RNA mixture to recovery without assigning any
additional cleavage or product proportions.
[Published STAR Methods](https://gwli.scripts.mit.edu/group/wp-content/uploads/2019/01/Lalanne_Cell2018.pdf)

### Adapted RNA to circularizable cDNA

The selected route copies 3′-adapted RNA with ocj485 and precipitates
the cDNA after CircLigase. The private model shows a regional reference
for RT priming on the attached linker and the 5′ phosphate and 3′
hydroxyl required on the selected single-stranded cDNA before closure.
The Table S4 workbook still needs review for the exact oligo orders
and footprints. [Published methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC5978003/)
[Li Lab illustrated workflow, steps 5–7](https://rendseq.org/learning)

### CircLigase delivery and the defining oligo source

The inherited library-preparation Methods describe two CircLigase
additions one hour apart in the same cDNA reaction. The schematic now
follows the same mixture through both incubations and into isopropanol
recovery. The intermediate circle represents one product class. The
extent of closure after either incubation remains unassigned.

The linked Table S4 workbook did not load in this pass. The original
authors' core analysis repository starts with aligned output and does
not supply the oligo ordering table. No reads were sampled.
[Published STAR Methods, ribosome profiling and Rend-seq](https://gwli.scripts.mit.edu/group/wp-content/uploads/2019/01/Lalanne_Cell2018.pdf) ·
[Table S4 locator](https://pmc.ncbi.nlm.nih.gov/articles/instance/5978003/bin/NIHMS964513-supplement-Table_S4.xlsx) ·
[Original analysis repository](https://github.com/jblalanne/Rend_seq_core_scripts)

The local reference contact shows the full comparator oCJ485 order from Johnson and Li §3.3, including the 5′ phosphate and internal Spacer 18. Its 17-base 3′ arm pairs to comparator Linker-1. Confirming the Rend-seq order and native PCR requires the defining Table S4.

The duplicate PMC5978003 JATS checklist alias was resolved to the identical cached original URL. The document identifies itself as an associated author manuscript and discusses bacterial preparations. This identity check leaves the final Table S4 attribution and full library assembly open.

## Recovered publisher oligo workbook

The publisher workbook lists the preadenylated and ddC-blocked linker1,
the phosphorylated ocj485 with internal Spacer 18, o231, and the indexing
primer family. The preview places these orders in the native library
branch and checks the ocj485 contact on linker1. The source does not assign
a verified full first-cycle contact for either PCR primer on the known
circle blocks. The selected index, primer occupancy, spacer traversal and
complete sequencing geometry remain open.
[Published Cell oligo workbook](https://ars.els-cdn.com/content/image/1-s2.0-S0092867418302873-mmc4.xlsx)

## Retained RNA before reverse transcription

The baseline K-12 MG1655 library uses the named MICROBExpress kit before
fragmentation. The Rev C reference shows that the capture oligos bind
rRNA and the beads recover the hybrids. The soluble RNA and the bead
wash form the recovered fraction. The paper specifies isopropanol
precipitation after depletion. The historical kit revision stays open.
The separate Terminator control skips this depletion.
[MICROBExpress AM1905 Rev C, Fig. 1 and §§II.B–D](https://assets.fishersci.com/TFS-Assets/LSG/manuals/fm_1905.pdf)

After the linker attaches, gel selection gives the reverse-transcription
reaction its linker-bearing RNA input. The open diagram follows that
selected molecule. The detailed reaction view also shows the unligated
material in the ligation mixture. Table S4 supplies the linker and RT
primer orders. First PCR initiation and full sequencing-primer placement
remain open.
[Published Rend-seq Methods and Table S4](https://doi.org/10.1016/j.cell.2018.03.007)

## Delegated library procedure and the indexing-primer contact (2026-12-20)

🟢 The published Supplemental Information lists six figures, four tables
and one data file. Tables S1–S3 and Data S1 hold synthesis rates, enzyme
groupings, terminators and homolog compilations. Table S4 is the only
chemistry supplement, and it is in hand. The Rend-seq Methods delegate
ligation, RT, circularization and PCR to the article's ribosome-profiling
procedure. That procedure follows Li et al. 2014. Li et al. 2014 (PMC4006352
manuscript and the author-hosted published PDF, Experimental Procedures,
Ribosome Profiling) in turn defer library conversion to their Extended
Experimental Procedures. That supplement could not be retrieved: it is
not in the PMC Cloud bucket, the PMC host is in fetcher cool-down, Europe
PMC returned 403 and the guessed publisher asset returned 404. It stays
unread, so the graph hold and the protocol audit remain open.

🟡 Computed from Table S4: the indexing-primer 3′ arm `CGACAGGTTCAGAGTTC`
pairs over at most {{= chem.index_arm_contact() }} 3′ bases on any known
block of the ocj485/linker1 circle or its complement. o231 pairs fully on
the complement of the ocj485 P7 block. The page shows this as a source
discrepancy on the PCR step and keeps the indexing primer's first-copy
contact unresolved. The delegated Extended Experimental Procedures may
explain the printed indexing primer. No sequence is substituted, and no
reads were sampled because a cited procedural source remains unread.
[Published Table S4](https://ars.els-cdn.com/content/image/1-s2.0-S0092867418302873-mmc4.xlsx) ·
[Li et al. 2014](https://doi.org/10.1016/j.cell.2014.02.033)

## Li et al. 2014 Extended Experimental Procedures (read 2026-12-20)

The user supplied the delegated original, Li et al. 2014 Cell 157:624 with its Extended
Experimental Procedures (`user_rendseq_mmc6.pdf`; text twin lines 1342–1366).
`tools/scrape_primers.py` was run on the source directory.

- 🟢 The EEP "Ribosome Profiling" library conversion: PNK 3′ dephosphorylation, ligation
  of `/5rApp/CTGTAGGCACCATCAAT/3ddc` with truncated T4 RNA ligase 2 K277Q (37 °C, 2.5 h),
  PAGE recovery, SuperScript III RT at 50 °C for 30 min with **o225-Link1**
  `5phos/GATCGTCGGACTGTAGAACTCTGAACCTGTCGGTGGTCGCCGTATCATT/iSp18/CACTCA/iSp18/CAAGCAGAAGACGGCATACGAATTGATGGTGCCTACAG`,
  PAGE, CircLigase 60 °C 2 h, biotin-oligo rRNA subtraction, isopropanol precipitation,
  Phusion PCR (8–10 cycles) with o231 `CAAGCAGAAGACGGCATACGA` and indexing primers
  `AATGATACGGCGACCACCGAGATCGGAAGAGCACACGTCTGAACTCCAGTCACNNNNNNCGACAGGTTCAGAGTTC`,
  8% TB PAGE, HiSeq 2000.
- 🟡 Computed: the indexing-primer 3′ arm `CGACAGGTTCAGAGTTC` pairs fully on the o225-Link1
  5′ block (it contains `GAACTCTGAACCTGTCG`). On the Rend-seq RT primer ocj485 its longest
  3′ contact is {{= chem.index_arm_contact() }} nt. Rend-seq Table S4 therefore pairs the
  predecessor indexing primer with a new RT primer whose 5′ block is the TruSeq Read 1
  complement. This strengthens the published discrepancy already shown on the page.
- 🔴 No reviewed source (Rend-seq Methods, Table S4, GEO GSE95211/SRX2582347 metadata,
  Li 2014 EEP) prints the P5-side indexing primer actually used with ocj485. Its 3′ end is
  expected to contain TruSeq Read 1 sequence, but the index position and full order are
  study-specific and unassigned. No further paper is identified that would disclose it;
  the remaining routes are index-read evidence from the deposit (not attempted in this
  pass) or the authors' order records.

The protocol stays disabled: the PCR that installs the Read 1 end and sample index cannot
be drawn from source evidence.

## P5-side PCR primer and source triage (2026-12-21)

All eleven PMC author-manuscript supplement rows are superseded by
published originals: 🟢 Figures S1–S6 are printed in the author-hosted
version of record, 🟢 Table S4 was read from the publisher workbook,
and Tables S1–S3 and Data S1 are analysis data rather than library
chemistry. 🟢 The Li 2014 Extended Experimental Procedures were read in
the user download `user_rendseq_mmc6.pdf`.

🟢 The ocj485 5′ block `AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT` is the exact
complement of the TruSeq Read 1 sequencing-primer site. 🟢 Table S4's
indexing primer pairs only with the predecessor o225-Link1 RT primer
(published discrepancy, shown on the page). 🟡 The schematic therefore
draws the P5-side PCR primer as inferred standard Illumina chemistry:
P5, a six-base sample-index window whose sequence and placement are
unassigned, and the TruSeq Read 1 arm, which pairs with
{{= chem.P5_SIDE_CONTACT }} bases of the ocj485 block on the closed cDNA.
Its copy across the circle closure gives P5 – index window – Read 1 site
– RNA fragment – linker1 – P7, and o231 primes the P7 end. Read 1 starts
at the RNA fragment's 5′ end. An index read is not reported; resolving
the actual P5-side primer would need the authors' order records or index
reads from GSE95211.
