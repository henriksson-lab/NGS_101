# Halo-seq

Engel et al.(2022; online2021), *Analysis of subcellular transcriptomes by RNA proximity labeling with Halo-seq*. DOI https://doi.org/10.1093/nar/gkab1185 .

🟢 Published non-manuscript PMC8887463 provenance49; Methods83–115, Fig1mechanism/Results159–165 and comparison145 inspected. Published SupplementaryDataLegends original FigS1–S4 legends read; SupplementaryFiguresPDF extracted labels inspected, graphical image details unreviewed. These are the three-original cap; no linked predecessor or later2022 CurrentProtocols recipe substituted. Mandatory acquired-bundle scraper run; isolated motifs/validation sequences are not adopted as NGS adapters. No absence claim.

## Source-owned route

HaloTag-fusion expression is induced with doxycycline1µg/ml48h. Cells receive DBFHaloligand1µM15min37°C; media washes twice10min; propargylamine1mM5min37°C; green-light irradiation5min. DBF is localized through covalent HaloTag–ligand attachment; RNA labeling then involves local oxygen-species chemistry and propargylamine incorporation. This is distinct from APEX peroxidase oxidation and from protein-biotin/RNA–protein crosslink capture. Exact RNA-adduct structure/site chemistry remains source-qualified and unassembled; no fixed labeling radius or universal guanine-reactivity prediction is made.

Trizol RNA extraction includes20gauge needle homogenization10times; DNaseI30min37°C; secondTrizol recovery. Extracted RNA is clicked with biotinazide2mM, ascorbate10mM, THPTA2mM and CuSO4100µM,30mindark25°C. This click step adds biotin to previously alkynylated RNA; RNA is not assumed biotinylated merely by binding DBF/HaloTag. Large-scale source RNA uses sodiumacetate/ethanol recovery; the QuickRNAMini alternative for small-scale tests stays separate.

Streptavidin capture2h4°C and threeB&Wwashes5min precede Trizol37°C5–10min release and bead separation, then DirectZolcleanup. Dot-blotUVfixation and fluorescent imaging fixation/click are separate assays and are not added to the sequencing route. Source main reports rRNA-depleted RNAHyperPrep(KAPA/Roche) libraries,100nginput/14PCRcycles, NovaSeqPE150. Historical kit edition/rRNA-removal mechanism/oligos/strand/end/read geometry remain opaque; no proprietary or modern default is imported. The7minHalo/APEXhead-to-headdot-blot comparison is not substituted for the5minRNAseq labeling protocol.

## Molecular state versus readout

The local selected-state constructor distinguishes unmodified RNA, alkynylated RNA and clicked biotin-bearing RNA while preserving nucleotide positions. Coupling choices are supplied rather than predicted from sequence. Oxidized intermediate/regioisomer/linkage details remain unassembled, and the template state does not assert a universal RT mutation or obligate stall. PhotocatalystDBF remains a ligand associated with HaloTag protein, not an RNA sequence feature or inherited DNA barcode.

Affinity capture does not guarantee every selected molecule was labeled or every labeled RNA is recovered; background and carryover remain possible. The actual source bead/trizol separation has explicit residual fractions, while named kit internals have unresolved physical fates. Input/control and pulldown are compared computationally and are not physically pooled by normalization.

## Lineage and deferred work

The main explicitly cites earlier DBF-mediated labeling/alkyne–click chemistry as its frontend and compares with APEX-seq/CAP-seq; this supports component-strategy ancestry to the named photochemistry predecessors, not whole-library inheritance or an APEX recipe import. Those originals and historical KAPA/DirectZol procedures remain unreviewed. Exact library/run geometry, reactive adduct identities and full source completeness remain open. No finished schematic or confirmed missing-information claim.

## Bounded unlinked-page adjudication (2026-10-30)

🟢 Main85–93 supplies actual DBF-Halo ligand and propargylamine contributions, followed by green-light exposure and extracted-RNA CuAAC. The local graph now treats DBF and PA as molecular reagents. Photolabeling supplies the source light condition without a fresh duplicate DBF/PA addition. The CuAAC inventory exposes biotin azide, freshly prepared sodium ascorbate, THPTA, copper sulfate and Tris. This is an aggregate inventory grouping: packaging, number of original stocks and addition schedule remain unassembled. No documented single premix is asserted. Active copper speciation and the occupied RNA adduct/atom map are unresolved.

The Trizol and large-scale sodium-acetate/ethanol workups now carry molecular reagent roles. Source99's release supplies50ulPBS and150ulTrizol without claiming the biotin tag is cleaved. Source109's100ng library input is separated from the RNA remaining in the source10ul eluate; no total eluate mass, selected transfer volume or later stock use is invented.

The pending_originals item remains uncovered. Historical KAPA/DirectZol/photochemistry originals, full library/adduct geometry, input/control arrays and detailed QA remain unresolved obligations. Known contributor classes or a DNA endpoint cannot substitute for this scope. No graph-generated source inventory, source exclusion, modern kit or later protocol is used to force publication. Closed source scopes remain unchanged; no originals were acquired or re-opened during implementation.

## Physical recovery and kit follow-up

The published Methods separate the propargylamine incubation from the
subsequent light-driven conversion. The graph now tracks the incubation
as mixing, followed by the chemical labeling step. After streptavidin
selection, PBS/TRIzol elution yields separate RNA and magnetic bead
fractions. Only the RNA eluate feeds the subsequent Direct-zol cleanup.

The study names RNA HyperPrep and rRNA depletion without assigning a kit
catalogue number. The historical [KAPA KR1351 v4.21 data sheet](https://rochesequencingstore.com/wp-content/uploads/2017/10/KAPA-RNA-HyperPrep-Kit-with-RiboErase-HMR-Technical-Data-Sheet.pdf)
identifies a RiboErase version and specifies adapters supplied separately.
This identifies a candidate workflow but leaves the study kit and adapter
pair unresolved. No public reads were sampled.


The KR1351 guide (§§7–12) places first-strand synthesis, second-strand
synthesis and A-tailing, adapter ligation, and post-ligation cleanup before
library PCR. The graph shows only the conditional paired adapter-bearing
cDNA region entering PCR. The article does not pin the guide revision or
the separately supplied adapter stock, so the exact ligation and PCR
contacts remain open.

## Pre-enrichment input and pulldown libraries

The defining Results describe separate sequencing libraries from RNA before and after streptavidin enrichment. The graph now follows both materials to distinct library and sequencing endpoints. It places the input split after post-click recovery as an inference. The authors' later detailed method identifies this split in Basic Protocol 4 step 8 and prepares both libraries in Basic Protocol 6 step 16. The graph uses the defining article's library preparation settings and leaves the split amount and storage unassigned. [Defining Results and Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC8887463/), [Detailed method](https://pmc.ncbi.nlm.nih.gov/articles/PMC9097300/)

The bounded recheck covered defining Methods JATS 95–115, Results 177–181, Data Availability, supplementary legends Table S1–S4 and Figure S1, and the later method's Basic Protocol 4 step 8 and Basic Protocol 6 materials and steps 16–17. The source bundle was rescanned. The supplementary tables describe RNA enrichments, and motif hits belong to the sequence-enrichment analysis.

The later method lists KK8541 as an example and explicitly leaves the library construction strategy open. This supplies a vendor-document lead rather than identifying the deposited study libraries' depletion reagents, adapters or PCR primers. A follow-up should compare the KK8541 guide with the RiboErase guide already consulted. The original paper identifies GSE172281, and reads were left unsampled pending review of the applicable preparation sources. [GSE172281](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE172281), [KK8541 vendor guide candidate](https://rochesequencingstore.com/wp-content/uploads/2017/10/KAPA-RNA-HyperPrep-Kit-1.pdf)

## Shared end geometry in the two HyperPrep guides

Compared each guide’s Product Description (p. 2) and Library
Construction Protocol. KK8541 accepts RNA already depleted of rRNA.
KR1351 adds a built-in RiboErase workflow. Both describe first-strand
synthesis, second-strand dU marking and 3′ dA-tailing, ligation with
3′ dT-ended DNA adapters supplied separately, and bead cleanup before
amplification. The study names rRNA-depleted RNA HyperPrep but does not
identify which of these routes supplied its depletion reagents.
[KAPA KK8541 guide](https://rochesequencingstore.com/wp-content/uploads/2017/10/KAPA-RNA-HyperPrep-Kit-1.pdf)
[KAPA KR1351 with RiboErase guide](https://rochesequencingstore.com/wp-content/uploads/2017/10/KAPA-RNA-HyperPrep-Kit-with-RiboErase-HMR-Technical-Data-Sheet.pdf)

Both library branches now show the conditional dA-tailed duplex
and separately supplied dT end, followed by distinct ligation and
cleanup before PCR. The model leaves the study adapter bodies and
junctions, dU positions, study-specific selection and PCR contacts
unassigned. The actual depletion and pre-ligation workup remain open.
No study reads were sampled.

## Magnetic bead preparation and RNA recovery

The published Methods distinguish bead preparation before RNA is added
from the washes after binding. The schematic now follows the bead stock
through preparation, enrichment and three post-capture washes before
PBS and TRIzol release. The capture supernatant, bead-preparation washes
and post-capture washes have distinct paths.
[Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC8887463/)

The study reports Direct-zol cleanup of the PBS/TRIzol pulldown eluate
and recovery in 10 µL water. The candidate MiniPrep v1.1.0 guide
supports the inferred ethanol loading, column retention and wash order.
It lists optional on-column DNase and a larger elution volume. The
private schematic uses the study's reported volume. Exact kit revision
and DNase use remain open.
[Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC8887463/) ·
[Zymo MiniPrep v1.1.0, pp. 5–6](https://gannet.fish.washington.edu/seashell/bu-owl-halfshell/bu-git-repos/LabDocs/protocols/Commercial_Protocols/ZymoResearch_Directzol_RNA_MiniPrep.pdf#page=6)

Both candidate KAPA guides support paired dA/dT ligation junctions and a supplied amplification primer mix. The schematic now carries local, guide-qualified junctions through cleanup and the selected PCR copies in both input and pulldown libraries. The guide excludes the dU-marked strand from amplification while its physical fate remains unassigned. The study’s ordered adapters, primer bodies, and occupied sites remain open. [KAPA RNA HyperPrep, pp. 2 and 8](https://rochesequencingstore.com/wp-content/uploads/2017/10/KAPA-RNA-HyperPrep-Kit-1.pdf).

## Before- and after-pulldown RNA dot blot

The defining Methods' RNA dot blot section describes separate pre-pulldown and post-pulldown RNA samples spotted on Hybond-N+. Methylene blue reports total RNA and streptavidin–HRP detects biotin. The model routes those analytical portions to the blot and keeps both library stocks separate. The exact archived kit revisions and occupied adapter and primer contacts remain open. [Defining Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC8887463/).

Supplementary Tables S1–S3 report transcript enrichment and adjusted p-values, including the Fibrillarin result cited with Figure 3C. They are downstream datasets for this source review. Exact vendor revisions and native library contacts remain open.

## Source follow-up

The NovaSeq 2 × 150 acquisition in the published Methods is distinct from the kit-family post-PCR cleanup reference. The graph now tracks the selected sequencing contribution separately from any untransferred library material. Supplementary Table S4 reports LMB treatment enrichment estimates and does not specify the library stocks.

The 2020 KK8541 data sheet supplies HiFi HotStart ReadyMix separately from the library amplification primers. Both candidate PCR paths now retain that single ReadyMix allocation and its component roles. The authors’ later procedural publication cites KK8541 as an example. The exact stock used in the original deposited study remains open. [KAPA RNA HyperPrep guide](https://n-genetics.com/files/co/Documents/manual/kapa_13964.pdf)

The example H2B input and H2B pulldown libraries map to SRR14267817 and SRR14267821, respectively. The matched RunInfo lists both as paired NovaSeq 6000 runs averaging 302 bases per spot. The study Methods report PE150. Native cycle masks and index layout remain open. [GSE172281](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE172281) · [RunInfo](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=PRJNA722745)

## Scope of the later Halo-seq protocol

The later author protocol reports a three-minute KAPA fragmentation in
troubleshooting. Its Basic Protocol 6 leaves the enrichment strategy to
the reader. The original paper specifies rRNA-depleted input, a KAPA
RNA HyperPrep workflow and 14 PCR cycles. The later fragmentation
setting is a reference condition, and the original kit revision,
depletion workflow and occupied primer remain open.
[Later author protocol, Basic Protocol 6 and Troubleshooting](https://pmc.ncbi.nlm.nih.gov/articles/PMC9097300/)

## Depletion boundary in the library reference

The original Methods describe rRNA-depleted libraries. The workflow now
shows the candidate depletion boundary ahead of fragmentation on both
input and pulldown paths, using KR1351 only for the order. The original
depletion stock and the physical identity of the excluded fraction remain
unassigned.

The input and pulldown paths carry their respective RNA preparations
through the 100 ng allocation. The later authors' guide is evidence for
a kit-family example. The exact study depletion formulation, adapter
and index stocks still need source confirmation.

## Inferred TruSeq-type library and publication review (2026-12-20)

🟡 Under the 2026-12-20 rule for standard vendor chemistry, the separately supplied
KAPA adapters are drawn as a TruSeq-type dual-index Y adapter (P5, i5 window, Read 1
arm and 3′ dT; Read 2 arm, i7 window and P7 complement), and the KAPA Library
Amplification Primer Mix as P5 and P7 outer primers. The guide states that the
dU-marked second strand is not amplified, so the copied library follows the first cDNA
strand. Supporting evidence: the authors' later protocol (PMC9097300, cutadapt example)
trims `AGATCGGAAGAGCACACGTCTGAACTCCAGTCA` and `AGATCGGAAGAGCGTCGTGTAGGGAAAGA`, the
TruSeq Read 1 and Read 2 adapter read-through. The KAPA sheets do not print primer
sequences. The index configuration, index members and index-read cycles stay
unassigned; they are declared as unassigned sequencing roles.

The photochemistry predecessors were checked for procedural scope: the Methods state
"Halo-DBF was synthesized as previously described (20)" (Li et al. 2017, ACS Chem Biol,
[doi:10.1021/acschembio.7b00519](https://doi.org/10.1021/acschembio.7b00519); no open
full text found) and cite refs 20–21 for the oxidation mechanism. The schematic uses
the ligand as a supplied reagent and draws no adduct, so neither reference supplies a
step of the depicted route. The open route starts at the dA-tailed cDNA because the
fragmentation and cDNA steps carry no assigned sequence.
