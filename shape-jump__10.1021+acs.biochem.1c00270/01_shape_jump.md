# SHAPE-JuMP

Christy et al. (2021), *Direct Mapping of Higher-Order RNA Interactions by SHAPE-JuMP*, DOI https://doi.org/10.1021/acs.biochem.1c00270 .

## Source scope and access

🟢 The published article and its ACS-deposited supplement establish the
preparation described below. The cassette and primer orders require
further review of the cited methods and their applicability. The
author-manuscript attachments on PMC previously returned download gates.
A private schematic is available for this partial review.

## Physical chemistry versus deletion readout

TBIA bifunctional2′OH acylation links two actual proximal RNA nucleotides; single-end hydrolysis can also yield monoadducts. IA creates monoadduct controls, with DMSO/no-reagent controls separate. All four nucleotide types can carry selected2′OH reactions. Source RT-C8 traverses selected crosslinks, producing cDNA deletions; the physical RNA is **not deleted** by an RT jump. Background cDNA deletions also occur in IA/no-reagent samples, so a deletion is not proof of a crosslink.

The local RNA constructor retains exact supplied RNA, crosslink and monoadduct identities. Its complementary DNA function receives a strictly descending explicit template-coordinate path. This is a selected-copy relation, not a prediction of jump boundaries, non-templated additions, exact skipping of crosslink-anchor residues, efficiency, structure or false-positive rate. Background controls can accept the same explicitly selected copy path without asserting a covalent link.

## Source preparation

Source synthetic PCR-generated DNA templates include5′/3′ structure cassettes. T7 transcription37°C4h precedes TURBO DNase and RNACleanXP purification into0.5xTE; DNase digestion products remain until actual cleanup. Refolding uses95°C1min/ice5min/37°C30min and target-specific buffers: P546, RNaseP/MBox, VS and groupII do not share one universal salt/Mg recipe.

For the main assay,5pmol folded RNA receives40mM TBIA or IA stock/neatDMSO at10:1vol:vol; TBIA37°C15min versus IA/no-reagent37°C30min. G50 desalting precedes3′ cassette-primer annealing95°C1min/ice and RT-C8/Mg2+65°C4h. RNA templates/unextended primer/reagents remain physical companions after RT; post-RT G50 desalting is not an invented RNA hydrolysis. In particular, the NaOH step printed for a separate Marathon enzyme-screen branch is not transferred into RT-C8's main assay.

Q5HotStart two-stepPCR:12µl from50µlRT reaction into25cyclePCR,1:1Ampure removal of excess primer; firstPCR diluted0.5ng/µl,1ng into10cycleTruSeq-indexed PCR, then1:1Ampure removal of short products. Each source aliquot has an explicit unallocated companion. Ordered primers, sample indexes and cassette geometry remain open.

Source142 reports MiSeq300nt kit forP546/MBox/VS,500nt forRNaseP and600nt forgroupII. These are kit sizes; actual R1/R2 cycle allocation and primer landings are not invented. Molecular deformation/crosslink graph is separate from alignment, reference-coordinate deletion calling and downstream3D restraints. Enzyme/reagent screen variants and RNA targets stay branches, not new catalogue methods.

## Ancestry and remaining scope

Source explicitly derives RT-C8 from RT521K. The structure-cassette citation is Merino et al.2005 (ref5, DOI10.1021/ja043822v), and the two-stage PCR citation is Smola et al.2015 (ref52); neither is the registered Siegfried2014 SHAPE-MaP defining paper. SHAPE-MaP reverse-transcription conditions are named for a separate MMLV-M screen branch. The study cites those protocols for particular components. The cassette original and the study-specific library primer assignments remain open.

## Bounded unlinked-page adjudication (2026-10-30)

🟢 Associated Methods128 supplies2.5mM each NTP and the transcription buffer separately from T7 polymerase. These contributors are now distinct molecular/buffer classes in the local graph. The main5pmol folded-RNA allocation, molecular TBIA/IA/DMSO input and source-specific reaction time are explicit. The no-reagent control and first-PCR dilution no longer claim a covalent change. Controls remain separate invocations, not an invented shared physical pool.

🟢 Methods136 places10pmol cassette-primer annealing before RT-C8, then adds the actual200uM dNTP and Mg-containing RT buffer/catalyst classes. The RT step consumes that already primed preparation without a second fresh primer dose. The two Q5 PCR stages now declare positive nucleotide/buffer functional contributions while leaving composition, doses and packaging unreviewed; no RT or dUTP recipe is inherited. Known final amplified DNA library kind survives cleanup.

At this checkpoint the graph recorded unresolved cassette, library and
RT-C8 references. It modeled independent preparations for the reported
parallel replicates and left acquisition cycles unassigned.

## Two-step PCR source follow-up, 3 December 2026

The associated Methods line 136 establishes TruSeq barcoding in PCR2 and leaves the index-bearing primer unspecified. Smola et al. 2015, Reagent Setup and Procedure 20A, describes a barcoded universal forward primer for its own two-step design. SHAPE-JuMP cites the two-step approach and uses different amplification and cleanup conditions. The model records barcoding at the reaction level pending review of the study-specific primer orders. The cassette source and exact study-specific primer orders remain open. [Cited two-step protocol](https://pmc.ncbi.nlm.nih.gov/articles/PMC4900152/)
## The first PCR product becomes the index-PCR substrate

The accepted manuscript's “Crosslinking, reverse transcription, and
sequencing library preparation” Methods describe both first-round primers as carrying Illumina adapter sequence. The second
round uses primers complementary to those ends. The model carries the
selected first-round duplex with primer-derived ends through bead cleanup,
dilution and the input aliquot for index PCR. The drawn widths are
schematic. The cited Smola et al. protocol's simple RNA-specific workflow
and Tables 1–2 document the two-stage architecture. They leave the exact
SHAPE-JuMP orders, target-specific segments and study-selected index
members open. The subsequent published-source review confirms the same two-stage architecture.
[Accepted SHAPE-JuMP manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC8256721/)
[Cited two-step PCR protocol](https://pmc.ncbi.nlm.nih.gov/articles/PMC4900152/)

## Published-source follow-up

The [publisher-layout article](https://weekslab.org/wp-content/uploads/sites/4127/2021/09/2021_tc_bch.pdf)
confirms the transcript preparation, JuMP workflow, and the target-specific
MiSeq kit choices in the Methods on pages 1978–1979. The
[ACS supplement](https://doi.org/10.1021/acs.biochem.1c00270.s001) is
available through the publisher’s Figshare deposit. Its Table S1 describes
structure-model RMSD values. The previous note about a pending sequence
table was based on the unopened supplement. Reference 5 is the relevant
cassette source, and reference 52 supplies the two-stage library design.
Exact applied orders and read-cycle assignments still require review.
A private preview can now be built from the protocol graph.

## Selected P546 route and matched archive

The preview follows the TBIA-treated Tetrahymena P546 intron-domain
preparation. The visible P5b tract agrees between Figure 6A and the
referenced 1GID structure sequence. A representative cDNA retains its
complement through both PCR stages. Deletions are called on the cDNA
alignments. The original RNA retains its nucleotide inventory, and
the depicted tract has no assigned crosslink or deletion boundaries.
[Published article](https://weekslab.org/wp-content/uploads/sites/4127/2021/09/2021_tc_bch.pdf) · [PDB 1GID](https://www.rcsb.org/structure/1GID)

The Methods specify a 300-nt MiSeq kit for P546. The matched TBIA
replicate, SRR13290897, stores two variable-length reads with means
144.35 and 148.92 bases. The cassette orders, instrument cycle mask,
native primer geometry and index acquisition remain open.
[Selected SRA experiment](https://www.ncbi.nlm.nih.gov/sra/SRR13290897)

### Adapter stages and read interpretation

The published JuMP Methods specify an adapter-bearing primer pair for the
first PCR and TruSeq sample barcoding in the second. Reference 52, the Smola
et al. associated manuscript’s Small RNA Workflow and Table 1, shows how
the two adapter-adding steps are separated and gives a six-base barcode for
its own UniFwd primer. The P546 model leaves the actual primer orders and
arm lengths unassigned. The first- and second-stage drawings show these
ends symbolically. The RT primer in the graph comes from the existing
annealed preparation.

The selected P546 archive has two variable stored reads. The analysis uses
trimmed cDNA sequence to call deletions against the RNA reference. Such a
deletion is an observation in the cDNA alignment. Background deletion is
possible in control libraries.
[Published JuMP Methods, pp. 1978–1979](https://weekslab.org/wp-content/uploads/sites/4127/2021/09/2021_tc_bch.pdf) ·
[Cited Smola et al. workflow and Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC4900152/)

## Smola 2015 published version read; cassette source still needed, 2026-12-22

🟢 The published Smola et al. 2015 protocol (reference 52; user-supplied PDF) prints in Table 3 the two-step primers that the author manuscript gives in its Table 1: Step1Fwd `GACTGGAGTTCAGACGTGTGCTCTTCCGATCTNNNNN[RNA-specific]`, Step1Rev `CCCTACACGACGCTCTTCCGATCTNNNNN[RT primer]`, UniFwd `CAAGCAGAAGACGGCATACGAGAT[Barcode]GTGACTGGAGTTCAGAC` and UniRev `AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCG`; Table 4 lists the 6-nt TruSeq barcodes. 🟡 The SHAPE-JuMP model now draws these as inferred bodies of the cited two-step PCR (Christy et al. do not print their own primer orders). The 5′ structure-cassette contact ([RNA-specific]) and the 3′ structure-cassette RT primer ([RT primer], also the RT primer) remain open. MOESM265 is the deletion-alignment Supplementary Figures PDF, identical to the copy already on disk.

🟢 Published error: Smola Table 3 gives UniRev the purpose “Completes the Illumina adapter on the 5′ end of the amplicon”, the same as UniFwd, although UniRev extends the Step1Rev end that the table places at the 3′ end. Now declared as a `SourceDiscrepancy` on the SHAPE-JuMP page (the earlier extra-register row was removed); sequences are unaffected.

## Merino 2005 read: cassettes and RT primer, 2026-12-22

🟢 Merino et al. 2005 (reference 5; user-supplied publisher PDF), Figure 7B read from the page rendered at 500 dpi:

- 5′ structure cassette (5′ linker, −14…−1): `GGCCUUCGGGCCAA`
- 3′ structure cassette: 3′ linker `UCGAUCCGGUUCGCCGGAUCCAAAU` (+1…+25; +10 and +20 labels match) and RT primer binding site `CGGGCUUCGGUCCGGUUC`
- RT primer (Methods, Primer Extension): `5′-GAACCGGACCGAAGCCCG` — pairs with the binding site over all 18 nt (computed).

The T7 promoter and the template PCR primers are drawn in Figure 7B but their sequences are not printed.

🟡 Christy et al. say only that the IDT templates carry 5′ and 3′ structure cassettes (ref. 5) and that a “primer specific to the 3′ structure cassette” (ref. 5) primes RT; the model uses the Merino sequences for both. Smola Table 3 windows are filled from the cassette: Step1Rev `[RT primer]` = the RT primer; Step1Fwd `[RNA-specific]` = the 14-nt 5′ cassette (DNA). Smola asks for a 15–20-nt sense window, so the study primer may extend into the first P546 bases; this is stated on the page. The page therefore draws a complete inferred library: P5 + Read 1 + NNNNN + RT primer + cDNA … 5′-cassette complement + NNNNN + Read 2 site + TruSeq barcode (member unknown) + P7. Read 1 reads the RT-primer end; Read 2 reads the 5′ cassette and the RNA 5′ end. P546 bases other than the P5b tract remain placeholders (construct boundaries are not printed).

🟢 NIHMS1716012 Supporting Datasets: the published article’s Supporting Information note states that the data sets contain deletion locations and rates, DMD restraints with model centroids and PyMOL session files. These are analysis outputs; nothing procedural is assigned to them, so the archive is not needed for the schematic (recorded as not relevant in the source review).

Open: T7 promoter sequence, exact Step1Fwd window, barcode members, MiSeq cycle counts and the index read.
