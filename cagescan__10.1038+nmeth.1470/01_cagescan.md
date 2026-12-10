# CAGEscan — research notes

Plessy *et al.*, *Nature Methods* (2010),
[10.1038/nmeth.1470](https://doi.org/10.1038/nmeth.1470),
[original author manuscript PMC2906222](https://pmc.ncbi.nlm.nih.gov/articles/PMC2906222/).
The earlier note's PMC2900199 citation was a repository error.

## Originals inspected

- 🟢 Actual main Results lines 111–115 and Figure 1 distinguish CAGEscan from nanoCAGE.
- 🟢 Actual Online Methods, `nmeth.1470_supp_NIHMS207200-supplement-supplement_1.pdf`:
  inherited nanoCAGE RT conditions plus CAGEscan-specific Methods, text 1–118, and paired-end
  processing 225–241. This is a separate original from the main article's Results.
- 🟢 Original Supplementary Table 8, MOESM315 PDF p.26, text 5134–5170: all eight CAGEscan
  oligos, including the custom paired-end sequencing primers. Both source text and the
  rendered original table were inspected independently twice.
- 🟢 Rendered original Online Methods printed p.17 (PDF p.3) was checked for primer units.
- Round 2026-10-17-breadth-first-07 re-read Online Methods text 1–118 and 225–241,
  Table 8 text 5134–5170 and author-manuscript JATS Results line 115 / Fig. 1 legend 324.

The oligo scraper was run before reading the full source bundle. Remaining supplements,
linked references and vendor instructions are not all dispositioned; this is a bounded audit.

## Source-owned route

Random N6 priming and preferential template switching at capped RNA use the published
TSO, with an inline three- or six-base DNA sample barcode and terminal RNA `rGrGrG`.
CAGEscan substitutes SuperScript III or PrimeScript for the nanoCAGE SSII enzyme and
cleans first-strand material using RNAClean XP.

The source then specifies two PCR stages, each with a pilot quantitative PCR:

1. A 1.2-µL pilot aliquot of the named 30-µL first-strand pool informs cycle selection;
   a 3-µL aliquot goes to Ex Taq HS semi-suppressive amplification. The model computes
   the residual pool and leaves its later handling unresolved.
2. AMPure XP cleanup and a 1% agarose purity check of the recovered DNA (Methods text
   92–94; aliquot volume not stated, modelled as a QC aliquot since round 07) are followed
   by an 8-ng adapter-PCR pilot and the remaining 20-ng
   production reaction. This PCR introduces the paired-end sequencing ends and replaces
   the interfering semi-suppressive reverse end.
3. A second AMPure XP cleanup precedes the source 5-of-30-µL agarose-gel check and
   concentration adjustment for Genome Analyzer II sequencing. The gel check is QC,
   not preparative gel selection.

The graph keeps cap-linked cDNA, other first-strand templates and primer artifacts as
**separate molecular classes**. Semi-suppressive PCR disfavors short/homoadapter templates;
it does not physically discard every artifact. Removed bead-cleanup fractions and QC
aliquots have separate fates. CAGEscan does not inherit nanoCAGE's EcoP15I cleavage/ligation.

## Eight published oligos and unfinished assembly

All eight source oligos remain displayed on the schematic. Six structural inputs have
local molecular states: RT handle plus N6, TSO handle plus variable inline barcode and RNA
tail, both semi-suppressive primers and both final PCR primers. The barcode has structured
sample-identifier meaning; there is no invented eight-base instrument index.

Table 8 prints `TAGTCGAACGAAG...` in the RT primer and `TAGTCGAACTGAAG...` in the
semi-suppressive reverse primer. The difference is preserved. A shorter exact 3′ match
exists, so this is not classified as a proven ordered-oligo error.

Both custom sequencing primers are source-positive. Their complete assembled landing
geometry, exact study barcode members and instrument cycle counts remain model questions.
The selected first DNA copy and both later-cycle semi-suppressive sites have checked geometry.
The adapter-replacement PCR and sequencing endpoint remain unresolved in the model.

## Representative semi-suppressive PCR (🟡)

From Table 8 and Online Methods pp. 16–18, the graph checks the 23-base semi-suppressive
forward primer on a selected template-switched first strand. The forward copy yields a duplex
with an inward reverse-primer site whose exact 3′ footprint is 15 bases. The graph derives the
representative later-cycle amplicon from those sites and the full two primers. That amplicon
supplies the template view for adapter-replacement PCR, whose inward final-forward candidate
is shorter than its alternative match of opposite orientation in the semi-reverse arm. Native
insert and junction bases, the barcode member and the distribution of molecular classes remain
unassigned.

## Inferred primer contacts on the candidate amplicon

The two Table 8 sequencing primers have unique, full-length contacts on opposite
strands of the computed inward-PCR product. Read 1 starts immediately in the inline
three- or six-base template-switch barcode and proceeds toward the cap-linked insert.
Read 2 starts in the random N6 region and proceeds into the downstream insert. The
template-switch junction bases remain unassigned.

The candidate uses a 15-base forward contact and an 18-base reverse contact on the
semi-suppressive precursor. The reverse primer replaces the upstream semi-suppressive
sequence, in keeping with the Online Methods. A separate 16-base forward-primer match
in the opposite orientation leaves native final PCR occupancy open. The diagrams
therefore show both sequencing contacts as conditional on the inward product. Barcode
members across the study and the instrument cycle mask remain open.

Supplementary Table 1 matches the HepG2 cytoplasmic library I75 to
[DRX000214](https://www.ncbi.nlm.nih.gov/sra/DRX000214). The associated DRR000409
record names the Genome Analyzer II and describes a 72-base spot. It records
`TTT` as a three-base technical barcode, labels the next three bases adapter,
and gives 30 and 36 bases for the application reads. This is the archive's split
of one library. It leaves the molecular origin of the adapter-labelled bases
and instrument settings open.

## Published correction to primer concentration units

The initial Online Methods give **100 mM** per semi-suppressive primer and
**200 mM** per adapter-replacement primer. The publisher corrected the units on
6 October 2010. The corrected Online Methods give **100 nM** and **200 nM**,
respectively, in the corresponding pilot and production PCRs.
[Publisher change history](https://www.nature.com/articles/nmeth.1470#change-history)

## Readout and remaining sources

One custom paired-end read enters at the cap/TSO-derived end, including the inline barcode;
the other enters from the random-primer-defined downstream end. Genome Analyzer II is
explicitly named. Paired-end alignment, rDNA alignment exclusion and collapsing identical
mapping pairs are computational operations, not physical library purification.

The Online Methods associate SRA008390 with the nanoCAGE tags. The HepG2
CAGEscan section describes paired FASTQ and processed EdgeExpressDB alignments.
The matching raw HepG2 CAGEscan run has yet to be verified.

Reference 16 explains Genome Analyzer bridge amplification and paired-end
sequencing on opposite strands. The CAGEscan Online Methods supply the
library-preparation route and Supplementary Table 8 supplies the two custom
sequencing primers. The graph shows them as separate instrument inputs.
Exact primer contacts and the acquired cycle mask remain open. The
remaining source review includes the cited nanoCAGE/RT methods,
manufacturer instructions for RNAClean XP and AMPure XP, and the
rest of the supplement. [Bentley et al., Fig. 1](https://www.nature.com/articles/nature07517.pdf)

The final adapter-replacement PCR now shows one checked contact on the representative semi-suppressive amplicon. The Table 8 reverse primer pairs over 18 terminal bases across the RT-side boundary. The forward-primer register and whole reaction remain unresolved. [Defining paper and corrected Supplementary Table 8](https://doi.org/10.1038/nmeth.1470)

## Pilot and production amplification programs

The Online Methods (printed pp. 17–18, text lines 83–112) distinguish
two pilot reactions from their production PCRs. The semi-suppressive
pilot runs 40 cycles to inform the production cycle count. For adapter
replacement, the Methods print a separate lower-temperature annealing
cycle followed by 20 amplification cycles and direct the production
reaction to use the same program. The graph records those conditions
on the four reactions without routing pilot products into production.
[Defining paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC2906222/)

## Final-library analytical checks

The associated manuscript’s Supplementary Methods, final CAGEscan PCR paragraph (NIHMS207200 supplement text lines 108–115), report a 1% agarose gel check of 5 μL from 30 μL of cleaned library and an ND-1000 spectrophotometer measurement. The exact aliquot used for spectrophotometry is open. The same paragraph specifies adjustment of the library to 10 nM before Genome Analyzer II sequencing at 10 pM final concentration. The graph records the stock adjustment and acquisition concentration without assigning dilution volumes or denaturant.

## Source follow-up

The printed Table 8 final forward primer has a compatible 15-base terminal register on the bottom strand of the computed semi-suppressive amplicon at the TSO-side boundary. It also has a 16-base complementary match on the opposite strand of this representative duplex. The public workflow shows the shorter register as a conditional contact. Study occupancy and the final full primer-to-product relation remain open.


The semi-suppressive pilot and production reactions start on recovered first-strand cDNA. The separately displayed two-primer register belongs to the modeled first forward copy. The final adapter PCR still checks a single reverse contact on its actual recovered semi-suppressive duplex.

The production semi-suppressive PCR now includes the representative founding
forward copy on the recovered first-strand pool. The later primer geometry
uses the resulting duplex. The pilot qPCR remains a separate analytical
aliquot with unresolved template occupancy.
