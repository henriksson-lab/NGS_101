# GLOE-Seq: capture native 3′-OH termini before fragmentation

Sriramachandran et al. (2020), *Genome-wide Nucleotide-Resolution Mapping of DNA Replication Patterns, Single-Strand Breaks, and Lesions by GLOE-Seq*. [Published article](https://doi.org/10.1016/j.molcel.2020.03.027).

## Sources read in the capped pass

One reader, 28 October 2026; three originals: published PMC7276987 JATS (Introduction; Results “Development of the GLOE-Seq Method”, EndoSeq comparison; STAR Methods “GLOE-Seq Library Preparation”, sequencing and GLOE-Pipe); published Methods S1 (12 pages, oligos p4, steps y23–50/m22–28, notes7–17); published Supplemental Information Figure S1A, p2, inspected as a rendered original as well as extracted text. The merged mmc3 PDF is not a fourth independent source. Manifest confirms published article, not an author manuscript. Mandatory oligo scraper run; sequence/modification hits checked against Methods S1 and Figure S1. This is a capped pass, not a completed source/absence audit.

## What is distinctive

🟢 Capture the original free 3′-OH with a phosphorylated, biotinylated proximal adapter while the DNA remains otherwise intact. Sonication follows capture ligation, so new sonication ends do not define the captured break position. Mammalian lysis and ligation take place in agarose plugs; yeast uses gently extracted DNA. Both converge on steps29–50. SSBs and 3′ ends of DSBs can contribute: a read is not proof of an SSB. Lesion-specific nuclease treatments are separate optional front ends, not an assumed property of native-end libraries.

## Oligos, verbatim 5′→3′

Methods S1 p4. `*` is a phosphorothioate bond; NH2 is the 3′ amino modification; Bio is terminal 3′ biotin-dT. The six random splint bases are hybridization degeneracy, not a UMI or sequenced sample barcode.

| Name | Source sequence |
|---|---|
| 3898 splinter | CTACACGACGCTCTTCCGATCTNNNNN*N-NH2 |
| 3899 proximal | PO4-AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGTTTT-Bio |
| 3790 second-strand primer | CGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT |
| 3791 distal | GACTGGAGTTCAGACGTGTGCTCTTCCGATCT |
| 3792 distal | GATCGGAAGAGCACACGTCTGAACTCCAGTC |
| P5 | AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT |
| P7 | CAAGCAGAAGACGGCATACGAGAT(X)6GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT |

## Source-defined reaction order

1. 🟢 Optional lesion conversion occurs before denaturation: T4 endonuclease V plus APE1 for pyrimidine dimers, APE1 for AP sites, RNase H for ribonucleotides. These create a different analytical substrate from native-end capture. Yeast Okazaki-fragment experiment additionally dephosphorylates genomic DNA with Antarctic Phosphatase (STAR Methods), not a universal core step.
2. 🟢 Denature DNA and quench on ice. T4 DNA ligase seals the native 3′-OH to adapter3899 5′ phosphate;3898 bridges its end with six random terminal bases. Its 3′ amine prevents extension/ligation at that end; source specifies phosphorothioate near that end. Keep adapter annealing separate from covalent incorporation.
3. 🟢 Sonicate to about200nt, perform AMPure cleanups, capture biotin on streptavidin beads. Wash twice in SSC and once in20mM NaOH to remove the splinter. Heat elute at95°C. FigureS1 depicts loss of the biotin linkage upon release, but this pass does not assign a specific covalent cleavage product or chemically alter the DNA sequence on that basis.
4. 🟢 Primer3790 and Phusion FLASH synthesize the complementary strand; AMPure purification follows. NEBNext UltraII EndPrep performs end polishing/A-tailing. Distal adapter3791/3792 is ligated with the kit ligation mix; salt/PEG and two rounds of AMPure cleanup precede PCR. FigureS1 shows the terminal T/A junction; it is not a blunt adapter.
5. 🟢 Q5 with P5 and indexed P7 amplifies for eight cycles. Two AMPure cleanups and Qubit quantification finish the library. The six-base index is a selected P7 member, not a fixed study-wide value.

## Read layout and analytical coordinate

🟢 STAR Methods: NextSeq500, single-end, read lengths75/84/92/150/160 depending on run; seven index cycles for single-index libraries or8+8 for dual-index libraries. MethodsS1 prints a six-base P7-index family. Do not replace that family with an invented eight-base index or silently equate molecular index length and acquired cycles. Exact dual-index molecular architecture/run assignments remain open in this pass.

🟢 GLOE-Pipe explicitly states reads are reverse complements of captured fragments. It assigns the read5′ end to the opposite genomic strand. Direct mode reports the original fragment3′ terminal nucleotide; indirect mode shifts to the base immediately3′ of the break for treatments cleaving5′ of a lesion. The physical captured end and the computationally shifted lesion coordinate are different claims.

## Ancestry and boundaries

🟢 Results “Development”: Gansauge et al.2017 random-splinter/T4DNA-ligase approach is an explicitly cited molecular inspiration, applied here to intact heat-denatured DNA. It does not establish inheritance of all their library reagents or adapter sequences. OK-seq supplies a biological readout comparison.

The cited Reijns et al. protocol sonicates DNA and ligates its first
adapter before blocking pre-existing 3′ hydroxyls with terminal
transferase and ddATP. Endonuclease treatment then creates new ends
for splinter-mediated capture. GLOE-seq compares against that workflow
and captures existing 3′ hydroxyls before sonication. The cited
protocol therefore explains what the comparison measures. The
GLOE-seq preparation continues to follow its own Methods S1.

[Reijns et al. 2015, Overview and Figure 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC4876909/)

## Deferred, without absence claims

Full exact reaction validation, including native-end splint geometry across random sequence classes, bead-release chemistry and distal cohesive junction; individual run/index configurations; independent second reading. These are model/inspection tasks, not established omissions from the publication. A source-complete universal dual-index model is not justified by this capped pass.

### Retained AMPure beads through distal ligation

Methods S1 steps 39–46 keep the DNA eluate on the original AMPure beads. A 17 µl portion of that suspension enters end polishing, and the same suspension proceeds to distal adaptor ligation. Salt and PEG rebind the ligated DNA to the carried beads for the first post-ligation wash and elution. The second cleanup uses fresh AMPure beads. Step 47 specifies a 7.25 µl PCR aliquot from the resulting 20 µl eluate. The model leaves the fates of the untransferred portions unresolved.

[Published article and Methods S1](https://doi.org/10.1016/j.molcel.2020.03.027)

### Capture, splinter wash and release

Methods S1 steps 30–37 describe separate AMPure cleanups, streptavidin
capture with SSC washes, NaOH removal of the splinter, and collection of
the heated DNA eluate. The workflow now follows the bead-bound DNA between
these operations and gives each separated fraction its own destination.
The exact biotin-containing species in the eluate remains unassigned.

Gansauge et al. describe a related randomized splinter and biotinylated
donor, but their ssDNA2.0 method uses a warm splinter wash and a different
second-strand synthesis procedure. Those details establish the predecessor
scope without changing the source GLOE wash or copying step.
[ssDNA2.0 Methods and Figure 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC5449542/)

## Source follow-up

Published Methods S1 step 50 uses a Qubit fluorometer with dsDNA reagents to measure library concentration and prepare a 4 nM pool. The graph now represents measurement on the analytical aliquot and carries its concentration result into pooling separately from the retained DNA. Exact instrument read cycles and the study-specific index choices remain outside this revision.

Figure S1A places the distal 3′ dA on the strand initiated by primer 3790.
The ligation input shows the paired genomic region and this single-base
overhang alongside the 3791 T-overhang adapter. The genomic bases and the
length shown for that region are schematic.

Methods S1 step 40 marks QC sample 3 on the second-strand eluate before end polishing and distal-adapter ligation. Section E also describes that sample as a check of distal-adapter ligation. The graph leaves its withdrawal point open. For QC sample 4, the published Key Resources Table and Methods S1 Materials list 5067-4646 for the named Agilent 2100 High Sensitivity DNA kit. Agilent Quick Start Guide G2938-90322 lists 5067-4626. The model uses the named assay and leaves the study kit number unassigned. Figure S1B shows a TapeStation High Sensitivity DNA ScreenTape profile. Section E specifies the Bioanalyzer for QC sample 4. The graph follows the Methods S1 instruction and identifies the figure trace separately.

### Matched archive example

The yeast GLOE-seq record describes the study's proximal and distal adapter workflow and identifies the NextSeq 500. The article's five single-end read lengths and two index plans are study-wide options. The selected GEO record does not assign one length or index plan to that sample. The break orientation is assigned from the mapped Read 1 end after processing. [GEO GSM3939121, SRA experiment SRX6436835](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3939121)
