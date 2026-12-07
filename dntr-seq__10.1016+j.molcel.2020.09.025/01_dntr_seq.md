# DNTR-seq

Zachariadis et al. (2020), *A Highly Scalable Method for Joint Whole-Genome Sequencing and Gene-Expression Profiling of Single Cells*. [Published article](https://doi.org/10.1016/j.molcel.2020.09.025)

## Published source recovery

The 28 October pass reached only the publisher's indexed summary. The journal-paginated version of record is now readable in a browser mirror, including STAR Methods pp. e1–e3. The inspected sections were the Key Resources Table and the nuclear separation, whole-genome and mRNA library procedures. The local bundle still has no extractable original. [Version-of-record mirror](https://www.researchgate.net/publication/346252820_A_Highly_Scalable_Method_for_Joint_Whole-Genome_Sequencing_and_Gene-Expression_Profiling_of_Single_Cells)

## Physical branches

- The cytosolic fraction transfers to another well plate, while the nucleus remains in the original plate. The paired libraries share cell provenance.
- The nuclear plate proceeds through protease treatment, tagmentation and same-well barcoding PCR. The genomic branch pools aliquots after PCR and performs two bead cleanups.
- The transferred cytosol proceeds through oligo-dT priming and template-switch reverse transcription, then preamplification with a lambda exonuclease treatment. Cleaned cDNA is sampled for tagmentation and a separate barcoding PCR, with its own pooled aliquots and bead cleanups.
- The mRNA branch delegates the Smart-Seq2 design to Picelli et al. 2014. The cited procedure establishes the tailed oligo-dT, template switch and universal preamplification design. The DNTR-seq Methods supply the local compartment, reagent and handoff choices. [Cited Smart-Seq2 protocol](https://doi.org/10.1038/nprot.2014.006)

The published Key Resources Table lists the universal PCR primer, modified TSO and three transposome oligos. It delegates the indexed families to Table S4, which is still pending along with the step-by-step supplement. The author’s later protocols.io v3 has a different date and requires its own applicability review. The protocol remains disabled pending the complete library model. Public reads were not analyzed.

The analysis repository cited by the paper links the study-era [DNTR-seq protocol](https://doi.org/10.17504/protocols.io.bdthi6j6). The direct PDF export identifies Version 1, dated March 20, 2020. Steps 8–11 describe genomic amplification, well pooling, two bead cleanups and an example NextSeq run. The indexed order list is delegated to the manuscript supplement, and the published Table S4 remains unread. [Version 1 PDF](https://www.protocols.io/view/direct-nuclear-tagmentation-and-rna-sequencing-dnt-bdthi6j6.pdf) · [Author repository](https://github.com/EngeLab/DNTRseq)

## Paired fraction handoff

The published STAR Methods section on single-cell separation and its following
whole-genome section (pp. e2–e3) place the oligo-dT and ERCC RNA in the initial
lysis mixture. The private model follows the single well into its two
physical fractions. The cytosolic aliquot moves to the receiving plate and
the intact nucleus stays in the original well. Only that retained nuclear
fraction enters Proteinase K treatment. Both fractions retain their shared
cell provenance. The model leaves fraction purity, the downstream library
architecture, and exact indexed products open.

## Nuclear tagmentation through quenching

The published Key Resources Table (p. e2) prints ME-A, ME-B and the
5′-phosphorylated ME-Rev. The private page now computes pairing of each
long adapter with the common reverse strand. It then follows the retained
genomic preparation through Proteinase K inactivation, tagmentation and
SDS quenching in the same well. A representative product shows ME-A
and ME-B transferred to opposite strands with the pre-PCR stagger.
The selected combination illustrates local geometry. The actual
end-combination distribution, Table S4 primer assignments and native
PCR products remain open. The separately collected cytosolic fraction
is still a distinct library input. No public reads were sampled.
[Published article mirror, STAR Methods pp. e2–e3](https://www.researchgate.net/publication/346252820_A_Highly_Scalable_Method_for_Joint_Whole-Genome_Sequencing_and_Gene-Expression_Profiling_of_Single_Cells)
