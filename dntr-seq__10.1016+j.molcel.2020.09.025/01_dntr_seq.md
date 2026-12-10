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

## Matched untreated HCT116 nuclear and cDNA libraries

Published Table S4 contains the two eight-base barcode fields for each well.
In the author's DNA and RNA analysis manifests, the untreated HCT116 cell
VZA01702.A13 appears as sample ordinal S577 for both libraries. Across the
384 wells in each manifest for VZA01702, the ordinal identifies the matching
well in plate 2 of the workbook. That correspondence supports the inferred
assignment of N213 `CAACCTTG` and S317 `CAGCAGTT` to this pair. The workbook
gives the index parts, and the Methods name the standard ME-A/ME-B adapters.
The preview shows inferred complementary contacts on each output of the
initial polymerase hold and follows both index intervals into the separate
pools. Complete ordered 5′ primer arms and native sequencing-primer landing
remain open.
[Published Table S4](https://ars.els-cdn.com/content/image/1-s2.0-S1097276520306559-mmc5.xlsx) · [DNA manifest](https://raw.githubusercontent.com/EngeLab/DNTRseq/0381b0e0398d258a1c29bd22a30e67df5d6a397a/cells_dna.tsv) · [RNA manifest](https://raw.githubusercontent.com/EngeLab/DNTRseq/0381b0e0398d258a1c29bd22a30e67df5d6a397a/cells_rna.tsv)

The genomic sample GSM4841301 and cDNA sample GSM4839637 deposit two
fixed 37-base reads each. The matched archive names NextSeq 500, and the
article Methods name NextSeq 550. The archive documents deposited mates.
The index acquisition and physical acquisition mask remain open. The
cDNA branch uses the reverse transcriptase reported for the screen
containing this untreated control. Public read sequence was not sampled.
[Nuclear run SRR12862603](https://www.ncbi.nlm.nih.gov/sra/SRR12862603) · [Cytosolic run SRR12861158](https://www.ncbi.nlm.nih.gov/sra/SRR12861158)

## Index-copy continuity in both libraries

Each representative indexed duplex now comes from consecutive copies of
the checked 3′ primer-handle contacts. The first indexed copy carries
the opposite transferred handle. The second primer can contact that
copied handle and place its own Table S4 well-index interval. The
model carries each recovered DNA or cDNA duplex into its own pool.
Unknown 5′ primer arms remain symbolic, and the two independently
sequenced libraries retain their own archive evidence.
[Published Methods](https://doi.org/10.1016/j.molcel.2020.09.025)
[Published Table S4](https://ars.els-cdn.com/content/image/1-s2.0-S1097276520306559-mmc5.xlsx)
