# ExSeq in the 50 µm mouse hippocampal slice

Alon et al., *Expansion sequencing: Spatially precise in situ transcriptomics in intact biological systems*, Science 371, eaax2656 (2021). The selected workflow is untargeted ExSeq from the 50 µm mouse hippocampal slice in Figures 1B and 2E. [Published article](https://doi.org/10.1126/science.aax2656) · [Published article and supplementary Methods](https://synthneuro.org/wp-content/uploads/2021/08/21-01-alon-FULL.pdf)

## Expanded RNA and cDNA

1. 🟢 The 50 µm specimen uses paraformaldehyde perfusion and post-fixation. LabelX anchors RNA in the swellable gel. After Proteinase K digestion and water expansion, the authors reembed the sample in an uncharged gel and chemically passivate the expanded matrix. The supplementary Passivation section describes EDC/NHS coupling of ethanolamine to gel carboxyl groups, followed by a separate borate-buffered ethanolamine treatment.
2. 🟢 The supplementary *Library preparation for in situ sequencing* section describes endogenous DNA removal before reverse transcription with SuperScript IV. The printed primer for the 50 µm slice is `/5Phos/TCTCGGGAACGCTGAAGANNNNNNNN`. The 15 µm slice has a different fixed arm.
3. 🟡 The linear cDNA retains the phosphorylated primer-derived 5′ end and extends from the random octamer into a variable tract copied from endogenous RNA. The octamer supplies a priming site. The precise transcript coordinate and RNA–DNA occupancy are open.
4. 🟢 The selected slice uses aminoallyl-dUTP in RT and post-RT fixation to anchor cDNA. RNase treatment removes RNA and Endonuclease V restricts cDNA size at incorporated inosine sites. CircLigase II then circularizes single-stranded cDNA. Exact processed strand ends and the circle junction remain unassembled. The observed mean of 76 bases describes the products.
5. 🟢 The supplementary Methods print the phosphorothioate-protected RCA primer as `TCTTCAGCGTTCCCGA*G*A` and name phi29 DNA polymerase. The fixed RT arm's reverse complement matches the printed RCA primer body. The authors cross-link the aminoallyl-modified RCA products with BS(PEG)9 and quench the reaction with Tris before sequencing. Full circle occupancy and concatemer repeat structure remain open.

## Optical and ex-situ readouts

The in-situ workflow anneals a sequencing primer, ligates fluorescent SOLiD probes, and images the gel-bound sample. Later rounds repeat cleavage, ligation and imaging with the source primer offsets. The 50 µm route includes phosphatase treatment before cleavage. The supplementary *Automated in situ sequencing* section specifies the T4 DNA ligase reaction. *Ex situ and in situ sequence matching* places the read at the sequencing primer’s 5′ end. ExSeq cites the original FISSEQ paper, which uses SOLiD sequencing by ligation, and its detailed FISSEQ procedure (Fig. 1b) shows adjacent primer and probe contacts on the RCA strand and regeneration of a 5′ phosphate after cleavage. The first ligation panel uses that regional geometry to show a probe 3′ hydroxyl joined to a primer 5′ phosphate. The joined strand remains in the gel during imaging. Footprint lengths, sequences and specimen-specific binding registers are unassigned in the drawing. Probe sequences and the full later-round states remain open. [FISSEQ article](https://doi.org/10.1126/science.1250212) · [Detailed FISSEQ procedure](https://pmc.ncbi.nlm.nih.gov/articles/PMC4327781/#F1)

The optical series precedes physical recovery of cDNA amplicons. The supplementary *Ex situ sequencing* section describes sequencing-primer stripping and washing, periodate digestion of the hydrogel, and purification of the recovered single-stranded amplicons. NEBNext second-strand synthesis, duplex cleanup, Nextera XT tagmentation, and index PCR then follow in that order. The 50 µm slice used a NextSeq 500 Mid Output v2 paired-end 2 × 150 run. The graph leaves exact finished adapter, index assignments and primer landing open. The in-situ read is matched computationally to a sequence dictionary from the recovered amplicons.

## Source review limits

This pass checked the published Figure 1 and supplementary *Library preparation for in situ sequencing*, *Automated in situ sequencing*, and *Ex situ sequencing* sections in the combined article/SI PDF. The ligation review also checked the cited FISSEQ article’s SOLiD readout and the detailed FISSEQ procedure’s Fig. 1b. ExSeq offset oligo orders remain open pending inspection of ExSeq Table S1 in the separate NIHMS1670746-supplement-Supp_Tables.xlsx workbook. The SOLiD probe formulation and historical Nextera XT and NEBNext second-strand documents remain follow-up targets.

### Ex-situ tagmentation quench

The [published supplementary Methods, Ex situ sequencing](https://synthneuro.org/wp-content/uploads/2021/08/21-01-alon-FULL.pdf#page=26) name Nextera XT for tagging the duplex DNA and the separate XT Index Kit for PCR. The [Illumina Nextera XT guide, 15031942 v07, p. 12](https://support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_nextera/nextera-xt/15031942_07_nextera-xt-product-documentation.pdf) places Neutralize Tagment Buffer after tagmentation and before indexed amplification. 🟡 The schematic inserts this inferred kit step without assigning the study's guide revision, quench implementation, or fragment junctions.

The ex-situ library now declares both acquired 150-base reads in its
sequencing plan. This follows the 50 µm mouse hippocampal specimen.
The separate 15 µm slice used MiSeq 2 × 300, and the optical in-situ
rounds have their own acquisition. Index acquisition remains unassigned.
[Published supplementary methods, Ex situ sequencing](https://synthneuro.org/wp-content/uploads/2021/08/21-01-alon-FULL.pdf#page=26)

The ex-situ workflow separates periodate digestion of the hydrogel from
mechanical dispersal before DNA recovery. The recovered amplicon is shown
as single-stranded. The NEBNext second-strand reaction creates the duplex
that carries through the next column cleanup into tagmentation. The views
leave the amplicon sequence, length and exact ends open.
[Published supplementary Methods, Ex situ sequencing](https://synthneuro.org/wp-content/uploads/2021/08/21-01-alon-FULL.pdf#page=26)

The supplementary Methods for the 50 µm route place DNase I heat inactivation and a PBS wash before reverse transcription. After the combined RNA digestion and cDNA size restriction, the gel receives two nuclease-free water rinses to remove phosphate before CircLigase II treatment. The graph follows the retained gel through both workups. [ExSeq supplementary Methods, PDF pp. 20–21](https://synthneuro.org/wp-content/uploads/2021/08/21-01-alon-FULL.pdf#page=20).
