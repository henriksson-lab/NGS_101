# DRAP3R — endogenous RNA

[Defining publication](https://doi.org/10.1038/s41467-025-68230-1).

## Source evidence

🟢 Reviewed the published Methods for DRAP3R library preparation and Results accompanying Figure 1. In the [published Supporting Information](https://pmc-oa-opendata.s3.amazonaws.com/PMC12775064.1/41467_2025_68230_MOESM1_ESM.pdf), inspected Figure S1a and the original rendering of Supplementary Table 4, p. 18. The adapter section of that table prints the complete oligo orders:

| Order | Sequence as printed |
| --- | --- |
| Oligo A | `/5PHOS/GGCTTCTTCTTGCTCTTAGGTAGTAGGTTC` |
| Oligo B-TN | `GAGGCGAGCGGTCAATTTTCCTAAGAGCAAGAAGAAGCCAAAANN` |

🟡 The two orders form a 20-base-pair stem. Oligo B-TN has a 19-base 5′ arm and a six-base 3′ targeting end. The terminal variable bases provide targeting flexibility. Figure S1a identifies the target as poly(U) RNA. The Methods use “poly(T) RNAs” for that target and write the DNA targeting end as 3′-NNAAAA-5′. The draft uses the RNA poly(U) terminology from Figure S1a and the ordered DNA strand from Table 4.

## Endogenous preparation and readout

🟢 The source removes poly(A) RNA with Dynabeads and keeps the first supernatant. After recovering that fraction by ethanol precipitation, it selects an aliquot for RiboMinus depletion and precipitates the RNA again. Following Qubit quantitation, the selected material enters the modified SQK-RNA004 process.

🟢 The authors anneal the custom DRAP3R duplex and substitute it for RTA in the first ligation, omitting the polyadenylated RCS calibration strand. The library then goes through SuperScript III reverse transcription, RNase A digestion of unprotected single-stranded RNA, and proteinase K treatment. The source delegates RLA motor-adaptor ligation to the historical ONT protocol and uses AMPure XP for purification.

🟡 The draft follows a selected RNA with a terminal poly(U) footprint. The B-TN targeting end aligns its RNA 3′-OH with the 5′ phosphate of Oligo A. The output shows their inferred sealed junction. The protective cDNA primer is modelled as the co-present B-TN strand. The complete substrate distribution and native terminal sequence remain open. Reagent grouping in the graph describes inventory, with preparation and addition schedules still open.

🟢 The RNA is the sequenced strand. The cited RNA-specific flow cell runs on MinION for 24 hours. MinKNOW disables the quality score filter and lowers its minimum retained read length to 20 nucleotides. The production route contains reverse transcription and no PCR. PCR for IVT controls belongs to a separate preparation.

## Remaining source review

The study-era SQK-RNA004 instructions and cited Dynabeads and RiboMinus instructions are deferred. The exact RLA ends, motor-bound structure, final read landings and several reagent details remain open. The Source Data workbook inspected in a prior round is an analysis workbook. Public reads remain unsampled pending review of the cited procedural sources.

## Protective cDNA and RLA handoff

The published Methods place RLA ligation after SuperScript III synthesis,
RNase A treatment and proteinase K treatment. The private page now follows
a representative B-TN-primed RNA/cDNA interval through that handoff. The
available SQK-RNA004 guide identifies the RLA stock and T4 DNA ligase for
the corresponding reaction. The study overrides the guide's cleanup by
specifying 2× AMPure XP. The actual historical revision and physical
adapter-facing junction remain open.
[Published DRAP3R Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12775064/) · [ONT SQK-RNA004 guide, section 3](https://nanoporetech.com/resources/technique/targeted-sequencing/document/direct-rna-sequencing-sqk-rna004)

The private first view follows the endogenous RNA from the selected
input through its RNA/cDNA interval and into the motor-adapter handoff.
Read 1 reports the RNA strand from its captured 3′ end. The MinKNOW
20-nucleotide cutoff describes read retention and leaves read length
variable. The graph source inventory now covers the paper's stated
stock identities and transitions. Historical Dynabeads, RiboMinus and
RNA004 procedures and the native RLA contacts remain open. The
published project contains separate applications, and this pass assigns
no archive run to the selected host RNA model. No reads were sampled.
