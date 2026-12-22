# DRAP3R — endogenous poly(U) RNA

[Defining publication](https://doi.org/10.1038/s41467-025-68230-1) (Nat Commun 2025, [PMC12775064](https://pmc.ncbi.nlm.nih.gov/articles/PMC12775064/)).

## Source evidence

🟢 Reviewed the published Methods for DRAP3R library preparation and Results accompanying Figure 1. In the [published Supporting Information](https://pmc-oa-opendata.s3.amazonaws.com/PMC12775064.1/41467_2025_68230_MOESM1_ESM.pdf), inspected Figure S1a and the original rendering of Supplementary Table 4, p. 18. The adapter section of that table prints the complete oligo orders:

| Order | Sequence as printed |
| --- | --- |
| Oligo A | `/5PHOS/GGCTTCTTCTTGCTCTTAGGTAGTAGGTTC` |
| Oligo B-TN | `GAGGCGAGCGGTCAATTTTCCTAAGAGCAAGAAGAAGCCAAAANN` |

🟢 These are the Oxford Nanopore sequence-specific custom RTA design ([DSS_9197 revK](https://nanoporetech.com/document/direct-rna-sequencing-sequence-specific-sqk-rna004)): the same Oligo A, and an Oligo B whose 3′ T10 the user replaces with a target-specific end. DRAP3R replaces the T10 with `AAAANN`; the annealing buffer and 1.4 µM concentration match the ONT instructions.

🟡 The two orders form a 20-base-pair stem. Oligo B-TN has a 19-base 5′ arm and a six-base 3′ targeting end. Figure S1a identifies the target as poly(U) RNA. The Methods use “poly(T) RNAs” for that target and write the DNA targeting end as 3′-NNAAAA-5′. The page uses RNA poly(U) terminology and records the wording as a published discrepancy, together with the Methods' kit name “RNA-SQK004” (the ONT kit is SQK-RNA004).

## Delegated procedures (read 2026-12-21)

🟢 [Dynabeads mRNA Purification Kit guide MAN0015808 Rev. A.0](https://assets.fishersci.com/TFS-Assets/LSG/manuals/MAN0015808_Dynabeads_mRNA_Purification_UG.pdf): oligo(dT)25 beads capture poly(A) RNA; RNA without a poly(A) tail stays in the supernatant removed after binding. The study keeps that first supernatant.

🟢 [RiboMinus Human/Mouse Transcriptome Isolation Kit guide MAN0000473 (2011)](https://assets.thermofisher.com/TFS-Assets/LSG/manuals/ribominus_human_mouse_man.pdf): 10 µg RNA is hybridized with biotinylated LNA probes to 18S and 28S rRNA, which are removed on streptavidin beads; the supernatant (RiboMinus RNA) keeps non-polyadenylated RNA, tRNA and 5S/5.8S rRNA. Ethanol precipitation is one of the kit's concentration options, as used by the study.

🟢 [ONT SQK-RNA004 guide DRS_9195 revL](https://nanoporetech.com/document/direct-rna-sequencing-sqk-rna004): the RTA ligation uses NEBNext Quick Ligation Reaction Buffer, RCS or water, murine RNase inhibitor, RTA and T4 DNA ligase; the RLA ligation uses the buffer, RLA and T4 DNA ligase, each followed by a bead cleanup. The study substitutes SuperScript III for the guide's RT enzyme, adds RNase A and proteinase K after RT and uses 2× AMPure XP for all purifications. Standard vendor chemistry: the exact study-era revision is not required (user rule 2026-12-20). The study does not state the order of the RNase A/proteinase K treatment relative to the post-RT bead cleanup; the page places the cleanup after proteinase K (🟡 inferred).

The kit internals only reject material; none of them changes the retained RNA. The superseded bioRxiv preprint (10.1101/2025.03.07.641986) was fetched automatically and is not used.

## Endogenous preparation and readout

🟢 The source removes poly(A) RNA with Dynabeads and keeps the first supernatant. After recovering that fraction by ethanol precipitation, it selects 10 µg for RiboMinus depletion and precipitates the RNA again. Following Qubit quantitation, 500 ng enters the modified SQK-RNA004 process.

🟢 The authors anneal the custom DRAP3R duplex and substitute it for RTA in the first ligation, omitting the polyadenylated RCS calibration strand. The library then goes through SuperScript III reverse transcription, RNase A digestion of unprotected single-stranded RNA, and proteinase K treatment. RLA motor-adapter ligation follows the ONT protocol, with AMPure XP for purification.

🟡 The page follows a representative RNA with a terminal oligo(U) end. The B-TN AAAA tract aligns its 3′-OH with the 5′ phosphate of Oligo A; the output shows the inferred sealed junction. The protective cDNA primer is modelled as the co-present B-TN strand. The RNA bases facing B-TN NN and the cDNA extent are placeholders. The RLA follows the Oligo A 3′ arm; ONT does not publish its strands or motor, so the library strand declares a native 5′ end and an undisclosed 3′ adapter (library-ends exception, user decision 2026-12-21), with the 30 Oligo A bases drawn before the adapter.

🟢 The RNA is the sequenced strand. The RNA-specific flow cell runs on MinION Mk.1b for 24 hours. MinKNOW disables the quality score filter and lowers its minimum retained read length to 20 nucleotides. The production route contains reverse transcription and no PCR. PCR for IVT controls belongs to a separate preparation.

## Remaining open points

The RLA strands, motor and exact ligation register are not published by ONT. The study-era kit revisions are not stated. The loaded mass and volume are not stated. No reads were sampled; the published project contains separate applications and no archive run is assigned to the selected host RNA model.
