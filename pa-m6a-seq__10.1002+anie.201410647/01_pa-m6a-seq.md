# PA-m6A-seq

[Defining publication](https://doi.org/10.1002/anie.201410647).

🟢 Initial review of the associated English manuscript: associatedauthor manuscriptNIHMS676610/PMC4396828, EnglishInternationalEditionidentity, corephysicalworkflow140–150/Scheme1text. PublishedEnglishWileymain retrievalreturnsHTTP403. ActualnamedSI`NIHMS676610-supplement-1.pdf` remainsblockedbyexistingPMCcooldown; nooriginalSIwasread. FinalpublishedMethods/English-Germaneditionequivalence is notassumed. Failedretrievals are not readoriginals. Mandatorybundle scraperreturnszero; this is notabsence evidence.

## Source-positive bounded preparation

🟢 HeLa4SUmetaboliclabeling→RNApurificationbyoligodTmagneticbeads→**full-lengthmRNA** anti-m6Aimmunoprecipitation→**365nmUVafterIP**→RNaseT1digestaround30nt→source5′P/3′OHendprocessing→wash/PK/TRIzolRNAextraction→IlluminaTruSeqSmallRNAlibrarykit. This orderedpreparation is positive in the associatedmanuscript, beyond abstractidentity; it supportsa qualifiedpartialgraph. 4SUdose/time, UVdose, preciseanti-m6Acapturebeadrecipe, RNaseT1conditions and endprocessingenzymes remainunassembled, not filled fromPAR-CLIP/miCLIPorMeRIPconstructors.

🟢 Structural4SUnucleoside is a realmetabolicinput, not free4SUTPaddedtolibraryreaction. NativeRNA4SU-modifiedpositions/m6Apositions andoccupiedantibodycrosslinks remainunassigned. The source describesT-to-Creadsignature, but the model doesnotconvertchemical4SUintoordinaryC orpromisea substitution at everycrosslinkedsite. Actualnearbybase/marklocalization specificity andpeptidecarryover are unassembled.

🟢 NormalrabbitIgG versusanti-m6ArabbitIgG is a separateparallelphysicalIPvalidationcontrol (Figure1a), not an antibody mixture in the productioncapture. The21mer4SU/m6Amodelsubstrate/Sangercloningvalidation is outside the genomicRNAsequencingbranch. No associated validationoligos are inherited as libraryprimers. Sourceaverage~23ntpeakwidth is computedanalysis, not thephysicalRNasefragmentdistributionaround30nt.

🟢 The manuscript specifies the intended 5′ phosphate and 3′ hydroxyl termini for the processed RNA class. The graph preserves those local termini on the RNA recovered after the proteinase K/TRIzol workup. Individual RNA sequences, end distributions, and the enzymes used for end processing remain unassigned.

## Sequencing-library preparation

🟡 The associated English manuscript (lines 141–150, Scheme 1) names Illumina TruSeq Small RNA Prep Kit. The [manufacturer’s 2011 Rev. C guide](https://www.bu.edu/iscf/files/2011/05/TruSeq_SmallRNA_SamplePrep_Guide_15004197_C.pdf), part 15004197, pp. 3–4 and 19–28, supports the kit-family order. The graph starts with the recovered PA-m6A-seq RNA, attaches the 3′ adapter at the RNA 3′ hydroxyl, then attaches the 5′ adapter at the RNA 5′ phosphate. The RT primer binds in the 3′ adapter region, and first-strand synthesis copies toward the 5′ adapter. The PCR consumes that single-stranded cDNA. Adapter-derived regions support amplification, and an indexed PCR primer introduces the sample index.

🟡 Rev. C, pp. 29–34, places 6% TBE PAGE after indexed PCR. The kit procedure excises between the outer edges of the 145 bp and 160 bp DNA ladder bands, then elutes selected DNA from crushed gel. These markers delimit amplified, adapter-bearing DNA. The guide's approximately 157-base example starts from an approximately 30-nt RNA insert. The private graph makes gel selection and exclusion explicit at kit-family scope. The actual PA-m6A-seq cut and whether it followed this guide revision remain unverified.

The guide establishes the kit-family reaction order and molecular regions. The study’s exact kit revision, ordered adapter and primer strands, index member, endogenous 4SU sites, final gel selection and sequencing settings remain unassigned in the model. The RNA-derived cDNA retains a variable insert region and the graph does not assign T-to-C read outcomes to particular chemical positions.

The Illumina component sheet supplies a conditional PCR reference.
RP1 pairs with the RA5 copy on a first strand. Extending from RP1
gives the opposite strand, where the RPI1 example pairs with the
copied RA3-derived region and contributes its index. The study's
index and primer contacts on the native precursor remain unassigned.
[Illumina TruSeq Small RNA oligo sheet, v22](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/TruSeq-SmallRNA.htm)

## Published English library confirmation

The published English issue article, pp. 1587–1588 and Scheme 1,
confirms the Illumina TruSeq Small RNA Prep Kit and high-throughput
sequencing of two 4SU-labelled HeLa mRNA biological replicate libraries.
The private graph now also shows the conditional indexed duplex obtained
by composing the two kit-reference primer extensions. The vendor index
illustrates the reference product. The actual study index and sequencing
settings remain open.
[Published English issue article](https://static1.squarespace.com/static/5d7aa76320f74311abd0e171/t/61099107fae991252c54b85e/1628016905260/High-resolution%2BN6-methyladenosine%2B%28m6A%29%2Bmap%2Busing%2Bphoto-crosslinking-assisted%2Bm6A%2Bsequencing.pdf)

The published Wiley listing identifies the supporting file
anie_201410647_sm_miscellaneous_information.pdf. Its linked download and
the associated PMC supplement could not be opened in this pass.
[Published Wiley supporting-information listing](https://onlinelibrary.wiley.com/doi/abs/10.1002/anie.201410647)
[Associated supplementary PDF](https://pmc.ncbi.nlm.nih.gov/articles/instance/4396828/bin/NIHMS676610-supplement-1.pdf)

## Matched anti-m6A sequencing deposit

The English article identifies GSE54921. Its HeLa anti-m6A sample
[GSM1326565](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1326565)
links SRX469996 and separately identifies the TruSeq Small RNA kit and Illumina
Genome Analyzer. [SRR1168293](https://www.ncbi.nlm.nih.gov/sra/SRR1168293)
has one archived 50-base read per spot (read length standard deviation zero).
This applies to the selected replicate. The GSE series lists multiple
instruments, and its HiSeq classification does not apply to this replicate.
Original cycles, primer landings and gel selection remain open. No reads were sampled.


## Sequencing readout and independent antibody control

The sequenced anti-m6A HeLa preparation retains antibody-protected RNA fragments. The Experimental Section describes adapter trimming and removal of the first and last bases before alignment. The matching archive run SRR1168293 reports a single 50-base stored read. That length is a property of the deposit. The kit-family library diagram uses the vendor workflow as a conditional reference. The parallel normal rabbit IgG validation in Figure 1a is separate from the sequenced material.

The Wiley article links `anie_201410647_sm_miscellaneous_information.pdf`. The exact download returned HTTP 403. The original gel window, selected kit revision and native oligo contacts remain open.

[Published Wiley article](https://doi.org/10.1002/anie.201410647) · [Matched archive run](https://www.ncbi.nlm.nih.gov/sra/SRR1168293)
