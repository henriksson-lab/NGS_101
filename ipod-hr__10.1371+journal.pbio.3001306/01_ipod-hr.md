# IPOD-HR

[Published defining article](https://doi.org/10.1371/journal.pbio.3001306), *Dynamic landscape of protein occupancy across the Escherichia coli chromosome* (2021).

🟢 Three originals inspected: publishedPMC8282354main258–310/326–328; published2022correctionPMC9045836; publishedS5TableoriginalXLSXheaders/firstWTinput,IPOD,RNAPread/kitrows (ZIP/XMLverified). Mandatory whole-bundle scraper run; hits in promoter/reportersequences were not adopted as library oligos. Appended publication-history/referee material is not chemistry authority. No vendor-kit or later detailed-protocol inheritance.

## Physical DNA fractions

🟢 Source cells at targetOD6000.2: remove200µlculture into1mlDNA/RNAShield for a separateRNAcomparator. Remaining culture receives150µgmlrifampin10min, then1%formaldehyde/10mMNaPO4crosslink5minRT and0.333Mglycine5minRT, two10mlcoldPBSwashes, dry/snapfreeze. This pretreatment is distinct from later computationalRNApolymerase subtraction.

🟢 Perpellet600µllysis10mMTrispH8/50mMNaCl/proteaseinhibitors/52.5kUmlReadyLyse,30°C15min, thenBranson25%power3×10s/10sicepauses. CalibratedDNaseI digestion:60µgRNaseA,6µlDNaseI,5.4µl100mMMnCl2,4.5µl100mMCaCl2,30minonice for the study; stop50µl500mMEDTA, usually50–200bpDNA. Stationary-phase10×dilution/one-tenth use is a separate branch, not silently applied to exponential samples.

🟢 Originalmain274 reports pre-interface clarification **169,000×g**. Publishedcorrection[10.1371/journal.pbio.3001557](https://doi.org/10.1371/journal.pbio.3001557) explicitly replaces it with **15,900×g,10min,4°C**. The model uses the published correction, while retaining both original/corrected locations and values. This is a documented publication correction, not an inferred fix. Subsequentphase-separation21,130×g2min is a different operation and is not replaced by15,900×g.

🟢 After clarification, remove50µlinput and dilute1:9 inelutionbuffer50mMTrispH8/10mMEDTA/1%SDS. Actualremaining lysate plus1volume100mMTrisbase+2volumes25:24:1phenol/chloroform/isoamylalcohol, vortex,RT10min,21,130×g2min. Retain the **white aqueous–organic interface disc**. Aqueous/organic liquid is removed; the interface is washed with350µlTE+350µl100mMTrisbase+700µl24:1chloroform/isoamylalcohol, then700µlTE+700µl24:1chloroform/isoamylalcohol. Eachvortex/21,130×g2min/liquidremoval retains the interface, then resuspend in500µlelutionbuffer. This is not recovery of the aqueousDNA fraction as inFAIRE.

🟢 A separateRNAPChIP preparation shares the sourcepreparation through clarification. Whenpossible, lysates from pellets of the same culture were pooled/mixed before taking a singleinput. ExactIPOD/RNAPbranch volumes and provenance for a particular sample pair are unassembled. RNAPbranch mixeslysate1:1 with2×IPbuffer,10µlantiE.coliRNAPNeoCloneWP023overnight4°C, then50µlProteinGdynabeads2h4°C. SourcewashA/B/C/TE and500µlelution65°C30min follow. It is a real separate antibodycapture preparation; RNApol is not chemically depleted out of the IPODinterface preparation by the computationalcorrection.

## Common recovery and sequencing

🟢 Input,interface andRNAPfractions: reversecrosslinks65°C6–16h,100µgRNaseA37°C2h,200µgProteinaseK50°C2h, phenol/chloroform/ethanol recovery with actualGlycoBluecoprecipitant/NaClsalt and95%ethanolwash. FluorescentDNAquantitation andoptional2%gel use analyticalaliquots, not wholeproductionstock. StandardhistoricalNEBNextUltraDNAE7370 (single/dualNEBindexes) replaces pre-PCRAMPurecleanups byZymoClean&Concentrator5/OligoClean&Concentrator toretainshortDNA; finalAMPure/Axygencleanup mayrepeat toreduceadapterdimers. These internal kitreaction/adapterends/primers remainunassembled. TruseqNano/Truseq variants are not merged into this selecteddefaultkitroute.

🟢 S5Tablelists paired layouts including76×76,39×38,44×44 and102×102 and differingkits. It does not byitself assign one of those runmasks to every graphbranch. SourceHiSeq/NextSeqmodels andpairedreadmode retained; no wholeprimerlanding or exactper-sampleindex layoutclaimed.

🟢 Main326–328 derivesIPOD-HRtracks from separatelysequencedinput/IPOD/RNAPsignals: inputabundancenormalization and a modifiedlinearRNAPsignal subtraction. That is computation on DNAsequencing results, not physicalDNAdepletion, RNApolymerase digestion or a new capturedDNAclass. No full reaction/source/absenceaudit; linkedvendor andpredecessor originals remainordinaryunread.

## Bounded WT MG1655 E7370 library review

The update covers the wild-type K‑12 MG1655 exponential M9/RDM/glucose preparations using NEBNext Ultra DNA. S5 Table gives 76×76 WT entries for IPOD, Input and ChIP with that kit; it also gives other read lengths and kit combinations elsewhere. The graph assigns 76 bases to each mate for one representative E7370 entry per fraction. S5 Table lines 3, 7 and 11 give the corresponding IPOD, input and ChIP examples. The matched first replicates are identified below. Index acquisition remains unresolved.

The original Methods explicitly delegates to NEB E7370 and specifies the local cleanup exceptions. The graph now shows the Zymo spin-column cleanup before index PCR and the AMPure or Axygen bead cleanup afterward. The final cleanup can repeat when adapter dimers are evident. These are physical separation steps with their own discarded fractions.

The [available vendor E7370L manual](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7370.pdf?rev=6c6cfdc629034e509e51ad54719d22b4) is version 9.1 (January 2023). Its Figure 1 and protocol describe end repair, phosphorylation, A-tailing, adapter ligation, conditional USER digestion and PCR. Its revision history records a protocol update in version 9.0 (August 2022), after the 2021 study. These details establish the later kit workflow. Exact historical geometry, adapter selection, index primer set and cycle program remain open for the study.

### Reference end geometry and quantitation aliquots

The pre-library quantitation fractions are typed as analytical QC
aliquots. The production DNA continues separately. A reference view
shows the intended E7370 v9.1 end-preparation product from Figure 1:
a paired DNA interval with 5′ phosphates and opposite 3′ dA overhangs.
The study predates that revision, and the reagent lot, actual end
distribution, adapter sequence and primer contacts remain open.
This reference does not assign an archived vendor procedure to the
2021 runs. No reads were sampled.

## DNA recovery after deproteinization

The defining Methods (PMC8282354, JATS line 298) specify phenol–chloroform
extraction followed by ethanol precipitation and a cold ethanol wash for
the input, IPOD interface, and RNAP ChIP fractions. Each branch now
transfers its aqueous DNA extract into a separate precipitation step
and tracks the waste from each operation. The Methods identify GlycoBlue
as the coprecipitant and NaCl as the salt. The cited 1998 edition of
Ausubel's Current Protocols in Molecular Biology (ref. 57) remains
unread in this pass. The model uses the defining article's stated
sequence of operations and its local modifications.
[Defining paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC8282354/)

## Matched first-replicate sequencing examples

The selected WT K‑12 MG1655 exponential M9/RDM/glucose IPOD, input
and RNA polymerase ChIP libraries have separate NextSeq 500 run
records. S5 Table lines 3, 7 and 11 report 76 bases per mate for
these examples. The corresponding archives store two fixed 75-base
reads per spot. The cause of the one-base difference and the sample
index acquisitions are open. Only archive metadata was inspected.
[IPOD SRR10734160](https://www.ncbi.nlm.nih.gov/sra/SRR10734160),
[input SRR10734164](https://www.ncbi.nlm.nih.gov/sra/SRR10734164),
[RNA polymerase ChIP SRR10734168](https://www.ncbi.nlm.nih.gov/sra/SRR10734168)

The preview tracks a local paired genomic interval from the protein-
associated interface through DNA recovery, library preparation and index
PCR. The interval length is schematic. The study-era adapter and occupied
primer contacts remain open. Input and RNA polymerase ChIP supply separate
measurements for computational normalization and subtraction.
