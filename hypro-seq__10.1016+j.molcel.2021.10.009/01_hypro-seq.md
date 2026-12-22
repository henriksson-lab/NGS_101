# HyPro-seq

[Defining publication](https://doi.org/10.1016/j.molcel.2021.10.009).

🟢 Two published originals: fullElsevier-sponsoredPMC8791277 Methods606–632 andTableS1mmc2 probe-setidentities/PNCTR(NR)headercontext. Main explicitly defines a separate PNCTR(UC)n-repeat probe `(GA)10` with3′terminal`/3Dig_N/`; selecting this sourcebranch, not importing theNRpanel or NEAT1sequences. TableS1NRprobes are a different sourceprobechoice. No newer companionprotocol or wholeAPEX/RNAseqconstructor inherited.

## Selected RNA proximity preparation

🟢 Inputcellsin10cmdish;DSP0.5mgml/PBS30minRT fixation, wash3×PBS+20mMTris8,70%ethanolRT1hpermeabilize,2×SSC/10%formamide5minequilibrate.50nMPNCTRrepeatprobe `(GA)10/3Dig_N/`,2×SSC/10%formamide/10%dextransulfate,37°Covernight. Computedlocalprobe/RNArepeathybrid is a conditional20ntwindow of a largerRNArepeat; fulltargetlength/register/occupancy remainunassembled. No barcode/UMIassigned torepeatbindingsequence.

🟢 Wash2×SSC/10%formamide37°C30min,1×SSC15minRT. Block0.8%BSAmolecularcarrier/4×SSC/100UmlmurineRNaseinhibitor30minRT. AddpreparedHyPro2.7µgml inblockingbuffer1hRT: sourceAPEX2-DIG10.3fusionbindsDIG-labeledprobes; actualproteinexpression/purificationfactoryunassembled, no protein-DNAconstructdefault. Wash4×SSC,4×SSC/.1%Triton,4×SSC10mineach/PBS5min removesfreeenzyme. HyProinfusioncontrolinsteadbathes5.4µgmlHyPro5min/PBS; it is a separatephysicalcontrol, not an extraenzymeaddition in targetprobe route.

🟢 Add equalvolume1×PBS with1mMbiotinphenol/0.2mMH2O2;sourceconcentrations describe theaddedsolution, not silentlyclaimed final1mM.1minRTgentleagitation, quench3×5mMTrolox/10mMsodiumascorbatePBS. Biotinphenolis a contributingchemicalreagent; no exactlabelradius/completeRNA-specificity/yield claim.

🟢 RNAbranch: highSDSRIPA(150mMNaCl/1mMEDTA/50mMTris8/1%NP40/.5%deoxycholate/.5%SDS) plus10mMNaascorbate/5mMTrolox/50mMDTT/100UmlRNaseinhibitor.1mlper10cmdish,10minice/scrape/10minice, Bioruptor5–10×30son/offHIGH.37°C30mincrosslinkreversal, **400µgPK50°C1h beforeRNAcapture**. Add3volTRIzolLS/chloroform, aqueousRNA/PureLinkminiprep. SourceRNAaliquotallocation/captureinput20µgclass retainedwithuntransferredstock; beadscale10µlC1per20µgRNA.

🟢 RNAcaptureC1beadfactorywashB&W3×,solutionA100mMNaOH50mMNaCl,solutionA+.1%Tween,100mMNaCl,100mMNaCl10mMTris7.5/1mMEDTA/.2%Tween. Resuspend150µl/equalvolumeRNA,4°C2hrotation. Retainbeads, washB&W3×,100µl100mMNaCl/50mMTris7.5/1mMEDTA/1%SDS/**.80µgµlPK50°C45min**;300µlTRIzolLS+80µlchloroform, aqueousRNAclean&concentrator. Do not replaceRNAelution with theMSprotein60µlC1/3mlRIPA/3aliquotworkflow.

🟢 PurifiedbiotinylatedRNAdepletedmaturerRNAbyNEBNextE6350, NEBNextUltraIIDirectionalRNAE7765withbarcodedprimers, qPCRPB71.15-01quantification thenactualindexedlibrarypool/NextSeq50075cycleSE. Core adapter oligos, ligation product and index PCR details remain unassembled. Actual otherindexedlibrarycontributions,selectedpoolaliquots and stockremainders explicit; no forcedequimolaritystatement.


🟡 The [E7765 manual, revision 4.0 (April 2021)](https://www.uth.edu/cgc/documents/manualE7760_E7765.pdf)
provides a conditional reference for the named kit on rRNA-depleted RNA. Its
overview and §§4.1–4.5 establish random-primed first-strand synthesis,
dUTP in the opposite DNA strand, bead recovery of the cDNA, and end repair
with dA-tailing. The modeled end-prepped duplex therefore has a 3′ dA
overhang at each end. The insert sequence and dU sites remain symbolic,
and its exact native 5′ modifications are not assigned. This April 2021 manual predates publication. Its revision identifies the
reference workflow. The study reagent revision, adapter family, and index
remain open.


🟡 MS/proteinpurification (main626–628) andFISH imaging use separateprotocolbranches/physicalreadouts, not NGSlibraries or additionalcounts. Separateinfusioncontrolprovenance recorded, fullcontrolNGSlibraryworkupoutsidepartialgraph. Deferred: wholeHyProenzymefactory andhistorical E6350/E7765 revisions and adapter sources, fullsourcecapture/labelchemistry/endproducts/readlandings. No acceptedabsenceaudit.

The generic source-text guard does not expand the printed `(GA)10` notation. Its sole local exception is checked against the original main descriptor, extracting the source repeat count and confirming the whole20nt expansion and `/3Dig_N/` modification; no bases are substituted.

## Conditional adapter ligation and PCR handoff

The [NEB E7760/E7765 manual, revision 4.0 (April 2021), §§4.6–4.9](https://www.uth.edu/cgc/documents/manualE7760_E7765.pdf)
continues the same depleted-RNA workflow through adapter ligation, separate USER treatment, bead cleanup, PCR enrichment and a second cleanup. The graph shows the USER-treated ligation product as the material entering PCR after its first cleanup. Section 4.8 lists both separate and combined primer stock formats. The graph identifies the two primer contributions without assigning a stock format or index combination.

The STAR Methods identify E7765 and barcoded primers for the study. The dated kit reference establishes the order of its own operations. It leaves the experiment’s historical oligo set, adapter and junction bases, and primer contacts open. The rRNA depletion and actual index-read configuration still require historical source verification before any public read analysis.

The [NEB E7335 oligo manual, Version 8.0_6/24, p. 5](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7335_e7500_-e7710_e7730.pdf#page=5)
prints a separately sold hairpin adapter with a 5′ phosphate, an internal dU
and a phosphorothioate bond preceding its 3′ dT. The conditional kit workflow
shows the end-prepared cDNA's 3′ dA pairing to that adapter's 3′ dT, followed
by the local sealed junctions at the two cDNA ends. The distal hairpin loops
are outside these junction views. E7765 §4.6 allows multiple oligo kits. The
study's historical oligo kit, indexes and occupied junctions remain open.

```
{{scene: chem.kit_ligation_views(chem.kit_precursor_states()[2])[1]}}
```

## Conditional PCR contact after USER treatment

The study names E7765 and barcoded primers in Key Resources and its
HyPro-seq Methods. The available E7765 manual, revision 4.0 (April 2021),
§§4.6–4.9, gives the workflow used in the kit reference. The separately
sold E7335 oligo manual, revision 8.0_6/24, prints the uracil-loop
adapter and i7 primer family. The conditional PCR substrate now shows
one strand with the USER-opened arms. The reference checks the 32-base
i7 contact across the shortened adapter arm and the retained insert
dA. Two bases of the read-side primer region extend past the opened
arm. The historical adapter and primer choices remain open.
No reads were sampled.

```
{{scene: chem.kit_pcr_copy_reference(chem.kit_precursor_states()[2])}}
```

## Conditional second PCR contact and recovered duplex

The E7335 oligo manual supplies the universal PCR primer. Its 33-base 3′ interval matches the copy of the opposite USER-opened adapter arm after the checked i7-side extension. The selected duplex follows both reference contacts and remains visible through the kit's final bead recovery. Exact historical stock, outer index identity and occupied study sites remain open.
[NEB adaptor and oligo manual](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7335_e7500_-e7710_e7730.pdf)

```
{{scene: chem.protocol_graph().materials["library_construct_product"].state}}
```

## Quantification aliquot and sequencing pool

Published Methods, RNA sequencing, specifies NGSBIO Library Quant Kit Blue
PB71.15-01 before indexed-library pooling.
The [PCR Biosystems PB71.15 Lo-ROX manual, v2.1](https://pcrbio.com/app/uploads/PB71.15-NGSBIO-Library-Quant-Kit-Blue-Lo-ROX-1.pdf)
documents qPCR quantification against kit standards. The graph follows the
measured concentration into the pooling decision and the reserved library
molecules into the physical pool. The manual supplies a reference assay
identity. The study's historical manual revision, loading quantities, and
quantification primer occupancy on the actual library remain open.

The pool is submitted for single-read sequencing on a NextSeq 500 with a
NextSeq 500/550 v2.5 75-cycle kit. The kit size alone leaves the acquired
Read 1 and index cycle counts open.

## Selected PNCTR archive records

The two original HeLa PNCTR sample records in E-MTAB-10365 are
ERX5445999 and ERX5446000. Their eight runs (ERR5731392–ERR5731399)
each have one populated 75-base read per spot with zero length standard
deviation. The sequence supports comparing transcript enrichment in
the PNCTR sample with the independent infusion control. The control
has its own reference graph. Kit revisions and native primer and index
contacts remain open. No reads were sampled.
[PNCTR replicate A archive XML](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=ERX5445999&rettype=full&retmode=xml) ·
[PNCTR replicate B archive XML](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=ERX5446000&rettype=full&retmode=xml)

## Publication review (2026-12-21)

E6350 rRNA depletion and the E7765 directional prep with NEBNext
barcoded primers are standard vendor chemistry, so no exact study
revision is needed. The schematic draws the NEBNext adaptor, USER
opening, a barcoded i7 primer (P7 + index + Read 2 region) and the
Universal primer as inferred 🟡; the i7 member (6 or 8 bases) stays a
labelled placeholder. Samples were demultiplexed, so an i7 index read
was acquired but its length is not reported. Read 1 uses the TruSeq
Read 1 site, 75 cycles, matching the deposited 75-base reads.
