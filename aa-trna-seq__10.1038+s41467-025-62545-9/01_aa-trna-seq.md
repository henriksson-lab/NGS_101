# aa-tRNA-seq

[Defining publication](https://doi.org/10.1038/s41467-025-62545-9).

🟢 Two publishedoriginals: mainPMC12368100Methods220–246 andactivation182, plusSI1actualSupplementaryTable2originalp2 andchemical-bridge/FigS3captioncontext. Selected biologicalyeastRNAbranch, notsyntheticFlexizyme/hairpinorall-RNA5′adaptervalidation. The exact [Benchling protocol linked in the published Methods](https://benchling.com/protocols/1vXce4Gw/acylated-deacylated-trna-library-preparation-for-rna004-sequencing-final) redirects to sign-in. Its contents and revision remain unverified.

🟢 Nativeaminoacylester onterminaltRNA ispreserved; HEI-catalyzedcoupling adds **phosphoramidate N–P** connection fromaminoacidamino group toactivated5′adapterphosphate. Aminoacid remains a **non-nucleotidebridge**, not aDNA/RNAbase or inferredG/Csubstitution. Exactester2′/3′register, residueidentities/siteoccupancy andfullsealedtRNAproducts areunassembled. Latercurrent-signal/basecaller classification doesnotbyitself changechemicaltRNAsequenceorproteinidentity.

🟢 Yeastpelletcold400µlAES(10mMNaOAc4.5/1mMEDTA/.5%SDS)+400µlacidPCI,vortex15s/ice20minwith5minvortexintervals; retainaqueousphase. **PublishedoriginalmainPDFp11 literallystates18,000×g10minat40°C**. ThisisnotOCR; retainedwithout silentlysubstituting4°C, intendedtemperatureunresolved. Select100µlaqueousphase,.4×AMPure2minRT, **retainsupernatant**, select100µgforR1018smallRNApurificationusingacidicNaOAcnotwater,elute30µl10mMNaOAc4.5.

🟢 Gel-purified3′chargedadapteractivatedby500×molarimidazole+EDC2h25°C;coldacetone/perchlorateprecip/dryice20min/4°Cspin/acetone-etherwashes,200µMstockin10mMimidazole7.0. Source15–50pmolsmallRNA withfivefoldexcessactivatedcharged3′adapter and5′splint,100mMMES5.5/2.5mMMgCl2/50mMHEI6.5,25°C30min.10%TBUGEL70–150ntregion retainsmixedcharged/unchargedRNAclasses,crushsoak4°Covernight/ethanol/**GlycoBluecarrier**/NaOAc4.5. Do nottreatgelcutas a purechargedtRNAselection.

🟢 Selected20pmolfromfirstligation→20µlRNL2reaction:10%PEG/1µlRNaseinhibitor/9pmoluncharged3′adapter/**fresh9pmol5′splint**/1×RNL2buffer/2µlhomemadeRNL2.74mgml,25°C30min. This enzymaticallycapturesdeacylatedtRNA andjoins5′adaptertoalleligibleRNA; sourcefresh5′splintaddition is realinaddition to anyresidualfirststepstock.1.8×tRNAbeads/ice4min/80%ethanol/elute13µl. Select12.5µlRNA+1.5µlRTA/.5µlinhibitor/4µlT4DNAligasebuffer/1.5µl600UµlT4DNAligase25°C30min;1.35×tRNAbeads/elute26µl. AnalyticalQubitdsDNAHS/TapeStationHS-DNA1000 sourceassays retainedasreported, not “corrected”toRNAassays. Select50–400fmolin23µl for6µlRLA/8µlbuffer/3µl600Uµlligase25°C30min,1.8×AMPure/ONTWSBwashes; PromethIONP2Solo/P2RNAflowcell.

🟢 Actualwholemixed-sugarTableS2orderings aremodeledsource-locally: universal5′splint DNA`CCTAAGAGCAAGAAGAAGC`+`rCrUrGrGrN`; charged3′adapter5P rNbodyending`...rCrCrArArCrCrUrUrGrCrCrUrU`+DNA A10; uncharged3′adapter5PdifferentinternalRNAbodyending`...rArUrGrGrArArGrGrUrArGrGrC`+DNA A10. Fixeddistinctadapterinternalcodesidentifycaptureclass, not moleculeUMIs orsampleindexes. Sugarboundaries/terminalNclass and5P→imidazolideactivation are preserved; no syntheticadaptersequence silentlysubstituted.

🟡 WholeONT RTA/RLAstrands/readlanding andBenchlingrevision remainunassembled. ActualnamedSourceDataZIP overconfigured120MBdownloadcap isnotautomaticallychemistry-needed; noadditionalrequestbasedonitsabsence. No source-absence or completechemistryclaim.

The private model retains whole raw modified oligos plus structured RNA/DNA sugar blocks; displayed RNA bases use T for source U only as an explicit drawing-alphabet convention. Charged and uncharged adapter arms carry fixed capture-class identifiers, not molecule or sample identities. The narrow source-text guard exceptions for the two wrapped biological adapter rows are backed by whole modified ordering fixtures and original TableS2 image inspection. The aminoacid bridge descriptor validates only the stated qualitative relation, not whole RNA geometry or an atom-balanced reaction.


🟡 The graph identifies the acid extraction before aqueous recovery and
tracks the three reported ligation reactions separately. The first
enzymatic ligation presents the printed adapters while leaving their
occupied tRNA registers open. The RNA004 RTA and RLA then enter distinct
ligations, with the source cleanup and analytical allocations between
them. Their historical adapter end structures remain open.


🟢 Published Fig. 1A shows the tRNA terminal 5′–CCA–3′ paired antiparallel to UGG within the universal adapter's RNA segment. Supplementary Table 2 fixes the universal segment as `rCrUrGrGrN`. The joint view shows only the verified three-base contact. The neighboring illustrated N–N pair gives no native discriminator identity, and the universal rN remains a degenerate substrate contact. The full charged mixture and occupied splint structures remain open.

## Selected RTA attachment

Figure 1E shows RTA attachment after the tRNA capture adapters. Both biological 3′ adapter orders in Supplementary Table 2 end in ten deoxyadenosines. The [ONT RNA004 design guide](https://nanoporetech.com/document/direct-rna-sequencing-sequence-specific-sqk-rna004/) shows a 5′-phosphorylated donor, a 20-base paired stem, and a ten-base thymidine tract for the poly(A)-targeting design. The selected view pairs that dT tract with the dA end of the published uncharged capture adapter and marks the resulting 3′-to-5′ bond. This reference leaves the original commercial RTA lot and native junction occupancy open. The RLA structure still requires review of the study-era kit and delegated Benchling methods. No reverse transcription or public-read analysis was added.

The post-RLA view carries the same selected tRNA–capture-adapter–RTA
region through AMPure/WSB recovery into sequencing. The RLA attachment
is a source-reported reaction. Its receiving strand and contact are
unassigned. The historical adapter geometry and the Benchling-linked
preparation remain open.

## Native-strand acquisition and linked protocol access

The published Methods specify PromethION RNA flow cells with either P2 Solo
or P2 Integrated and MinKNOW 24.06.10. The ONT RNA004 guide
DRS_9195_v4_revL_29June2026 supports the native RNA translocation direction
of 3′ to 5′ and the displayed basecall orientation of 5′ to 3′. The guide
is a reference for acquisition direction. The exact study RLA/motor
junction and first observed nucleotide remain open. The linked Benchling
protocol 1vXce4Gw redirected to sign-in during this review.
[Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12368100/)
[ONT RNA004 guide](https://nanoporetech.com/resources/technique/targeted-sequencing/document/direct-rna-sequencing-sqk-rna004)
[Linked Benchling protocol](https://benchling.com/protocols/1vXce4Gw/acylated-deacylated-trna-library-preparation-for-rna004-sequencing-final)


## Small-RNA recovery and reading the library

The study names R1018 for small-RNA isolation. The manufacturer’s v2.0.7 small-RNA appendix supports an inferred two-column handoff. The first-column flow-through carries the small-RNA fraction into the second column, where it binds and is recovered by elution. The graph follows the study’s sodium acetate dilution and elution. The final RLA product goes through one AMPure bead recovery with WSB washes.

The open workflow follows native yeast RNA through the adapter branches and leaves the full extraction and cleanup in a disclosure. The selected RNA enters the pore from its 3′ side. The study’s exact Benchling procedure and the RLA contact at the motor end remain open.

[Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12368100/) · [Zymo R1018 manual v2.0.7, p. 5](https://d2gsy6rsbfrvyb.cloudfront.net/media/amasty/amfile/attach/_R1017_R1018_RNA_Clean_Concentrator_-25_ver.2.0.7.pdf#page=7)

## Native yeast archive

ENA project PRJEB90828 identifies the untreated S288C yeast tRNA replicates ERR15278681, ERR15278682 and ERR15278683 as single-strand PromethION acquisitions. The deposit contains native nanopore signal files. Adapter classes distinguish charged and uncharged tRNA in basecalled reads. The exact RLA–motor junction and first observed nucleotide remain open. The cited January 2025 Benchling method remains behind sign-in. No raw signal or reads were sampled. [Native yeast ENA archive](https://www.ebi.ac.uk/ena/browser/view/PRJEB90828)

The open readout states the physical 3′-to-5′ pore direction and the 5′-to-3′ basecall display. The adapter class is read from the sequence, while current and dwell time concern signal from the retained aminoacyl conjugate. The open diagram follows the deacylated template through capture, the inferred RTA contact and recovery for sequencing. [Published Methods, sequencing and signal analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC12368100/) [Native yeast ENA archive](https://www.ebi.ac.uk/ena/browser/view/PRJEB90828)
