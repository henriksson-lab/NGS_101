# RedaC:T-seq — source-qualified reduction preparation

[Direct epitranscriptomic regulation of mammalian translation initiation through N4-acetylcytidine](https://doi.org/10.1016/j.molcel.2022.05.016).

Two current originals were inspected: associatedauthor manuscriptNIHMS1809916/PMC9361928(main95–101/231/keyresources) and actualcorrectionNIHMS1822996/PMC9365200. The exact finalpublisherroute returnedHTTP403. No final-body equivalence or laterSTARprotocol recipe equivalence is assumed. This private partialmodel makes no complete chemistry/source-absence claim.

🟢 The sourceNaBH4 route reducesac4C to tetrahydro-ac4C and concurrently fragmentsRNA, then uses a directionalRNA kit withRT48°C. It differs from the separately registered acidicNaCNBH3 ac4C-seq preparation. Other NaBH4-reactiveRNA modifications and incomplete conversion prevent treating every C:T mismatch asac4C; NAT10−/− comparison and untreated-input variant filtering are computational specificity controls, not physical separation of acetylatedmolecules. No TGIRT/ac4C-seq constructor is inherited.

🟢 Preparedwildtype andNAT10−/−HeLa totalRNA are obtained throughTRIzol andTurboDNaseI. Use1µgDNase-treatedRNAforNEBNextrRNAdepletion. TreatribodepletedRNA with100mMNaBH4 in20µl at55°C for1h in thedark, openingtube lids every10min toreleasebubbles. SourceintendedRNA fragmentclass is~100–200bp asreported; no separate Mg fragmentation step is imported. Precipitate with.3MNaOAc5.5/15µgml linearacrylamidemolecularcarrier/2.5×ethanol. LibraryconstructionusesNEBNextUltraIIDirectionalRNA withRT48°C; two biologicalreplicatesaremultiplexedonHiSeq2500/TruSeqV4.0paired-end126cycles. Detailed kitoligos, exactsubstrates/outputs, RT/PCRenzymeformulations/indexes andcomplete readgeometry remainunassembled.

🟢 Main231 namesrRNAkitE7850 andlibrarykitE7760; KeyResourcesnamesE6310L andE7770S. Bothlocations are retained without claiming wholekit equivalence or silently choosing a currentvendorrecipe. SourceRTtemperature48°Cisretained, not replaced with a kit default.

🟢 Actual[correction](https://doi.org/10.1016/j.molcel.2022.06.022) concerns cryo-EMcomplexes inFigures7E/F: a non-acetylatedcomplex hydrogen-bond distance was reworded from2.1angstrom to2.1or2.7angstrom afterprogram-specificrefinement, withgraphicalabstract/Fig7Flabelsupdated. The acetylatedcomplexwasunaltered. The inspectedcorrectiondoesnotstateaNGSlibrary/reductionchange; this limitedobservationdoesnotestablishcompletefinal/AMrecipeequivalence.

## Later author protocol

The [December 2022 STAR Protocols article](https://pmc.ncbi.nlm.nih.gov/articles/PMC9676198/)
describes the same mammalian RNA assay. Steps 8–15 establish a positive
library route for that version. Random-primed first-strand synthesis uses
the reported 48 °C reverse-transcription step. The purified second-strand
cDNA enters end preparation, followed by adaptor ligation and USER
treatment. Bead purification supplies the ligated cDNA eluate to PCR with
a sample-specific barcoded primer and a universal primer. A further
bead purification recovers the library after PCR. The STAR route supplies
the intermediate order and confirms the 48 °C modification also reported
in the defining manuscript. Exact historical kit identity and applicability
of the full later route to the original study remain open. The later route
does not establish the original study's physical oligo sequences, sample
index assignments, or complete primer and junction geometry.
