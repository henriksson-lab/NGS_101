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

## Historical kit handoff

The associated manuscript's “NaBH4 treatment and RedaC:T-seq library
preparation” names the directional Ultra II kit E7760. Its Key Resources
Table prints E7770S under the directional name. NEB identifies E7770 as
the non-directional kit and distinguishes E7760's dUTP marking of the
second strand. The private workflows now show reverse transcription at the
study's 48 °C and the common second-strand handoff. The represented duplex
has unknown sequence and unassigned uracil chemistry. Whole library
finishing stays open pending the actual kit and study-specific primer and
index identities. The later STAR Protocols route does not resolve the
historical discrepancy.

The associated manuscript also gives E7850 for rRNA depletion in Methods
and E6310L in Key Resources. NEB identifies these as the bacterial and
human/mouse/rat reagents, respectively. Their probe sets are not
interchangeable, so the selected schematic leaves the study probe mixture
unassigned.
[NEB library kit comparison](https://www.neb.com/en-us/faqs/what-is-the-difference-between-the-nebnext-ultra-ii-directional-rna-library-prep-kit-neb-e7760-an)
[NEB depletion product identifiers](https://www.neb.com/en/protocols/appendix-a)

## Common cDNA recovery and end preparation

Both NEB kit references list bead recovery of the second-strand cDNA
before end repair and dA tailing. The private workflows carry the wild-type
and NAT10-null duplexes separately through those handoffs. The recovered
eluate feeds end preparation, and the graph shows the selected duplex with
a 3′ dA overhang at each end. The end-prep enzyme and buffer are tracked as
components of the original kit inventory.

The local depiction uses only the stages shared by E7760 and E7770. The
guides are reference revisions. The study's exact kit version, actual
strand marking, ligation adapters, PCR and reading geometry remain open.
The publisher version-of-record PDF and full-text routes still could
not be opened in this pass. No reads were sampled.
[NEB E7760 manual, workflow and sections 4.4–4.5](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7760_e7765.pdf)
[NEB E7770 manual, workflow and sections 4.4–4.5](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7770.pdf?hash=A989A3888DBD4BD9618C079300F0171D&rev=e03976a8a5dd4e499832ae79efa0c105)

## Common adapter ligation

Section 4.6 of both candidate NEB manuals places adapter ligation after
end preparation. Both list Ligation Enhancer and Ultra II Ligation
Master Mix and specify that the adapter comes from a separately
supplied oligo kit. Each private genotype route now follows its
end-prepared cDNA through that shared ligation handoff. The exact
adapter and sealed junction, branch-specific USER chemistry and
indexed amplification remain open.
[NEB E7760 manual, §4.6](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7760_e7765.pdf)
[NEB E7770 manual, §4.6](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7770.pdf?hash=A989A3888DBD4BD9618C079300F0171D&rev=e03976a8a5dd4e499832ae79efa0c105)

## Coupled RNA reduction and fragmentation

The original associated manuscript and the later same-method protocol support a single sodium borohydride treatment with both chemical reduction and RNA fragmentation. The graph now types the transition as chemical conversion and retains both effects in its product description. It leaves individual fragment endpoints and reacted site occupancy open.
[Associated manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC9361928/) · [Published detailed protocol](https://pmc.ncbi.nlm.nih.gov/articles/PMC9676198/)

## Wild-type HeLa readout

The associated manuscript describes paired HiSeq 2500 acquisition with
126 cycles. GSE162043 identifies the treated wild-type HeLa replicates
GSM4932136 and GSM4932138. The matched SRA experiments SRX9561937 and
SRX9561939 give fixed 126-base deposited mates in runs SRR13119874 and
SRR13119876. The instrument cycle mask, acquired indexes and occupied
sequencing contacts remain open.

Reduction changes the pairing behavior of ac4C during reverse
transcription. The analysis uses mapped C-to-T calls, with untreated and
NAT10-null libraries as controls. Adapter trimming, clipping and the
mismatch comparison happen after acquisition. The diagrams follow the
wild-type prepared RNA and retain the independent comparison library in
its own disclosure. The associated manuscript's library kit conflict and
the linked final-version access problem remain unresolved.

[Associated manuscript, RedaC:T-seq preparation and analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC9361928/) · [GEO GSE162043](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE162043) · [Wild-type run 1](https://www.ebi.ac.uk/ena/browser/view/SRR13119874) · [Wild-type run 2](https://www.ebi.ac.uk/ena/browser/view/SRR13119876)
