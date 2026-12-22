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
The publisher version-of-record PDF was later recovered (2026-12-20, below). No reads were sampled.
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

## (2026-12-20) recovered source: published article and supplements

Recovered by browser download from the
[publisher article page](https://www.sciencedirect.com/science/article/pii/S109727652200483X):
`mmc1.pdf` (Supplemental information: Figure S1–S7 legends), `mmc2.xlsx`
(Table S1), `mmc3.xlsx` and `mmc4.xlsx` (result tables) and `mmc9.pdf`, which is
the published article PDF. The scraper finds no library oligos in any of them.

- 🟢 Published STAR Methods, “NaBH4 treatment and RedaC:T-seq library
  preparation”, matches the associated manuscript: “DNase-treated Total RNA (1 mg)
  was ribodepleted using the NEBNext rRNA Ribodepletion step (NEB, Cat. #: E7850)”;
  “treated with 100 mM NaBH4 in a 20 ml volume at 55 C in the dark for 1 hr. This
  step reduces ac4C to tetrahydroacetylcytidine and fragments RNA to 100-200 bp”;
  “NEBNext UltraII Directional RNA Library Prep Kit for Illumina (NEB, Cat. #:
  E7760) … with the reverse transcription step performed at 48 C”; “HiSeq2500 …
  TruSeq V4.0 chemistry and sequenced for 126 cycles in paired-end mode”. (The PDF
  text renders µ as m.)
- 🟢 The published Key Resources Table still lists “Cat#:E6310L” and
  “NEBNext UltraII Directional RNA Library Prep Kit … Cat#:E7770S”. Both kit
  discrepancies are therefore in the version of record, not only the manuscript.
  The page discrepancy notices now cite the published version.
- 🟢 Table S1 (mmc2) lists RedaC:T-seq samples CX1–CX4 (GSM4932136–GSM4932139)
  as “125bp PE”. The Methods say 126 cycles and the matched SRA deposits store
  126 bases per mate. 🟡 This is a published one-base discrepancy; the model
  follows the Methods and deposits, and the page shows both values.
- 🟢 The Table S1 oligonucleotide sheet lists reporter RNAs and IVT, splint,
  Northern and qPCR oligos only. No adapter, index or library primer is given.

Model change: 🟡 the adapter-ligation step now draws the NEBNext Adaptor for
Illumina (hairpin, 5′ phosphate, 3′ T; `illumina.NEBNEXT_HAIRPIN`) as an inferred
standard vendor component. Both candidate kits (E7760 and E7770) ligate this
adaptor from a separately supplied NEBNext oligo kit; the study names neither.
The ligation geometry is the vendor 3′ T facing the cDNA 3′ dA. The page now
has visible reaction sequence.

Still open: which kit (E7760 vs E7770; dUTP/USER strand marking), which
depletion reagent (E7850 vs E6310L), the oligo kit and index set, the USER
opening, indexed PCR and a final library with known ends. The `kit_catalogue`
source item stays unaccounted because the published version does not settle it.

## Shared NEBNext library and representative 18S fragment — 2026-12-21

Sources read: the published STAR Methods and Key Resources Table, Results and the
Figure S2B caption, NCBI RefSeq
[NR_003286.4](https://www.ncbi.nlm.nih.gov/nuccore/NR_003286.4) and the NEB E7760/E7770
and E7335 manuals.

🟢 The Methods name E7760 (directional) and the Key Resources Table E7770S. This published
conflict stays on the page and in the register. Figure S2B shows C:T mismatches at the 18S
ac4C sites 1337 and 1842, and the Results report about 25 % C:T at 1842 in residual 18S reads.

🟡 Both kits are standard NEBNext Ultra II RNA chemistry. Under the standard vendor chemistry
rule (2026-12-20), the schematic draws the steps they share: random-primed RT, second-strand
synthesis, end preparation and dA-tailing, NEBNext Adaptor ligation, USER opening and PCR with
the NEBNext Universal and index primers. Both give the same P5–insert–index–P7 library.
Second-strand dUTP marking and strand selection (E7760 only) remain open, as do the index
member and index-read acquisition.

🟡 The representative RNA is 18S positions 1801–1869 of NR_003286.4. Position 1842 is the C
of UCCGU. In the wild-type route NaBH4 reduces ac4C1842, RT places A opposite it and the
second strand carries T, which reads as C:T. The NAT10-null route keeps an unmodified C.
