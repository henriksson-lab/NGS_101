# 5PSeq

[Defining publication](https://doi.org/10.1016/j.cell.2015.05.008).

🟢 One readoriginal: associatedauthor manuscriptNIHMS688997/PMC4461875, main51/135–141/Figure1Acaption385. Standardfetchreturned onlythisvalidatedoriginal; actualnamedSI1–7files remainmanualTDMgates. Same-mainJATS labels themgeneric1–7, withnoverifiedmappingtoExtendedExperimentalProcedures/primerTables. Do notclaimallsevencontainchemistry or that theDOCXidentityalreadyestablishesitasthedetailedprotocol. Publishedfinal-equivalenceunverified, noHТ-5PSeqrecipe inherited.

🟢 Source-positive5PSeq starts50–100µgDNA-freetotalRNA, **directRNA5′PligationwithoutCIP/TAP**, thenpoly(A)enrichment(orrRNAdepletionalternative), RNAfragmentation/randomhexamerRT, streptavidincaptureofcDNAcontainingthe5′ligatedoligo, andIlluminalibraryproduction. This fragment/randomRT/capture route differs fromPAREoligodT/MmeIshort-tagpreparation; sharednative5′Ppopulation alone isnot thedistinction. No exactfragmentreagent/ligase/oligodose/vendorreadoutrecipe isborrowed.

🟢 Figure1A says5′RNAisligatedtoa **DNA/RNAoligocontainingamolecularbarcode**; main141 explicitlycollapsesreadsusingrandombarcodes. This is a random molecular UMI. The associated manuscript alone leaves the oligo composition and read span open. Published Table S2 resolves the oligo order, sugar placement and biotin position below. RandomhexamersareRTprimingclasses, notadditionalUMIs.

🟡 Figure 1A and Methods lines 135–137 support the regional 3′-to-5′ join between the barcode-bearing DNA/RNA oligo and the native RNA 5′ phosphate. The model marks the bond and retains the molecular barcode on the oligo segment. The oligo's 3′ hydroxyl is inferred from bond polarity. Native occupancy remains unassigned. The subsequent RNA fragmentation is a separate typed step after poly(A) enrichment, with mechanism, conditions and exact fragment ends unassigned. Source5′capcontrol firstusesCIPthenTAP; composite5′cap+5′PcontrolomitsCIPandusesTAP. Theseare separatecontrolbranches, not extraenzymesinthenative5PSeqproduction. Random-fragment/rephosphorylatedRNAcontrolsandCHX/ribosomefractionapplicationbranches also remainseparate.

🟢 17ntupstreamstopcodoncoverage and3ntperiodicity areanalysisofexonucleolyticRNAdecayends, notRNase-generated28ntRPFproduction or proofthat everyselectedmoleculewasribosomebound. No mandatorytranslationinhibitororRNaseIfootprintingstep isinserted. PrimarysourceNGSreadmode/cycle/indexvalues remainunassembled.

🟡 Earlier source inventory, before the publisher supplement was recovered. Manifest/JATSnames`NIHMS688997-supplement-1.pdf`…`-5.pdf`,`-6.docx`,`-7.xls`, buttheircontentroles areunverified. RequestsrecordtheactualnamedURLandthismappingquestion; no guessedpublisherpath/claimthateverySIischemistry. Directlylinkedauthor5PSeqsite isordinaryunread, notcalledinaccessiblewithoutretrieval. No acceptedabsenceaudit or publiccompleteprotocol.


🟡 The local private partial graph instantiates only the primary poly(A)-enrichment route after native5P ligation. TotalRNA remains a mixture; the drawn5P molecule is one source substrate class, not all input molecules. Captured cDNA and nonretained fractions remain distinct with unknown recovery. Randomhexamer primers carry no UMI feature; the unlocated randommolecule feature stays on the sourceDNA/RNAoligo chemical metadata. Independent prepared cap-control stocks have unresolved common-sample allocation; capCIP→TAP and compositeTAPwithoutCIP stay outside native production. Controls' downstream libraries, library loading allocations and whole final molecules are not fabricated.

## Deposited adapter and second-strand handoff

The original *S. cerevisiae* sample GSM1541704 in GSE63120 prints the
rP5_RND hybrid order with a fixed DNA handle followed by RNA CU and
eight variable RNA bases. It also names the 5′-biotinylated
BioNotI–P5–PET primer and places its single second-strand synthesis
cycle before HighPrep cleanup and streptavidin capture. The new
private preview checks the primer's 28-base local contact on a
conditional first-strand copy. The biotin enters on this second-strand
primer. The output shows the selected molecular class without
assigning native occupancy.

The record delegates library finishing to the cited 3′T-fill article
and describes local exceptions. The published supplement establishes the common adapter and indexed
primer family. The actual index member and full run settings remain
open. No reads were sampled.
[Author-deposited preparation](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1541704) ·
[Cited 3′T-fill Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC3597643/)

The private model now follows the representative duplex made by one
cycle of second-strand synthesis into HighPrep recovery and
streptavidin capture. The unpaired tail and biotin stay on the
second-strand primer. The later same-author protocol corroborates
capture of biotinylated duplex cDNA as an intermediate. The original
sample's complete library finishing and read geometry remain open.
[Detailed 5PSeq follow-up protocol](https://pmc.ncbi.nlm.nih.gov/articles/PMC4732566/)

## On-bead library finishing

The GSM1541704 extraction record describes end repair and A addition
after the bound cDNA is washed. It names a common adapter prepared
from P7MPX_linker_for and P7MPX_linker_rev. The adapter-ligated material
stays on the beads through washing and enters PCR with PE1.0 and indexed
PE2_MTX. HighPrep size selection follows PCR and enriches the 300–500 bp
library fraction. The cited 3′T-fill Methods describe a related on-bead
workflow with a differently named linker and PCR format. This model
follows the local 5PSeq instructions. The precise adapter, relevant kit
revision and exact primer ordering and placement remain open.
[Author-deposited preparation](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1541704)
[3′T-fill Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC3597643/)

## Molecular state follow-up

The associated manuscript Results, “Quantifying mRNA degradation
intermediates,” distinguish the initially capped and monophosphorylated
RNA classes. The 5′ cap control now shows the hydroxyl class after CIP
and the newly exposed monophosphate after TAP. The composite control
retains pre-existing monophosphates through TAP. Both previews show
representative end classes and leave recovery and later control-library
geometry unresolved.

The native yeast preparation now distinguishes post-PCR HighPrep size selection from a generic cleanup. A retained 300–500 bp class proceeds to the production aliquot, with excluded fractions remaining outside sequencing. [Author-deposited preparation](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1541704)

### Recovered published Supplemental Information

Published Table S2 confirms the 8-base RNA UMI and identifies the
two P7MPX common-adapter strands. The model pairs those orders and
shows their compatible 3′ dT at a representative dA-tailed junction.
The procedure calls the indexed PCR primer PE2_MTX. The table
lists the corresponding twelve-member family as PE2_MPX. The
model shows the shared structure and leaves the sample index and
occupied PCR contacts unassigned.
[Cell Supplemental Information](https://ars.els-cdn.com/content/image/1-s2.0-S0092867415005565-mmc1.pdf)

## Delegated library construction

The published 5PSeq supplement names T4 RNA ligase 1, Oligotex,
the fragmentation buffer and Dynabeads M-280 Streptavidin. It cites the
Wilkening 3′T-fill workflow after second-strand synthesis. That original
establishes the bead-bound workflow and its wash boundaries. Its Table S3
puts indexes in its ligated P7 linker. The 5PSeq Table S2 instead puts
the six-base sample index in the PE2_MPX amplification primer. The
5PSeq figure uses the local adapter and amplification orders and the local
HighPrep size selection. The published 5PSeq supplement also separates
the native 5′P route from the pretreated control aliquots. The archived mates have fixed lengths. Physical sequencing-primer
occupancy and run cycles remain open.

[Wilkening et al. 2013, Materials and Methods, 3′T-fill](https://pmc.ncbi.nlm.nih.gov/articles/PMC3597643/)

## Selected yeast sequencing run

GEO GSM1541704 (by_mono_1_p) is a BY4741 monosome-fraction sample
from the by_mono_p condition in published Table S3. The sample record
names S. pombe RNA and polyadenylated in vitro transcript controls
in the starting mixture. It links to experiment SRX756027 and paired
HiSeq 2000 run SRR1646629. The NCBI experiment package reports fixed 43-base Read 1 and 44-base Read 2 application reads. The sample index member, occupied sequencing-primer sites and programmed read/index cycles remain open. [NCBI run experiment package](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR1646629&rettype=full&retmode=xml)

The bead-bound end-repair, dA-tailing and representative P7MPX ligation
views carry the same copied rP5_RND handle and eight-position molecular
barcode from the captured cDNA. The amplified view retains that
internal region through library recovery and loading. The full
primer-side and adapter-side PCR ends remain unassigned.

The PE2_MPX 3′ arm is now checked against the representative
sealed adapter. The paired interval includes the complementary
linker body and the insert-side dA. PE1.0 occupancy and the
selected sample index remain open.


The 5PSeq supplement delegates the post-second-strand workup to
Wilkening et al. and describes successive washes of the DNA-bound
beads. The graph carries the retained duplex through the wash after
repair and the wash after dA tailing into adapter ligation. The
predecessor supplies the wash order. The selected 5PSeq route uses
its own published common adapter and indexed primer family.

[Delegated 3′T-fill Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC3597643/)

The inferred bead-bound library checks the PE1.0 footprint across the filled
P5 flank and the opposing PE2_MPX footprint at the joined adapter. A separate
reference panel checks PE1.0 binding on the modeled PE2_MPX extension product.
Occupancy across the native population remains open.


## Reading the native 5PSeq library

The open diagram follows the tagged end of the RNA into the biotin-bearing cDNA and the recovered indexed library. The bead-bound PCR product is inferred for the selected strand class and its two amplification-primer contacts are checked. The eight random RNA bases beside the captured 5′ end support molecule deduplication. The PE2_MPX primer supplies a separate six-base sample index. For GSM1541704 the archive establishes paired reads and fixed 43- and 44-base mates. The exact cycle mask, selected index and occupied sequencing contacts remain open. The capped and composite preparations are shown separately from the native 5′ phosphate route.

The open route follows the same tagged material through enrichment, second-strand
extension, bead capture, end processing, PCR, size selection and the HiSeq handoff.
The deposited protocol supplies the retained 300–500 bp fraction. The readout shows
the indexed duplex from that fraction. [Selected yeast sample GSM1541704](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1541704) · [Published 5PSeq supplement](https://ars.els-cdn.com/content/image/1-s2.0-S0092867415005565-mmc1.pdf)

[Published Supplemental Experimental Procedures and Table S2](https://ars.els-cdn.com/content/image/1-s2.0-S0092867415005565-mmc1.pdf) · [Selected run descriptor](https://www.ebi.ac.uk/ena/browser/api/xml/SRR1646629?format=xml)

## Conditional fill at the bead-bound P5 end

The ordered BioNotI–P5–PET oligo leaves a 5′ tail on the biotinylated second strand after annealing to the cDNA. The extension step uses that already bound oligo. A retained 5′ overhang can template fill of the opposing recessed 3′ end during end repair. The model shows this selected product, then both 3′ dA overhangs and a representative P7MPX join. The repaired strand supports the complete PE1.0 footprint opposite the PE2_MPX footprint on the sealed linker side. The original biotin stays on the parental strand. Both local contacts are now checked on a source-supported candidate. Exact native retention during repair and early-cycle occupancy remain open alongside the sample index and acquired cycles. [5PSeq Supplemental Experimental Procedures and Table S2](https://ars.els-cdn.com/content/image/1-s2.0-S0092867415005565-mmc1.pdf) [Delegated Wilkening et al. 3′T-fill preparation](https://pmc.ncbi.nlm.nih.gov/articles/PMC3597643/) [NEB E6040 end-repair reference](https://www.neb.com/en/protocols/protocol-for-use-with-nebnext-dna-library-prep-master-mix-set-for-illumina-e60401)
