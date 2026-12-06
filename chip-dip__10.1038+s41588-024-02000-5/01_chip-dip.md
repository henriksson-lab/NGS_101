# ChIP-DIP — equal-bead-pool preparation and Illumina readout

Defining DOI: https://doi.org/10.1038/s41588-024-02000-5

Published final author-hosted PDF verified printedDOI/title/25November2024 date; publishedSI1 and SupplementaryData1(MOESM4) actualZIP/XML. Three originals. AssociatedAM and supersededpreprint chemistry excluded.

🟢 Publishedmain Methods3235–3285 and SI1 Methods380–587 describe prefragmented FA-crosslinked chromatin plus a physical pool of differently antibody/oligo-conjugated ProteinG beads. Selected graph starts with prepared sonicated chromatin; source sonicationQC aliquot and upstream nuclear/crosslink factory remain outside its boundary.

🟢 SI1 rendered originalp26 gives the whole modified example oligo:

`/5phos/TGACTTGNNNNNNNNTATTATGGTAGATCGGAAGAGCGTCGTGTACACAGAGTC/3Bio/`

🟢 Color and caption assign7ntOdd-compatiblestickyend TGACTTG,8ntUMI,9ntantibody-ID TATTATGGT, then i5primer-bindingregion/spacer. The precise functional boundary within the combined final30nt is not modelled.5′phosphate enables ligation;3′biotin bead coupling. SupplementaryData1 originalZIP/XML A2 first oligo is `/5phos/TGACTTGNNNNNNNNAACTGTTCCAGATCGGAAGAGCGTCGTGTACACAGAGTC/3Bio/`; originalA2–A97 are96sequence orderings, not96new protocols. Study-specific target-to-example-oligo assignments remain unassembled. Antibody barcode is a feature identity, not a sample/cell index; oligo UMI deduplicates antibody-ID reads, not all genomic DNA.

🟢 ProteinGbeads1ml/20ul5mMNHSbiotin30minRT; magnetremove500ulbuffer/replace500ul1MTris7.4 for30min;2xPBSt/resuspend retainedoriginalstoragebuffer. Graph explicitly separates and saves that original buffer before PBSt washing and consumes the saved produced stock for resuspension; wash fractions are different physical material. Oligo20ul10uM+75ulPBS+5ul1mgmlstreptavidin30minRT yields909nM(streptavidin molecule-based);1:4→227nM;fresh1:40→5.675nM. Selected14ul binds10ulbiotinylatedbeads in200ulbindingbuffer30minRT;2xM2/2xPBSt. A representative-well20% aliquot is removed for terminaltag/half-productPCR10cycles/Tapestation oligoQC, not returned to production.

🟢 Couple2.5ugantibody overnight4°C;2xPBSt;blockfreebinding sites200ulPBSt/4mMbiotin/2.5ughumanIgGFc15minRT;2xPBSt+2mMbiotin. Pool equal10ulbeads perantibody or separately titrated bead quantities; selected graph uses equal-pool branch with postQC quotas explicitly unassembled. PooledIP1hRT inlysate/PBSt+10mMbiotin+PIC+2.5ugFc per10ulbeads;2xwashI150mMNaCl/2xII500mMNaCl/2xM2.

🟢 OnbeadNEBNextE6050L T4polymerase/T4PNK20°C15min repair/blunt/phosphorylate;PBSt/100mMEDTAquench/2xPBSt. NEBNextE6053LdA-tail37°C15min; samequench/washes. **Source notation difference:** SI1 originalPDFp29 chromatin dA-tail paragraph parenthetical says Klenow(3′→5′exo), next sentence Klenow(exo−). The model keeps source dA-tail function and both printed values, without choosing a complete exonuclease form. The printed parenthetical lacks a minus; this is a notation difference, not by itself proof of a biochemical error. The schematic carries both source locations and retains this caveat.

🟢 DPM split-pool ligation attachescommonstickyend to DNA, then≥6roundsOdd/Even/Terminaltags(usually6rounds24–36tags),5minRT each with2mMbiotin/5.4uMProteinG. DNA and antibodyoligos on the same bead acquire shared combinatorial tags; this is not a covalent antibodyID–genomicDNA fusion. Wholetagstrands/roundplate assignments remain unassembled; cited SPRITE methods40 are unread, not inherited.

🟢 Resuspend1mlPKbuffer; select actual.05–4% bead aliquots;8ulPK55°C2h1200rpm then65°Covernight1600rpm;ZymoIC/6xbuffer/elute21ul. Q5PCR9–12cycles:21ulDNA+2uli5(12.5uM)+2uli7(12.5uM)+25ul2xQ5;1.2xSPRI/elute20ul/2%gel removesunusedprimers. Each actual library aliquot receives a unique primerpair as another indexround. SI300cycle runs100R1+200R2;200cycle50+150. Main also lists AVITI; no universal mask is inferred. R1DNA vsBPM antibody classes;R2split-pooltags. Computational cluster/antibody assignment retains genomicDNA alignment-position dedup versus antibody-ID UMI dedup. No computed assignment is drawn as a physical fraction.

🟡 The schematic retains local modified antibody oligo/typed features, beadconjugate factory/QC/stock fractions, actual bead pooling before IP, repair/dA/DPM/sharedtags and aliquot-specific library preparation. Whole DPM/Odd/Even/Terminaltag geometry, primer orderings, occupiedproducts, exact bead-to-target assignments and complete aliquot inventories remain unassembled.

Source investigation closed within the selected three-original ceiling before model construction. This capped positive read is not a complete source/reaction/absence audit. Missing-information claims are empty.

Deferred originals and applicability questions:

- Published MOESM2 and other supplementary data remain unread/deferred; metadata selection of MOESM2 replaced before opening with directly cited oligo workbookMOESM4.
- Cited SPRITE original/tag sources and complete run-specific primer/plate assignments remain ordinary unread originals; no inherited recipe. AssociatedAM and preprint excluded as alternate/superseded authorities.


🟡 The graph distinguishes end repair and A-tailing from bead barcoding.
The selected bead aliquot passes through protein digestion and then
crosslink reversal. The isolated DNA enters PCR as separate genomic
and antibody-ID classes. The PCR view identifies the two indexed
primer roles, with their exact sites and full tag geometry unresolved.

The catalogue schematic follows the published equal-bead pool and the
300-cycle Illumina branch. It marks the two regional read roles, represents
the shared split-pool barcode on both independent DNA classes, and tracks
the real PCR aliquot through SPRI and gel purification. The exact primer
sites, per-round tag members, sequencing index mask, and occupied
junctions remain open.


## Scope of the cited SPRITE method

ChIP-DIP Supplementary Note 1 cites reference 5 for split-and-pool barcoding with modifications. The cited SPRITE protocol describes DPM ligation to dA-tailed DNA, followed by Odd, Even, Odd and Terminal ligations. Its standard read parsing finds the first DNA tag in Read 1 and later tags in Read 2. ChIP-DIP reports its own DPM and at least six further tagging rounds, with a 100/200-cycle sequencing configuration for 300-cycle runs. Its Read 2 is allocated to recovering the full split-pool barcode. The SPRITE method establishes the inherited tagging strategy. Exact ChIP-DIP tag membership, primer binding sites and PCR index sequences still require ChIP-DIP-specific evidence. [Cited SPRITE protocol](https://doi.org/10.1038/s41596-021-00633-y)


## Antibody-ID PCR precursor

Supplementary Note 1, “Antibody-ID oligo design” (published SI p. 26),
puts the Odd-compatible ligation end at the reporter’s 5′ phosphate.
The selected pre-PCR view retains that junction upstream of the UMI,
antibody identity and i5-binding/spacer region. It also retains the
reporter’s covalent 3′ biotin. The indexed sequencing view separately
shows the regional read roles. The selected Odd member and the
specific occupied i5 contact remain unresolved.

The study pipeline's Paper branch describes the DPM trimming reference
as a bottom-tag interval followed by a T complementary to the genomic
3′ dA. This establishes the local A–T contact. The trimming interval alone
leaves the full ordered DPM strands and the sealed junction unresolved.
[Study pipeline, DPM FASTA description](https://github.com/GuttmanLab/chipdip-pipeline/tree/Paper)


## Antibody reporter contact with an Odd tag

Supplementary Note 1 identifies the ordered reporter’s 5′-phosphorylated
`TGACTTG` as its Odd-compatible sticky end. The cited SPRITE Table S5,
sheet Odd_Top, gives the representative Odd2Top1 5′ tip `CAAGTCA`.
The supplementary contact panel checks the antiparallel pairing of
these seven bases. The panel represents a reference Odd end. The
specific tag member and the complete genomic and antibody reporter
ligation products remain open.
[ChIP-DIP](https://doi.org/10.1038/s41588-024-02000-5)
[Cited SPRITE Table S5](https://doi.org/10.1016/j.cell.2018.05.024)

## DNA recovery after crosslink reversal

Supplementary Information specifies a Zymo IC column, six sample volumes
of D4014 binding buffer, and elution in 21 µL water. The period D4014 manual
supplies the reference column loading and wash operations. The schematic
keeps the load filtrate, wash filtrate and used column separate from the
water eluate that supplies indexing PCR. The study's wash settings and
recovery of individual genomic and antibody-ID molecules remain open.
[Zymo D4014 guide, version 1.2.1](https://files.zymoresearch.com/protocols/_D4003T_D4003_D4004_D4013_D4014_DNA_Clean_Concentrator_-5_ver_1_2_1_LKN-SW__1.pdf#page=6)

### Separate end-preparation quenches and washes

The published Supplementary Information (p. 29, Chromatin End Repair
and dA-tailing) adds EDTA in PBSt after each enzymatic reaction and
then washes the retained beads twice with fresh PBSt. The schematic
shows each EDTA treatment before the corresponding physical wash.
The selected blunt duplex carries into dA-tailing, and the selected
dA-tailed duplex carries into DPM ligation.

### Preparative gel recovery

The published Supplementary Information, “Library Preparation,” specifies
a 2% Invitrogen G401002 gel after SPRI cleanup to remove unused primers.
The manufacturer identifies G401002 as a 2% E-Gel EX cassette. The E-Gel
user guide describes excision of the selected agarose slice for DNA
isolation. The graph follows the selected slice into a separate DNA
recovery step and preserves both indexed DNA classes. ChIP-DIP’s
size window, extraction reagent and electrophoresis settings remain open.
[Invitrogen G401002 certificate](https://documents.thermofisher.com/TFS-Assets/certificate/ISR/COA/COA_G401002_U291122-02_1.pdf) ·
[E-Gel manual MAN0017050, pp. 44–45](https://www.thermofisher.com/TFS-Assets/LSG/manuals/MAN0017050_egel_powersnapsystem_UG.pdf#page=45)


The sequencing section of the published Supplementary Information gives asymmetric reads. The gel-recovered genomic and reporter DNA go to the same paired-end acquisition. Read 1 contributes genomic or antibody-ID sequence, and Read 2 supplies split-and-pool barcode tags. The displayed route uses the reported 300-cycle allocation. [Defining article and supplements](https://doi.org/10.1038/s41588-024-02000-5)
