# ChIP-DIP — equal-bead-pool preparation and Illumina readout

Defining DOI: https://doi.org/10.1038/s41588-024-02000-5

Published final author-hosted PDF verified printedDOI/title/25November2024 date; publishedSI1 and SupplementaryData1(MOESM4) actualZIP/XML. Three originals. AssociatedAM and supersededpreprint chemistry excluded.

🟢 Publishedmain Methods3235–3285 and SI1 Methods380–587 describe prefragmented FA-crosslinked chromatin plus a physical pool of differently antibody/oligo-conjugated ProteinG beads. Selected graph starts with prepared sonicated chromatin; source sonicationQC aliquot and upstream nuclear/crosslink factory remain outside its boundary.

🟢 SI1 rendered originalp26 gives the whole modified example oligo:

`/5phos/TGACTTGNNNNNNNNTATTATGGTAGATCGGAAGAGCGTCGTGTACACAGAGTC/3Bio/`

🟢 Supplementary Information p. 26 uses color to identify the seven-base
Odd-compatible sticky end `TGACTTG`, eight-base UMI, nine-base antibody ID
`TATTATGGT`, 21-base i5 primer-binding site `AGATCGGAAGAGCGTCGTGTA`, and
nine-base spacer `CACAGAGTC`. The 5′ phosphate supports ligation and the
3′ biotin couples the reporter to a bead. Supplementary Data 1 first
order is `/5phos/TGACTTGNNNNNNNNAACTGTTCCAGATCGGAAGAGCGTCGTGTACACAGAGTC/3Bio/`.
The 96 orders differ at antibody identity. The figure's example identity
has no assigned antibody target here. The UMI deduplicates reporter reads.

🟢 ProteinGbeads1ml/20ul5mMNHSbiotin30minRT; magnetremove500ulbuffer/replace500ul1MTris7.4 for30min;2xPBSt/resuspend retainedoriginalstoragebuffer. Graph explicitly separates and saves that original buffer before PBSt washing and consumes the saved produced stock for resuspension; wash fractions are different physical material. Oligo20ul10uM+75ulPBS+5ul1mgmlstreptavidin30minRT yields909nM(streptavidin molecule-based);1:4→227nM;fresh1:40→5.675nM. Selected14ul binds10ulbiotinylatedbeads in200ulbindingbuffer30minRT;2xM2/2xPBSt. A representative-well20% aliquot is removed for terminaltag/half-productPCR10cycles/Tapestation oligoQC, not returned to production.

🟢 Couple2.5ugantibody overnight4°C;2xPBSt;blockfreebinding sites200ulPBSt/4mMbiotin/2.5ughumanIgGFc15minRT;2xPBSt+2mMbiotin. Pool equal10ulbeads perantibody or separately titrated bead quantities; selected graph uses equal-pool branch with postQC quotas explicitly unassembled. PooledIP1hRT inlysate/PBSt+10mMbiotin+PIC+2.5ugFc per10ulbeads;2xwashI150mMNaCl/2xII500mMNaCl/2xM2.

🟢 OnbeadNEBNextE6050L T4polymerase/T4PNK20°C15min repair/blunt/phosphorylate;PBSt/100mMEDTAquench/2xPBSt. NEBNextE6053LdA-tail37°C15min; samequench/washes. **Source notation difference:** SI1 originalPDFp29 chromatin dA-tail paragraph parenthetical says Klenow(3′→5′exo), next sentence Klenow(exo−). The model keeps source dA-tail function and both printed values, without choosing a complete exonuclease form. The printed parenthetical lacks a minus; this is a notation difference, not by itself proof of a biochemical error. The schematic carries both source locations and retains this caveat.

🟢 DPM split-pool ligation attachescommonstickyend to DNA, then≥6roundsOdd/Even/Terminaltags(usually6rounds24–36tags),5minRT each with2mMbiotin/5.4uMProteinG. DNA and antibodyoligos on the same bead acquire shared combinatorial tags; this is not a covalent antibodyID–genomicDNA fusion. Wholetagstrands/roundplate assignments remain unassembled; cited SPRITE methods40 are unread, not inherited.

🟢 Resuspend1mlPKbuffer; select actual.05–4% bead aliquots;8ulPK55°C2h1200rpm then65°Covernight1600rpm;ZymoIC/6xbuffer/elute21ul. Q5PCR9–12cycles:21ulDNA+2uli5(12.5uM)+2uli7(12.5uM)+25ul2xQ5;1.2xSPRI/elute20ul/2%gel removesunusedprimers. Each actual library aliquot receives a unique primerpair as another indexround. SI300cycle runs100R1+200R2;200cycle50+150. Main also lists AVITI; no universal mask is inferred. R1DNA vsBPM antibody classes;R2split-pooltags. Computational cluster/antibody assignment retains genomicDNA alignment-position dedup versus antibody-ID UMI dedup. No computed assignment is drawn as a physical fraction.

🟡 The schematic follows the separate genomic and antibody molecules through
barcoding, isolation, indexed PCR and gel recovery. Full native
DPM/Odd/Even/Terminal oligo orders, selected tag members, selected index
sequences and exact bead-to-target assignments remain open.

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
300-cycle Illumina branch. It marks both read entry sites on the
inferred full Illumina library arms, represents the shared split-pool
barcode on both DNA classes, and tracks the PCR aliquot through SPRI
and gel purification. Actual loaded primer stocks, the index cycle mask,
per-round tag members and occupied junctions remain open.


## Scope of the cited SPRITE method

ChIP-DIP Supplementary Note 1 cites SPRITE for split-and-pool barcoding with
modifications. SPRITE Box 1 describes ligating DPM to dA-tailed DNA followed
by Odd, Even and Terminal members. It supplies the precedent for PCR
completion of the Read 1 arm at the DPM side and Read 2 arm at the Terminal
side. ChIP-DIP specifies its own DPM, six or more tagging rounds, unique
i5/i7 primer pairs, and full Illumina adaptors produced by PCR. These
sources support the inferred constant P5/P7 termini and read-entry
orientation for the two ChIP-DIP products. [Cited SPRITE protocol](https://doi.org/10.1038/s41596-021-00633-y)


## Antibody-ID PCR precursor

Supplementary Note 1, “Antibody-ID oligo design” (published SI p. 26),
puts the Odd-compatible ligation end at the reporter’s 5′ phosphate.
The selected pre-PCR view retains that junction upstream of the UMI,
antibody identity and i5-binding/spacer region. It also retains the
reporter’s covalent 3′ biotin. The published 21-base i5 site is the reverse
complement of the 3′ end of the standard Illumina Read 1 arm. The inferred
i5 primer can extend towards the reporter's 5′ end, copying antibody ID
first, then its UMI and the attached barcode. The native 3′ biotin spacer
is outside that copy. The selected Odd member and actual first-cycle
occupancies remain unresolved.

The publication release's `assets/dpm96.fasta` gives the DPM6A1 trimming
reference `TGGGTGTTTT`. Its first eight bases are identifiers, its ninth
is a constant T, and the final T corresponds to the genomic dA. The
example configuration records a Terminal-first Read 2, then alternating
Odd and Even tags. The BPM FASTA uses reverse complements of the ordered
antibody IDs, confirming Read 1 orientation. These references give
read intervals and leave full ordered DPM and split-pool strands open.
The archive's FASTQ examples are explicitly simulated. No biological
reads were sampled in this review. [Publication-pinned pipeline](https://doi.org/10.5281/zenodo.13952458)

The authors' lab protocol gives the same reporter order and i5/i7
reaction roles. Its own PCR schedule and SPRI elution volume differ from
the selected published Supplementary Information. [Lab protocol DOCX](https://guttmanlab.caltech.edu/wp-content/uploads/2023/06/ChIP-DIP-protocol.docx)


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

## DPM adapter drawn from the cited SPRITE protocol (2026-12-20)

Round 2026-12-20-unresolved-primers. ChIP-DIP Supplementary Information,
“Split-and-pool barcoding”, says barcoding “was performed as previously described
(ref. 5) with modifications”; ref. 5 is the SPRITE Nature Protocols paper
(Quinodoz et al. 2022). Its Supplementary Table 2 prints the DPM strands. The
ChIP-DIP publication pipeline's `dpm96.fasta` lists the same 96 Plate-6 members
(DPM6A1 `TGGGTGTTTT` = the 3′ ten bases of DPM6bot1; DPM6B1 = DPM6bot2, and so on).

- 🟡 DPM6 A1 top: `/5Phos/AAACACCCAAGATCGGAAGAGCGTCGTGTA/3SpC3/`; DPM6bot1:
  `/5Phos/TGACTTGTCATGTCTTCCGATCTTGGGTGTTTT` (SPRITE 2022 Supplementary Table 2,
  sheets DPM_Top_Plate6 A1 and DPM_Bottom_Plate6). Computed: 20 bp paired, a 3′ dT
  overhang on the bottom strand, a single-stranded bottom 5′ `TGACTTG` + `TCATG`
  and a single-stranded top 3′ `GCGTCGTGTA`. The bottom 5′ `TGACTTG` equals the
  reporter oligo's Odd-compatible end, and the top strand's last 21 bases equal the
  reporter's printed i5 site. The member is representative: ChIP-DIP does not print
  which DPM each well received.
- 🟡 The graph now draws the DPM-ligated duplex (DPM at both genomic ends), the tagged
  genomic strand (tags at the DPM sticky end, i5 site at its 3′ end) and the i5
  primer contact on both genomic and antibody-ID strands. The final genomic library
  now includes the far-end DPM copy between insert and split-pool tags.
- 🔴 Still not printed by ChIP-DIP: Odd/Even/Terminal tag oligo strands (the pipeline
  config lists only their read identifiers, with SPRITE-style names such as
  EvenBot_1-A1), the per-bead tag members, and the selected i5/i7 index sequences.
  Next: draw representative SPRITE 2022 Table 2 Odd/Even/Terminal duplexes after
  matching the pipeline identifiers to that table.
