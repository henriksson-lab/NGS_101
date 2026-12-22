# LAF-Seq

Li, Ko and Li (2015), *High-resolution Digital Mapping of N-Methylpurines in Human Cells Reveals Modulation of Their Induction and Repair by Nearest-neighbor Nucleotides*. [Defining published article](https://pmc.ncbi.nlm.nih.gov/articles/PMC4645595/)

## First extension from the recovered library precursor

Published Table 1 and the library preparation Methods identify the recovered single-stranded DNA as carrying P1 on its original 5′ end and RC-A1 on its original 3′ end for the selected barcode-1 example. Figure 3 shows this adapter pair for an amplified BRAF exon 15 fragment. The original Table 1 ordering for RC-A1 is `Phosphate-ATCGTTACCTTAGCTGAGTCGGAGACACGCAGGGATGAGATGG-inverted T`. The library PCR uses adapter A `CCATCTCATCCCTGCGTGTCTC` and P1 `CCTCTCTATGGGCAGTCGGTGAT`.

The first extension uses adapter-ligated DNA recovered from the second capture. The full A primer matches the terminal body of RC-A1 by reverse complement and initiates the first complementary copy within the library PCR. The resulting copy ends at the complement of P1. The source recognises an inverted dT on the original strand and the model retains it as a terminal modifier. The human insert stays symbolic. The reverse complement of the manufacturer’s barcode 1 sequence matches the structured sample-barcode region in RC-A1. [Barcode reference](https://documents.thermofisher.com/TFS-Assets/LSG/manuals/MAN0017530_TorrentSuite5.8_UG.pdf#page=400)

## Scope

The private preview follows the selected human DNA fragment through both adapter joins, PCR and Ion 318 loading. The Torrent Suite guide establishes the barcode identity and boundaries for the selected example. The exact Ion particle-bound strand, physical sequencing primer and acquired length remain open.

## Opposite PCR copy and sequencing handoff

The full P1 primer pairs with the complement created by the A-initiated
first copy. The private page now computes that opposite extension and
shows a selected duplex with both verified primer sites. The reported
10–14-cycle PCR, analytical aliquot and barcoded library pool follow the
published Methods. The schematic shows the selected RC-A1 barcode duplex
in the pool, then separates OneTouch 2 template preparation on Ion Sphere
particles from loading the template-bearing particles onto the Ion 318
chip. The particle-bound strand and primer geometry remain unspecified
in the schematic. The Methods identify the RC-Ai end for Ion PGM acquisition.
The exact physical sequencing-primer order and acquired length remain open.
[Published library and sequencing Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4645595/)

The OneTouch 2 system guide, MAN0014388 Rev. A.0, identifies multiple
PGM templating kits and points to the applicable kit guide for detailed
preparation. The study's system name alone leaves the kit and revision
unassigned. [OneTouch 2 system guide, pp. 53–57](https://documents.thermofisher.com/TFS-Assets/LSG/manuals/MAN0014388_IonOneTouch2Sys_UG.pdf#page=53)

## Recovery before library PCR

The published library preparation Methods describe alkaline elution
from the second streptavidin-bead capture and drying before PCR.
A small fraction of the eluate is used for ligation-efficiency qPCR.
The private schematic now separates the recovered DNA from the
residual bead fraction and assigns the analytical aliquot separately.
The production portion of the recovered single strands feeds the
verified A-initiated first-copy step. This view uses the human genomic
DNA route with an inferred local BRAF contact and otherwise symbolic
insert bases. [Published Methods, library preparation](https://pmc.ncbi.nlm.nih.gov/articles/PMC4645595/)

## Second ligation and capture

The Methods and Figure 3 place T7 DNA ligase and biotinylated
oligonucleotides between the first RC-Ai elution and the second
streptavidin capture. Table 1 specifies BRAF15-1 as an oligo used
to assist P1 ligation. Its terminal interval is the reverse
complement of P1. The model displays that local contact and marks
the intended P1 junction on a representative product before
capture, washing and recovery. The directly observed
occupancy of the human DNA contact during the P1 ligation and historical
Ion sequencing-primer geometry remain open. No reads were sampled.
[Published article](https://pmc.ncbi.nlm.nih.gov/articles/PMC4645595/)

## Particle enrichment reference

The OneTouch guide distinguishes preparation of templated particles from
enrichment before chip loading. The private model shows this as a
conditional reference between the source's named instrument and Ion 318
chip. The study's exact kit and particle-bound strand remain open.
[Ion PGM Template OT2 200 guide, chapters 3–4](https://assets.thermofisher.com/TFS-Assets/LSG/manuals/MAN0007220_Ion_PGM_Template_OT2_200_Kit_UG.pdf)

### Conditional OneTouch templating and recovery

The published route names the OneTouch 2 system and Ion 318 chip.
The OT2 200 reference guide separates particle and library emulsification
from PCR, emulsion breaking and particle recovery. The private library
route now carries these material states into template-positive enrichment
and then chip loading. The actual study kit, primer contacts, particle-bound
strand and sequencing cycles remain open.
[OT2 200 guide, chapter 3 and instrument status glossary](https://assets.thermofisher.com/TFS-Assets/LSG/manuals/MAN0007220_Ion_PGM_Template_OT2_200_Kit_UG.pdf)

## Library and analytical allocations

The small ligation assay aliquot and the production PCR input each carry
the selected eluted dual-adapter strand. The PCR view follows the first
A-primed copy into P1 extension. Both the Bioanalyzer aliquot and the
library retained for pooling carry the selected amplified duplex.

The real-time PCR estimate is a separate analytical result. The paper
specifies that the retained libraries were sequenced from the RC-Ai end
on the complementary strand and that the barcode was trimmed before
alignment. The 2014 OT2 200 kit guide identifies one compatible period
workflow for OneTouch 2. The exact study template kit and native read
configuration remain open.
[Thermo Fisher OT2 200, MAN0007220 Rev. A.0](https://manualzz.com/doc/4140558/life-technologies-ot2-200-kit-ion-pgm-template-user-guide)


## BRAF exon 15 contact at the P1 ligation

Figure 1 identifies two consecutive functional regions of the biotinylated splint. For BRAF15-1, the 3′ arm is the exact complement of P1. Table 1 assigns the 5′ arm to the nontranscribed strand of BRAF exon 15. The schematic computes an inferred genomic 5′ contact from that arm and pairs both sides of the intended nick. This applies to a selected BRAF molecule, with the downstream insert and lesion boundary still symbolic. The figure shows the selected copied barcode-1 duplex with the Ion readout.

[Published Figure 1, Table 1 and library Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4645595/)

## RC-A1 ligation and read direction

The Methods specify single-strand ligation of RC-Ai to the fragment’s
3′ end. Table 1 supplies the RC-A1 order, including its 5′ phosphate
and 3′ inverted dT. The schematic infers a recipient 3′ hydroxyl for the
ligatable fraction. The barcode-bearing arm of the first complementary
PCR copy shows the published 5′→3′ read direction from the RC-Ai end.
After trimming the inline sample barcode, the analysis aligns the
genomic part of each read. Internal 5′ starts mark candidate lesions,
and untreated controls estimate background. The checked article and
study-title searches yielded no matching public accession. The exact
fragment terminus, instrument primer and acquired length remain open.
[Published Library Construction and Analysis of Sequencing Data](https://pmc.ncbi.nlm.nih.gov/articles/PMC4645595/)

Figure 4B and D plot reads over their positions in the two alignment summaries.
The plotted read spans vary. The instrument primer and acquired length remain open.
[Published Figure 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC4645595/figure/F4/)

## Source-item dispositions (2026-12-20)

- `native_ligation_occupancy`: no LAF-Seq source reports per-molecule
  ligation occupancy. The published Results and Figure 3 give an aggregate
  efficiency (over 90% of fished-out fragments ligated to RC-Ai and P1). The
  contacts on the page are representative inferred states 🟡, and the
  occupancy stays an open question rather than an unread source.
- `ion_acquisition`: OneTouch 2 templating, enrichment, sequencing-primer
  annealing and PGM loading are standard Ion Torrent vendor chemistry. Under
  the user decision of 2026-12-20 no exact historical kit revision is needed.
  The page draws them as inferred from the reviewed OT2 200 guide
  (MAN0007220) and PGM Sequencing 200 Kit v2 guide (MAN0007273). The paper
  names OneTouch 2, the Ion 318 chip and the read direction from the RC-Ai
  end 🟢. The Ion sequencing primer sequence is not disclosed by the vendor,
  and the paper does not report a read length; both remain open questions.
