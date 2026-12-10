# Poly(A)-seq — Yu2020 — capped source-qualified notes

Yu et al. (2020), Poly(A)-seq: A method for direct sequencing and analysis of the transcriptomic poly(A)-tails. DOI10.1371/journal.pone.0234696.

🟢 The published main Methods77–99/Results126–130,299 were read. S1/S2 workbook headers/initial rows were inspected to establish their actual scope: they contain own-study/comparison mapping statistics, respectively. These administrative identity checks count toward the three-original cap; the remaining tables/figures and historical vendor originals remain unread. Mandatory whole-bundle primer scraper completed. Spike-template hits are not automatically sequencing-library primers.

This entry denotes **Yu2020 Poly(A)-seq**, not the Derti2012 PolyA-seq namesake. It retains native poly(A) tails in RNA-derived fragments and combines direct3′adapter ligation with a different second-handle component. It is also distinct from PAT-seq's Klenow end-extension and biotin-DNA/RT-primer capture.

🟢 Initial NextSeq route: Trizol/RQ1DNase RNA →separate spectrophotometric purity/quantity and agarose integrity assays →partial RNaseT1 digestion37°C3min →5.1µg fragmentedRNA input →oligo-dT bead capture **after** fragmentation →GnomeGen sRNA-seq3′adapter ligation →adapter-primedRT →ScriptSeqv2 Terminal-Tagging DNA synthesis →cDNA purification →18cyclePCR →250–350bp or300–500bp product purification →quantitation/storage →NextSeq500 single-end300nt. Exact per-sample size-window assignments and historical kit sequences/conditions are unassembled.

🟢 Later HiSeqXTen/NovaSeq route is a separate source preparation:5µg HeLaRNA →RNaseT1 →oligo-dT capture →**then** independently prepared40A/120AspikeRNA addition →GnomeGenK02420-L3′adapter ligation →RT →SMARTer StrandedRNA-seq634837 second-strand component →source finishing interface →HiSeqXTenPE150 orNovaSeq6000PE250. The graph does not transfer ScriptSeqv2,18PCRcycles or initial size-window choices into that later route. The same method's later platform experiments are not extra protocol entries.

🟢 Main spike preparation separately describes DNA-template PCR →bead purification →BsrDI removal of downstream sequence →4%agarose/Qiagen recovery →T7 transcription →12%ureaPAGE. This upstream preparation remains unassembled, with the recovered RNA controls introduced explicitly as independent physical inputs after poly(A) capture. The source uses30pg/9pg additions in two repeats; the model leaves actual sample choice unresolved. Printed39/40nt upstream-template descriptions and actual transcript boundaries are not silently forced into a complete spike sequence.

🟢 RNaseT1 generates new phosphate-ended fragments while native3′OH ends remain candidates for ligation; no PNK/end-healing step is inserted before3′adapter ligation. Capture can bias toward longer tails, as the source itself discusses, so no perfect tail-independent recovery is claimed. Kit terminal-tagging/second-strand interfaces are kept opaque rather than treated as an established modern SMART/tagmentation operation.

🟡 A poly(T)-containing first DNA strand acts as sequencing template for poly(A) calls. This does not chemically convert the original RNA or DNA T into A. pA-finder, poly(G) trimming and sequence-quality filters occur after acquisition. Exact library oligos, primer landings, identifiers, kit revisions and full reactions remain unassembled; no index/UMI is inferred from generic kit names. Private incomplete graphs only; no public promotion or accepted absence.

Deferred source scope:

- Historical GnomeGen sRNA-seq/K02420-L and SMARTer Stranded RNA-Seq 634837 originals remain unreviewed.
- The exact ScriptSeq reagent lot, study PCR primer stocks and sample size-window assignments remain unassigned.
- PublishedS3/S4tables and sourceFigure1/S3plusremainingfigures remain unreviewed; spike-template endpoints and exactchemistry unresolved.


## Native-end ligation and first cDNA, 2026-12-03

The published Methods, Results and Fig. 1A distinguish the original RNA
3′ hydroxyl from the 3′ phosphate left at an RNase T1 cleavage. The local
diagram shows these as separate molecular classes after fragmentation and
retains the distinction through poly(A) capture. Only the native-end class
is drawn with a sealed GnomeGen adapter junction. Adapter activation, strand
composition and exact sequence remain unassigned.

The RT input has a regional primer-contact view on the ligated GnomeGen
adapter. The primer’s 3′ end faces the retained RNA. The paired columns
are symbolic, with native bases and footprint length unresolved. The first
cDNA retains that primer followed by a copied poly(T) interval and upstream
cDNA. The length and exact bases of a
particular molecule are unassigned. The NextSeq ScriptSeq and later
SMARTer routes remain separate. The [related patent](https://patents.google.com/patent/CN105734053A/en)
describes a GnomeGen K02420s and ScriptSeq combination, but the paper does
not supply that exact stock assignment for the original NextSeq route.

The NextSeq PCR input is shown as one terminal-tagged first DNA strand.
Fig. 1 and sections 3.C–E of the [Epicentre ScriptSeq v2 manual, EPILIT329
Rev. C (8/2014)](https://targetepigenomics.org/docs/library_construction_protocol_perlab/Bartolomei_RNAseq_ScriptSeq.pdf)
show purification of the terminal-tagged first strand before second-strand
synthesis in PCR. Yu et al. describe a GnomeGen adapter-complementary RT primer
and 18 PCR cycles for this workflow. The manual supports the topology of the
terminal-tagged precursor. The study PCR primers and their occupied contacts
remain unresolved.

## Private workflow and read acquisition

The private schematic shows the original NextSeq preparation and separate
acquisition views for the later library set sequenced on HiSeq X Ten and again
on NovaSeq. A ten-base window represents the end of one poly(A) tract and its
copied poly(T) counterpart without choosing a full tail length. Figure 6M
also measures a ten-base terminal window and its adjacent adapter readout in
the spike-in experiments. Those readout bases leave the full ordered adapter
and its modification chemistry unresolved.

The acquisition model records NextSeq Read 1 at 300 bases, HiSeq X Ten
paired-end at 150 bases per read, and NovaSeq paired-end at 250 bases per
read. The exact index acquisition and contact geometry remain open.


## SMARTer handoff for HiSeq and NovaSeq

🟢 The published HeLa spike-in Methods assign second-strand DNA synthesis to
SMARTer Stranded RNA-Seq kit 634837 after first-strand RT from the
GnomeGen-adapter-complementary primer. The
[Clontech user manual, document 050714](https://abcdocz.com/doc/303172/smarter%C2%AE-stranded-rna-seq-kit-user-manual)
covers the named kit. Figure 2 and sections V.A–C put the kit’s own
SMART Stranded N6 primer and template-switching oligo in first-strand
synthesis, followed by purification and indexed library PCR. Appendix A
retains these first-strand components for already fragmented RNA.

The model stops at the study-reported second-strand operation. The manual
establishes the kit’s standard substrate, while the study supplies an
adapter-primed cDNA and leaves the use of particular kit components at
that handoff open. The study also leaves the HiSeq/NovaSeq PCR orders,
cleanup and indexing implementation open in the reviewed Methods.

Figure 6M prints `TGGAATTCTCGGGTGCCAAGGAACTCCAGT` immediately downstream
of the final ten poly(A) bases in the HiSeq X Ten and NovaSeq spike-in
reference. The private page shows those 30 adapter bases in the printed
read orientation. The full ordered oligo and its terminal chemistry remain
open, as does applicability to the original NextSeq preparation.

## Capture contact and the NextSeq RNA digestion

The named Invitrogen 61005 stock in the HeLa spike-in Methods carries
oligo(dT)25 on magnetic beads. The workflow pairs a ten-base window
of that tract to the RNA poly(A) tail after RNase T1. The NextSeq
Methods identify oligo(dT) magnetic beads without a stock number,
so that lane shows just a representative contact and leaves the
full bead oligo length open. No particular elution conditions or
fraction purities are assigned.

The NextSeq route in Fig. 1A shows RNA digestion after reverse
transcription. The ScriptSeq v2 guide places its RNA-degradation
treatment before terminal tagging. The private schematic now
follows the cDNA and digestion products into tagging, leaving
the exact reagent used in the study unassigned.
[Published article](https://pmc.ncbi.nlm.nih.gov/articles/PMC7297374/)
· [Invitrogen 61005 protocol](https://www.thermofisher.com/us/en/home/references/protocols/nucleic-acid-purification-and-analysis/mrna-protocols/dynabeads-oligo-dt-25-61002.html)

### Terminal-tagging contact in the NextSeq route

The ScriptSeq v2 reference places a 3′-blocked oligo opposite the
retained first-strand cDNA's free 3′ end. The oligo's unpaired 5′ tag
acts as the extension template. The private model shows a regional
contact while retaining the study's GnomeGen-adapter-derived primer
end on the same cDNA. Native tag bases and PCR contacts remain open.
[Epicentre ScriptSeq v2, Figure 1](https://targetepigenomics.org/docs/library_construction_protocol_perlab/Bartolomei_RNAseq_ScriptSeq.pdf#page=3)

Published Materials and Methods specifies two checks on the purified input RNA,
SmartSpec Plus absorbance at 260 and 280 nm and a 1.5% agarose gel. It also
reports that the size-selected NextSeq library was quantified before freezing.
The private graph treats each measurement as an analytical branch and keeps
the retained preparation on the production route. The library quantitation
method and aliquot volume remain unresolved.

GEO GSM2522818 identifies HeLa_PolyA_seq_1 as a NextSeq 500 library and links SRX2614223. RunInfo lists its single-end run SRR5314571 with a mean of 301 bases per spot, alongside the 300-nt acquisition described in the Methods. Neither value establishes the exact run cycle mask or the library’s assigned size window. No reads were sampled.

[GEO GSM2522818](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2522818) · [NCBI RunInfo SRX2614223](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRX2614223)

The preparation graph records the assay result independently of the material used for each measurement. The published S3 workbook reports read counts by sample after sequencing and provides no preparation geometry.

The published analysis and the HeLa GEO sample record distinguish two uses of the same NextSeq read. The poly(A) call supplies a tail-length estimate and the upstream sequence supplies genomic alignment after trimming. The layout and sample assignment come from metadata only. [HeLa sample metadata](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2522818)

### Checkpoint 3820 source follow-up

The author-deposited GSE84287 series identifies separate HCT116 and HeLa 40-nt-spike samples, GSM4056967 and GSM4056968. Their runs SRR10058827 and SRR10058828 are HiSeq X Ten paired-end with 300 mean deposited bases per spot, consistent with the paper’s reported 150-nt paired acquisition. The series records retrieved here list NextSeq 500 and HiSeq X Ten, so the NovaSeq branch retains its published acquisition and separate archive coverage. [Study GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE84287) [Official RunInfo](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=GSE84287)

## Granted patent comparison

The granted CN105734053B PDF identifies GnomeGen K02420s and ScriptSeq
SSV21124 in the related terminal-tagged preparation. The article leaves
the exact NextSeq stock suffix open and identifies K02420-L for the later
platform route. The comparison leaves the individual oligo orders and
terminal modifications unresolved.
[Granted patent PDF, paragraphs 0047–0050](https://patentimages.storage.googleapis.com/ad/b3/24/5ec7dfb77143f3/CN105734053B.pdf#page=6)

The NextSeq route now carries a representative amplified cDNA duplex
through study-reported size selection, quantitation and storage. The
paired poly(T)/poly(A) window derives from the preceding copied tail.
The unknown primer-derived ends and fragment length remain symbolic.
The later HiSeq and NovaSeq SMARTer routes do not inherit this
ScriptSeq-derived intermediate.

### SMARTer vendor original and the study adaptation

The printed Clontech SMARTer Stranded RNA-Seq manual revision 050714 covers
kit 634837. Figure 2 and sections V.A–C describe modified random priming,
template switching during first-strand synthesis, and downstream PCR.
Yu et al. start the kit-associated step with their own GnomeGen
adapter-primed first strand and expressly describe second-strand
synthesis. Exact kit reaction applicability, enzyme and contacts on that
study precursor remain open.
[Clontech manual, revision 050714](https://doczz.net/doc/6546668/smarter%C2%AE-stranded-rna-seq-kit-user-manual)

Table S4-A names HeLa_1 and HeLa_2 within both the HiSeq X Ten and
NovaSeq 6000 result groups. The workbook establishes the sample labels
for each group. The Results identify the NovaSeq material as the same set of
libraries previously sequenced on HiSeq X Ten. The withdrawal amount and lane
assignment remain open. [Published Table S4](https://pmc-oa-opendata.s3.amazonaws.com/PMC7297374.1/pone.0234696.s004.xlsx)


## Selected readout evidence

The Results for the later paired acquisitions describe tail counts on end 1 and report the HiSeq X Ten and NovaSeq reads from the shared library set. The native Read 2 analytical role remains unassigned. The NextSeq workflow stays independent of that paired preparation. [Published Results and Fig. 6](https://doi.org/10.1371/journal.pone.0234696)

The ENA descriptor for the selected NextSeq library SRR5314571
(GSM2522818_r1) specifies a 301-base spot with one forward application
read starting at coordinate 1. This is the deposited span for the
matched HeLa sample. The paper describes 300-nt acquisition. The
descriptor does not resolve the instrument cycle mask or the applied
gel window. The separate HiSeq HeLa spike-in library SRR10058828
(GSM4056968_r1) has a 300-base spot with application reads starting at
1 and 151. This supports two deposited 150-base reads for that library.
No reads were sampled.
[NextSeq descriptor](https://www.ebi.ac.uk/ena/browser/api/xml/SRR5314571) ·
[HiSeq X Ten descriptor](https://www.ebi.ac.uk/ena/browser/api/xml/SRR10058828)

## What the initial NextSeq read measures

The read proceeds from the 3′ UTR toward the tail. The copied transcript
supplies the alignment anchor. The sequencer reads poly(T) on the first
cDNA strand and calls poly(A). The published Methods report a 300-base
read. The selected HeLa archive descriptor reports one deposited
301-base read.

The published Methods describe an RT primer complementary to the 3′
adapter. The HeLa_PolyA_seq_1 GEO record describes an RT primer with a
5′ adapter and randomized hexamer. The diagram follows the published
route. The primer order for the deposited sample remains unresolved.

The general library Methods give 250–350 and 300–500 bp purification
windows. Figure 4A and Table 3 describe the first HeLa comparison,
with 250–350 and 350–450 as its separate fractions. Supplementary
Table S1 lists Large and Small for HeLa_B1_R1 and HeLa_B1_R2.
GEO names the NextSeq deposits by sample and replicate without a
Large or Small assignment. The main diagram carries the polymer
through the source-reported size selection and leaves the individual
deposit's fraction open. No reads were sampled.

[Published Figure 1A, Figure 4A and Table 3](https://doi.org/10.1371/journal.pone.0234696) · [GEO sample GSM2522818](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2522818) · [ENA run SRR5314571](https://www.ebi.ac.uk/ena/browser/view/SRR5314571)
