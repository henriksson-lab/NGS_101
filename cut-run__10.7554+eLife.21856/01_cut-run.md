# CUT&RUN

## Source and selected implementation

[Skene and Henikoff, eLife (2017)](https://doi.org/10.7554/eLife.21856), published v3 Methods and Appendices 2–3, define several implementations. The schematic selects the soluble yeast branch with an optional spike-in and pellet QC. Mammalian, whole-reaction total-DNA and high-salt variants are separate source branches.

🟢 The yeast branch binds antibodies and pA–MNase to bead-bound nuclei, activates cleavage, stops digestion with chelators, releases fragments and separates the supernatant. Extracted supernatant DNA enters library preparation. Appendix 2 explicitly offers pellet extraction for gel analysis; the pellet is not obligatorily discarded. Failure of high-molecular-weight DNA to amplify is not physical removal.

🟢 Methods line 376 names KAPA library preparation, no size-selection, eight or more PCR cycles and 25-cycle paired-end HiSeq 2500 acquisition. The total-DNA variant uses negative half-volume AMPure selection: retain supernatant, remove bead-bound large DNA. Its 14-cycle PCR preferentially amplifies shorter fragments.

🟢 Re-read 2026-10-17 in the eLife v3 PDF twin, Methods "CUT&RUN for yeast" (lines 781–794) and Appendix 2 (lines 1427–1470): digestion is started with 3 µL 100 mM CaCl2 (2 mM final) at 0 °C in ice-water and stopped with an equal volume of 2XSTOP — 200 mM NaCl, 20 mM EDTA, 4 mM EGTA, 50 µg/ml RNase A, 40 µg/ml glycogen — optionally containing 5–50 pg/ml mononucleosome-sized spike-in DNA from crosslinked MNase-treated *Drosophila* chromatin. Excised fragments are released at 37 °C for 20 min, the beads are centrifuged 5 min at 13,000 rpm at 4 °C and the supernatant is taken off on a magnet stand. Supernatant DNA is deproteinized with 0.1% SDS and Proteinase K at 70 °C for 10 min, extracted with phenol–chloroform–isoamyl alcohol in a phase-lock tube, re-extracted with one volume of chloroform, precipitated with glycogen and 2–2.5 volumes of ethanol and dissolved in 25 µL 0.1× TE8. The optional pellet route takes the beads up in 1XSTOP without RNase or glycogen and ends with a 10 min spin to pellet insoluble bead material. These conditions are now carried by the declaration's reagent labels rather than by prose alone.

🟢 The library paragraph (lines 839–846) was re-verified: libraries follow Kasinathan 2014 / Henikoff 2011 but without size-selection, use the KAPA DNA polymerase library preparation kit protocol with eight or more cycles, and are sequenced 25 cycles paired-end on HiSeq 2500. For total-DNA samples, half a volume of AMPure XP depletes large fragments (supernatant retained, beads discarded) and PCR is raised to 14 cycles **with adapter concentrations increased accordingly** — that adapter-concentration clause is now shown in the amplification-preference notice on the page.

## Library evidence and model boundary

🟢 Kasinathan 2014 Supplementary Fig. 1c shows end repair, A-addition, Illumina TruSeq adapters, PCR and paired-end sequencing. The recovered Henikoff 2011 Supporting Information uses PE-930-1001, separate end repair and A-tailing, post-ligation and post-PCR AMPure recovery, and Illumina Primer 1.0 and Primer 2.0 with Phusion. CUT&RUN follows the KAPA preparation with combined end repair and A-tailing and omits size selection for the soluble fraction. The selected 2017 adapter, index and primer orders remain open. [Henikoff et al. 2011 Supporting Information, p. 1 steps 1–6](https://www.ebi.ac.uk/biostudies/files/S-EPMC3215028/1110731108_pnas.201110731SI.pdf)

## Inferred shared sequencing boundaries

The cited Kasinathan source specifies TruSeq, and the cited Henikoff
source names Illumina PE-930-1001. The October 2015 Illumina oligo
reference (1000000002694 v00, pp. 16–17 and 30–31) gives matching
outer termini for these preparations. The full PE PCR Primer 1.0 and
TruSeq Universal Adapter share the P5/Read 1 interval. At the opposite
end, the reverse complement of the PE PCR Primer 2.0 begins at the
same P7 complement found at the end of the TruSeq indexed adapter
strand. In the top 5′→3′ orientation, the shared amplicon ends are
`AATGATACGGCGACCACCGAGATCTACAC` and `ATCTCGTATGCCGTCTTCTGCTTG`.
These bases describe a common reference structure for the two cited
families. The study-selected adapter orders, index region and exact
origin of each complete outer arm remain open. [Illumina Adapter Sequences, v00](https://dnatech.ucdavis.edu/sites/g/files/dgvnsk15531/files/inline-files/illumina-adapter-sequences_1000000002694-00.pdf)

The published KAPA workflow and historical technical sheets support
combined end repair and 3′ dA tailing followed by ligation to 3′ dT
adapters. The two cited Illumina families share the same 12-base duplex
stem immediately next to dT. The ligated product shows one inferred
dT-to-5′ phosphate seal at each side while leaving the two opposite
backbones open. The period kit instructions support cleanup after
ligation and amplification. The study omits size selection for the
soluble branch and does not specify whether full-length adapter
strands or PCR primers supplied the terminal arms. The paper's legacy
KAPA URL now leads to an unrelated product. The historical data sheet
is a product-family reference. [December 2015 technical sheet](https://digitalassets.avantorsciences.com/adaptivemedia/rendition/id_070b5510524af241f00747a33af5b5d8fad650fe/vid_070b5510524af241f00747a33af5b5d8fad650fe/prid_original/clid_SAPDAM) · [June 2016 technical sheet](https://rochesequencingstore.com/wp-content/uploads/2017/10/KAPA-Hyper-Prep-Kit-1.pdf)

The 33-base Read 1 footprint can be placed at the insert boundary.
The legacy PE and multiplexing Read 2 primers share a 13-base 3′
suffix, which defines the complementary interval on the opposite
arm. That suffix also occurs in the Read 1 primer. It cannot locate
the native Read 2 primer independently. The Methods report paired
25-base reads on HiSeq 2500. The ordered Read 2 primer, index member
or acquisition and exact ordered PCR primers remain unassigned.

## Deposited protocol differences

🟢 All seven original GEO GSE84474 RTF bodies were independently read twice. The file named `Cut-and-Run_total_DNA_protocol` instructs collecting the supernatant before extraction and negative AMPure selection, whereas article Appendix 2's total-DNA branch extracts the total reaction. This unresolved label/body difference is displayed on the schematic; no typographical error is assumed. The displayed workflow uses the article's soluble yeast branch.

The extract RTF adds its Drosophila spike after separation; Appendix 2 offers a spike in STOP. These are distinct implementations, not one combined spike-in schedule. PEG and spike-in RTFs include negative AMPure selection. The human size-selection RTF explicitly extracts the whole reaction before retaining unbound DNA below approximately 700 bp. Native ChIP is a separate comparator method.

## Source checklist and remaining work

The located two-reader checklist is maintained in `catalogue/source_reviews/cut-run__10.7554+eLife.21856.json`. Current originals include eLife v3, its appendices, Kasinathan’s original supplement, Henikoff’s original article and Supporting Information, GEO metadata and all seven deposited RTFs. The period KAPA manual was found separately from the article’s migrated URL. GEO’s cross-link extraction filename, analysis-repository files and comparative dataset scope remain explicit linked obligations. No missing-information claim is accepted from these incomplete source checks.

No public sequencing reads were examined during this source review.

## Soluble DNA workup

Appendix 2 separates the SDS/Proteinase K incubation from two successive
organic extractions and the final precipitation. The soluble yeast
workflow now carries the first aqueous transfer from the phase-lock tube
into the chloroform re-extraction. The schematic tracks the glycogen-assisted
precipitation, the 100% ethanol wash and air-drying and dissolution in 25 µL
0.1× TE8. The precipitation supernatant and wash liquid leave separately. The
optional pellet QC branch begins in its own 1× STOP formulation. Selected
adapter orders, occupied ends and PCR contacts remain open.
[Article Appendix 2](https://elifesciences.org/articles/21856#app2)

## Washes before MNase activation

The selected soluble yeast route follows the published Appendix 2
sequence. On the mouse-primary route, an HNT-Pi wash follows each
antibody binding. Two HNT-Pi washes follow Protein A–MNase binding,
then the retained nuclei are washed and resuspended in digestion buffer
before calcium activation. The schematic tracks each removed wash
fraction. The separate K562 centrifugation route remains outside
this workflow.

Appendix 2 divides the digestion-buffer suspension into eight time-point aliquots before calcium activation. The selected soluble-DNA route follows one aliquot through digestion and recovery. The other seven aliquots represent independent time points. [Published Appendix 2](https://elifesciences.org/articles/21856#app2).

## ConA equilibration and nuclei capture

The yeast Methods and Appendix 2 distinguish bead equilibration from the later binding of nuclei. The diagram now carries the equilibrated ConA beads into the magnetic nuclei capture and shows the decanted supernatant. The selected Appendix 2 buffer uses calcium and manganese for lectin activity. The Methods also report an equilibration buffer with magnesium, and both sources say magnesium can be omitted. Later calcium activation of tethered MNase remains a separate operation. [Published yeast Methods and Appendix 2](https://elifesciences.org/articles/21856#app2)

🟢 The deposited human CTCF sample [GSM2247138](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2247138) (SRX1963097) corroborates paired 25 bp HiSeq 2500 acquisition independently of the yeast extraction shown in the schematic. Its hg19 and fly-spike alignment settings are computational. The separate human size-selection RTF places its AMPure separation before library construction.

The period KAPA Hyper Prep guide shows a post-amplification bead cleanup before sequencing. The soluble CUT&RUN branch now carries the aqueous eluate into sequencing as a conditional kit workup. The study excludes size selection and leaves the exact cleanup settings open. [Published CUT&RUN Methods](https://elifesciences.org/articles/21856) · [KAPA Hyper Prep KR0961 v5.16, section 5](https://rochesequencingstore.com/wp-content/uploads/2017/10/KAPA-Hyper-Prep-Kit-1.pdf#page=12)
