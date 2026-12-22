# TT-seq

## 1. Protocol boundary

TT-seq is the Schwalb et al. workflow: a five-minute 4-thiouridine pulse, spike-in addition,
RNA fragmentation **before** labelled-RNA purification, DNase treatment and a strand-specific
commercial library preparation. The ordering of fragmentation and selection distinguishes it
from the unfragmented 4sU-seq control in the same experiment.

## 2. Sources read

🟢 Schwalb et al., *TT-seq maps the human transient transcriptome*, *Science* (2016),
DOI `10.1126/science.aad9841`.
The original publisher PDF was read from the author-hosted copy listed in `ref/MANIFEST.md`.

🟢 The defining paper's supplementary methods (`aad9841-Schwalb-SM.pdf`), retrieved from
the supplementary-material mirror listed in `ref/MANIFEST.md`. The RNA-seq methods state:
500 µM 4sU for 5 min; centrifugation to collect the cells; spike-in addition during TRIzol extraction; BioRuptor fragmentation at
240 ng/µl for one 30 s ON / 30 s OFF cycle; labelled-RNA purification; 2 U Turbo DNase; NuGEN
Ovation Human Blood RNA-seq kit; HiSeq 1500. The processing section reports paired-end 50-base
reads and an additional six-base barcode read.

🟢 Dölken et al., *High-resolution gene expression profiling for simultaneous kinetic
parameter analysis of RNA synthesis and decay*, *RNA* (2008), DOI
`10.1261/rna.1136108`, the labelled-RNA purification method cited as reference 26 in
the TT-seq supplement. Its original publisher PDF (Methods, p. 12) was read from the
university-hosted copy listed in `ref/MANIFEST.md`.

## 3. Molecular state changes

🟢 Newly synthesized RNA incorporates 4sU during the pulse. The six synthetic spike-ins include
three made with a 1:10 4sUTP:UTP ratio and three made with UTP only.

🟢 Purified RNA is split. The TT-seq arm is fragmented before the labelled fraction is purified;
therefore a fragment is selected only when it contains a pulse-labelled nucleotide. This removes
the positional bias produced when an entire nascent transcript is captured through one labelled
region.

🟢 The supplement delegates labelled-RNA purification to its reference 26. That method
names EZ-Link Biotin-HPDP for 4sU thiol labelling, removes excess biotin reagent,
captures labelled RNA on µMACS streptavidin columns, washes, then releases it with DTT.
The model follows this inherited capture chemistry without assigning its 2008 reagent
volumes to the 2016 experiment.

🟢 Captured RNA is DNase-treated (2 units Turbo DNase) and passed to the strand-specific
NuGEN kit. The Science supplement does not detail the handoff. Coauthor Michel’s
2016 dissertation supplies this step in its K562 and Jurkat TT-seq method.
After inactivating DNase, the method pellets the inactivation reagent and
passes the clarified RNA to library preparation. It concentrates the RNA only
when the input volume exceeds the kit requirement. The volume adjustment
for the selected library is unassigned.
[Michel dissertation, pp. 38–39, §2.2.3.6](https://edoc.ub.uni-muenchen.de/19932/13/Michel_Margaux.pdf#page=38)

🟡 The kit-family model carries the retained cDNA and both adapter regions into the
sequencing view. Their exact sequences and primer contacts remain open. The
paired-end reads and separate six-base barcode read are directly reported.

## 4. Read layout

- Read 1: 50 bases of strand-specific cDNA.
- Sample barcode: a separate six-base read, with physical index register open.
- Read 2: 50 bases from the opposite cDNA end.

## 5. Open evidence boundary

The exact discontinued Ovation Human Blood RNA-seq adapter and PCR primer orders
remain open. The historical instructions for the 0337-32 and 0338-32 kit
variants did not surface through the publisher, manufacturer and distributor
routes checked here. The original paper gives the library-kit family and the
read lengths. The strand read by Read 1 and the physical register carrying
the six-base barcode remain open.

The 2026-10-17 capped pass (round 21) re-read supplement Materials and Methods lines
21–49 and the original article p.1 lines 88–103, and checked Dölken 2008 Methods for
Biotin-HPDP, chloroform/isoamyl-alcohol removal, µMACS capture and DTT release; the
scraper's supplement hits (lines 202–460) are reporter-cloning primers, not library oligos.

## Supplied originals checked, 2026-10-22

The uploaded TT-seq article PDF was checked against its printed title and own DOI;
its first-page TT-seq description confirms fragmentation before labelled-RNA isolation.
It also contains the preceding article's tail, which is not TT-seq evidence. The
supplied supplement is byte-identical (MD5 recorded in MANIFEST.tsv) to the existing
published `aad9841-Schwalb-SM.pdf`; no duplicate original is retained.

Read supplementary Methods RNA-seq, spike-in mix preparation and Sequencing data
processing (printed pp2–3; text lines21–49). Ran the full bundle primer scraper;
its reporter-assay/termination-primer hits do not identify the commercial sequencing
adapters. Existing source-scoped chemistry agrees with this supplied original.
The typed sequencing plan now carries the source50/6/50 run lengths as structured
data. The supplied documents support the run layout and leave the historical
kit sequences open. This was a bounded source check.


## NuGEN PCR substrate follow-up, 2026-12-03

The supplement assigns library preparation to the Ovation Human Blood RNA-seq
kit. [NuGEN’s Encore Whole Blood example](https://patents.google.com/patent/US20150299767A1/en)
(Example 4, paragraphs 0214–0215) describes adaptor ligation, degradation of
the dUTP-bearing second strand and amplification of retained adapter-bearing
cDNA. The [Ovation product listing](https://bmlabosis.com/en/product/ovation%C2%AE-human-blood-rna-seq-library-systems-p2746)
identifies Encore Whole Blood as the former name and describes the retained
strand carrying both adapter regions.

The commercial strand-selection step and its single-stranded PCR substrate
are inferred for TT-seq from those kit-family sources. The specific historical
manual, stock primer sequences, exact termini and first-cycle landing remain
unresolved. The native readout shows the retained cDNA and the reported reads.

The published supplementary RNA-seq Methods add the labelled and
unlabelled ERCC controls during TRIzol extraction. Purified total RNA is
then divided, and only the selected fragmented portion enters the TT-seq
route shown here. The graph preserves the separate unfragmented comparator
portion at that boundary. [Published article and supplement](https://doi.org/10.1126/science.aad9841)

## Conditional Ovation library selection

The distributor identifies Ovation Human Blood 0337/0338 as the former
Encore Whole Blood product family. NuGEN's contemporary patent example
shows synthesis of an analogue-marked second cDNA strand, duplex adaptor
ligation, and cleavage of the marked strand. It also shows an independent
insert-dependent step before PCR, in which probe extension makes the
adjacent adaptor site double-stranded and susceptible to cleavage.
The workflow represents those operations as kit-family inferences.
Cleavage disables the affected adaptor without assigning a physical
cleanup or a recovery fraction. The exact study kit guide and PCR
primer geometry remain open.
[NuGEN patent application, Example 4](https://patents.google.com/patent/US20150299767A1/en)

The historical 0337 and 0338 product descriptions identify the ligated adapters
as the source of the sample barcode in the kit-family comparison. The study's
six-base barcode read does not identify a kit set, the adapter order, or the
library PCR footprint on either end. The Ovation Whole Blood Solution listed
in the Encore Biotin Module guide is a separate product, with part numbers
3100 and 1300. The TT-seq kit's original instructions remain an open source target.
[Historical kit description](https://bmlabosis.com/en/product/ovation%C2%AE-human-blood-rna-seq-library-systems-p2746)

## Separation of the capture fractions

The cited Dölken method denatures and cools the RNA before incubating it with
µMACS streptavidin beads. The magnetic column retains the beads through warm
and room-temperature washes. Dölken collects the first two washes for a
separate unbound-RNA preparation. The TT-seq source identifies its total-RNA
comparator as a separate portion. Its use of the column wash fraction remains
open. The first DTT elution releases labelled RNA by reducing the
biotin–RNA disulfide linkage. The remaining column material goes through
a second elution five minutes later. Both eluates feed MinElute cleanup in the
cited Dölken procedure. Michel’s shared K562 and Jurkat TT-seq method
describes an AMPure XP cleanup of the eluates. The displayed route follows
the published citation.
The source leaves any pooling before cleanup and the fate of material still
on the beads open.
[Dölken et al., Biotinylation and purification of 4sU-labeled RNA](https://doi.org/10.1261/rna.1136108)

Michel’s TT-seq method checks concentration with Qubit dsDNA BR from PCR
cycle 13 onward. Concentrations are measured after each late cycle and PCR
is stopped after the stated doubling criterion is met across the samples.
The schematic keeps the measured aliquot separate from the retained PCR
product that supplies HiSeq 1500. The final cycle number and aliquot
volume for the selected library remain unresolved.
[Michel dissertation, pp. 38–39, §2.2.3.6](https://edoc.ub.uni-muenchen.de/19932/13/Michel_Margaux.pdf#page=38)

### Checkpoint 3920 source follow-up

The original SRA experiment packages for K562 replicates GSM1967863 and GSM1967864 identify two original paired FASTQ submissions, SRR5243202 and SRR5243203. Each has two fixed 50-base stored mates. The filenames carry `AAGCCT` and `GTCGTA`, respectively. The 50/6/50 recipe comes from the paper. The matching size and distinct six-base labels support interpreting these words as the sample barcodes. Their physical adapter registers, orientation and the exact installed adaptor and primer sequences remain open. [Replicate 1 original metadata](https://www.ncbi.nlm.nih.gov/sra/SRR5243202) · [Replicate 2 original metadata](https://www.ncbi.nlm.nih.gov/sra/SRR5243203)

The four earlier entries SRR2981115–SRR2981118 report 50 bases per spot and share the spot count of their respective paired submissions. SRR2981116 explicitly records no bases in its first field and 50 bases in the second. The other three earlier entries leave per-mate statistics open. Their inventory contains no separately named original mate files. This is an archive distinction between entries for the same two experiments.

The separate NuGEN Ovation RRBS Methyl-Seq manual, M01394 v6, also uses those words for barcodes 7 and 8. The RRBS table verifies reuse of the labels and leaves the TT-seq stock and molecular structure open. The historical Human Blood RNA-Seq guide M01345 v5 remains request 210. [NuGEN RRBS manual, Table 11](https://www.syntezza.com/wp-content/uploads/2020/02/M01394_v6_User_Guide__Ovation_RRBS_Methyl-Seq_System_1285.pdf#page=38)

The Encore Whole Blood reference fills in the ligated adaptor regions before
degrading the marked second strand. The TT-seq model shows this as a separate
inferred molecular step. The historical Ovation fill-in enzyme, copied bases
and exact ligation contacts remain open.
[NuGEN patent application, Example 4](https://patents.google.com/patent/US20150299767A1/en)

After the kit-family depletion steps, the eligible PCR class retains
the previously modeled adaptor-bearing cDNA. That material continues
through quantification and acquisition. Native primer contacts and the precise
copied sequence still remain open.

The extraction shows a 21-base internal RNA window from the unlabelled
ERCC-00145 spike-in. The provider ERCC92 FASTA record DQ875386 and the
reverse primer for Spike 5 in Michel's Table 6 agree on this interval.
The displayed control is a physically added RNA population. Its ends
and recovery remain unassigned.
[ERCC92 FASTA mirror](https://github.com/DeplanckeLab/SmartSeq2/blob/master/ERCC92.fa) · [Michel thesis](https://edoc.ub.uni-muenchen.de/19932/13/Michel_Margaux.pdf)


## Original TT-seq library boundaries

The Science supplementary Methods (pp. 2–3) define the K562 route and HiSeq
1500 acquisition. They give 50 bases from each cDNA end and a separate
six-base barcode read. The open readout follows the capture and commercial
library workflow and draws the same eligible cDNA duplex followed through
PCR and loading. It leaves the adapter bases and physical register of
the barcode open.

NuGEN's Example 4 uses the Encore Whole Blood family for strand marking,
adaptor fill-in, probe-dependent adaptor cleavage and enrichment PCR.
The exact sequences elsewhere in the patent belong to its other worked
examples with custom oligos or different kits. They do not assign
the original TT-seq ends.
[NuGEN patent application, Example 4](https://patents.google.com/patent/US20150299767A1/en)

Frühauf's separate Drosophila DTA experiment names kit numbers 0337 and
0338 and gives cDNA shearing before the downstream library chemistry. It
also specifies a Drosophila-specific replacement for SS5 and a HiSeq 2500.
This supports the kit-family step order in the diagram. TT-seq's earlier
RNA shearing before capture is directly stated for the K562 samples.
The cDNA shearing instrument, conditions and depletion-probe set for
those samples remain open.
[Frühauf dissertation, Table 9 and §6.5.3](https://edoc.ub.uni-muenchen.de/19272/1/Fruehauf_Katja.pdf#page=37)

NuGEN’s March 2016 product catalogue and December 2016 manuals index link
the M01345 v5 guide for 0337-32 and 0338-32 under two filenames. The
exact PDF remains unavailable. The study does not report the particular
kit variant or guide revision. Both physical library ends and the
six-base barcode’s position remain open. No public reads were sampled
while the cited kit instructions remain open.
[Archived March product catalogue](https://web.archive.org/web/20160326234046id_/http://www.nugen.com:80/products/ngs/ovation-human-blood-rna-seq-library-systems) · [Archived December manuals index](https://web.archive.org/web/20161207223719id_/http://www.nugen.com:80/support/user-manuals)

## Generic P5/P7 ends (2026-12-20)

Under the 2026-12-20 standard-chemistry rule, the amplified library is drawn with the generic
Illumina flow-cell ends that every Illumina library carries: P5 (`{{= illumina.P5[:25] }}`)
and the P7 complement (`{{= illumina.P7_RC }}`), with the NuGEN Ovation Human Blood kit named. 🟡 The
NuGEN adaptor interiors, the PCR primer orders, the sequencing-primer sites and which insert
end faces P5 remain open; old NuGEN product URLs return 404. Request #210 was withdrawn.

## 2026-12-20 unresolved-primer pass

No new bases. The study cites only the NuGEN Ovation Human Blood RNA-Seq kit (0337/0338); the NuGEN adaptor, InDA-C probe/adaptor-site, PCR-primer and barcode-read sequences are not printed in the supplement, the NuGEN 2016 catalogue page, the RRBS M01394 comparator or patent US20150299767A1 Example 4 as recorded here. The kit guide M01345 v5 remains unretrieved (manual request 210), so no standard-chemistry inference is made for the adaptor interiors beyond the generic P5/P7 ends. Page labels now name the missing disclosure instead of 'unresolved/open'.
