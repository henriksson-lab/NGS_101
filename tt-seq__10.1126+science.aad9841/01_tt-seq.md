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
NuGEN kit. The reaction graph carries this as its own digestion step between DTT release
and the kit's reverse transcription; no separate cleanup is printed before the kit.

🟡 The supplement does not print the NuGEN adapter oligos. The public page therefore marks its
standard Illumina-compatible final construct and primer landing sites as inferred. The six-base
single-index and paired-end run structure itself is directly reported.

## 4. Read layout

- Read 1: 50 bases of strand-specific cDNA.
- Index 1: six barcode bases.
- Read 2: 50 bases from the opposite cDNA end.
- No Index 2 read is reported for the defining experiment.

## 5. Open evidence boundary

The exact discontinued Ovation Human Blood RNA-seq adapter and index-primer sequences
remain unresolved because its relevant original kit guide was unavailable in this audit.
The inferred Illumina geometry is not an assertion about those historical kit oligos;
in particular its single dA junction base is a TruSeq-style placeholder needed for the
standard TruSeq Read 2 / Index 1 landing, not an A-tailing step printed by any inspected
source. The strand read by Read 1 and which index read (i7) carries the six-base barcode
are likewise not stated in the supplement's processing section.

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
data, instead of leaving those values only in prose. The inferred NuGEN-compatible
adapter shell is still explicitly inferred; the supplied documents do not establish
its exact historical kit sequences. This is a bounded check, not an accepted absence audit.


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
unresolved. The final Illumina-compatible panel represents inferred run geometry.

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
open. Two DTT elutions release the labelled RNA by reducing the
biotin–RNA disulfide linkage. The eluates proceed to MinElute cleanup, and the
fate of the beads and any material still bound to them remains open.
[Dölken et al., Biotinylation and purification of 4sU-labeled RNA](https://doi.org/10.1261/rna.1136108)

🟡 The NuGEN kit-family patent Example 4 quantifies the amplified library before flow-cell application, so the schematic shows a conditional separate QC allocation. The published TT-seq supplement names HiSeq 1500. Historical quantification method and aliquot volume remain unresolved.

### Checkpoint 3920 source follow-up

The two selected K562 TT-seq replicates, GSM1967863 and GSM1967864, each have three paired HiSeq 1500 runs. SRR2981115–SRR2981118 average 50 deposited bases per spot and SRR5243202–SRR5243203 average 100. The nominal 50/6/50 run mask follows the published supplement. The archive fields leave the exact per-arm lengths and any processing difference open. [Official NCBI RunInfo](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=GSE75792)

The Encore Whole Blood reference fills in the ligated adaptor regions before
degrading the marked second strand. The TT-seq model shows this as a separate
inferred molecular step. The historical Ovation fill-in enzyme, copied bases
and exact ligation contacts remain open.
[NuGEN patent application, Example 4](https://patents.google.com/patent/US20150299767A1/en)

After the kit-family depletion steps, the eligible PCR class retains
the previously modeled adaptor-bearing cDNA. That material continues
through quantification and acquisition. The full Illumina layout is
an independent reference, with native primer contacts and the precise
copied sequence still unassigned.

The extraction shows a 21-base internal RNA window from the unlabelled
ERCC-00145 spike-in. The provider ERCC92 FASTA record DQ875386 and the
reverse primer for Spike 5 in Michel's Table 6 agree on this interval.
The displayed control is a physically added RNA population. Its ends
and recovery remain unassigned.
[ERCC92 FASTA mirror](https://github.com/DeplanckeLab/SmartSeq2/blob/master/ERCC92.fa) · [Michel thesis](https://edoc.ub.uni-muenchen.de/19932/13/Michel_Margaux.pdf)
