# PA-m6A-seq

[Defining publication](https://doi.org/10.1002/anie.201410647).

The published English issue article and its matching Wiley supporting
PDF are available in the source cache. The supplementary PDF cover prints
the exact Wiley filename. The detailed S6 order refines the condensed
Scheme 1 description.

## Selected HeLa RNA preparation

The recovered full-length poly(A) RNA first incubates with anti-m6A antibody
in solution. UV crosslinking and the initial RNase T1 treatment precede
physical recovery on protein A beads. The retained complexes undergo a
second RNase T1 treatment and washes. Antarctic phosphatase treatment and
buffer exchange precede T4 PNK treatment and ATP addition. The selected RNA
has ligatable 5′ phosphate and 3′ hydroxyl termini following end processing.
Proteinase K digestion and TRIzol extraction recover RNA for library preparation.
[Published Supporting Materials and Methods, p. S6](https://pmc.ncbi.nlm.nih.gov/articles/instance/4396828/bin/NIHMS676610-supplement-1.pdf)

The source T-to-C read signature can identify a crosslinked
4-thiouridine near a candidate m6A region. The physical RNA modification
and the sequencing base call have distinct roles. Figure 1a's separate
normal rabbit IgG control and the 21-mer model's Sanger validation do not
supply sequencing-library material. The specific short primer orders on
p. S8 belong to the 21-mer validation.
[Published Scheme 1 and Figure 1](https://doi.org/10.1002/anie.201410647)

## Sequencing-library preparation

🟡 The associated English manuscript (lines 141–150, Scheme 1) names Illumina TruSeq Small RNA Prep Kit. The [manufacturer’s 2011 Rev. C guide](https://www.bu.edu/iscf/files/2011/05/TruSeq_SmallRNA_SamplePrep_Guide_15004197_C.pdf), part 15004197, pp. 3–4 and 19–28, supports the kit-family order. The graph starts with the recovered PA-m6A-seq RNA, attaches the 3′ adapter at the RNA 3′ hydroxyl, then attaches the 5′ adapter at the RNA 5′ phosphate. The RT primer binds in the 3′ adapter region, and first-strand synthesis copies toward the 5′ adapter. The PCR consumes that single-stranded cDNA. Adapter-derived regions support amplification, and an indexed PCR primer introduces the sample index.

🟡 Rev. C, pp. 29–34, places 6% TBE PAGE after indexed PCR. The kit procedure excises between the outer edges of the 145 bp and 160 bp DNA ladder bands, then elutes selected DNA from crushed gel. These markers delimit amplified, adapter-bearing DNA. The guide's approximately 157-base example starts from an approximately 30-nt RNA insert. The private graph makes gel selection and exclusion explicit at kit-family scope. The actual PA-m6A-seq cut and whether it followed this guide revision remain unverified.

The guide establishes the kit-family reaction order and molecular regions. The study’s exact kit revision, ordered adapter and primer strands, index member, endogenous 4SU sites, final gel selection and sequencing settings remain unassigned in the model. The RNA-derived cDNA retains a variable insert region and the graph does not assign T-to-C read outcomes to particular chemical positions.

The Illumina component sheet supplies a conditional PCR reference.
RP1 pairs with the RA5 copy on a first strand. Extending from RP1
gives the opposite strand, where the RPI1 example pairs with the
copied RA3-derived region and contributes its index. The study's
index and primer contacts on the native precursor remain unassigned.
[Illumina TruSeq Small RNA oligo sheet, v22](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/TruSeq-SmallRNA.htm)

## Published English library confirmation

The published English issue article, pp. 1587–1588 and Scheme 1,
confirms the Illumina TruSeq Small RNA Prep Kit and high-throughput
sequencing of two 4SU-labelled HeLa mRNA biological replicate libraries.
The private graph now also shows the conditional indexed duplex obtained
by composing the two kit-reference primer extensions. The vendor index
illustrates the reference product. The actual study index and sequencing
settings remain open.
[Published English issue article](https://static1.squarespace.com/static/5d7aa76320f74311abd0e171/t/61099107fae991252c54b85e/1628016905260/High-resolution%2BN6-methyladenosine%2B%28m6A%29%2Bmap%2Busing%2Bphoto-crosslinking-assisted%2Bm6A%2Bsequencing.pdf)

The published Wiley listing identifies the supporting file
`anie_201410647_sm_miscellaneous_information.pdf`. The recovered publisher-formatted
copy prints the same filename on its cover.
[Published Wiley supporting-information listing](https://onlinelibrary.wiley.com/doi/abs/10.1002/anie.201410647)
[Associated supplementary PDF](https://pmc.ncbi.nlm.nih.gov/articles/instance/4396828/bin/NIHMS676610-supplement-1.pdf)

## Matched anti-m6A sequencing deposit

The English article identifies GSE54921. Its HeLa anti-m6A sample
[GSM1326565](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1326565)
links SRX469996 and separately identifies the TruSeq Small RNA kit and Illumina
Genome Analyzer. [SRR1168293](https://www.ncbi.nlm.nih.gov/sra/SRR1168293)
has one archived 50-base read per spot (read length standard deviation zero).
This applies to the selected replicate. The GSE series lists multiple
instruments, and its HiSeq classification does not apply to this replicate.
Original cycles, primer landings and gel selection remain open. No reads were sampled.


## Sequencing readout and independent antibody control

The sequenced anti-m6A HeLa preparation retains antibody-protected RNA fragments. The Experimental Section describes adapter trimming and removal of the first and last bases before alignment. The matching archive run SRR1168293 reports a single 50-base stored read. That length is a property of the deposit. The kit-family library diagram uses the vendor workflow as a conditional reference. The parallel normal rabbit IgG validation in Figure 1a is separate from the sequenced material.

The selected kit revision, original gel window and native oligo contacts
remain open. The study supplement specifies the RNA recovery and model
validation, with the production library reported at kit scope.

[Published Wiley article](https://doi.org/10.1002/anie.201410647) · [Matched archive run](https://www.ncbi.nlm.nih.gov/sra/SRR1168293)

## Publication review (2026-12-21)

The SI states that cell culture followed PAR-CLIP. The delegated
Hafner et al. 2010 supplement grows cells with 100 µM 4SU for 14 h
before 365 nm crosslinking; PA-m6A-seq uses 200 µM in HeLa cells and
crosslinks purified mRNA in vitro instead. The model carries the 14 h
labelling time as an inherited inference 🟡.

TruSeq Small RNA is standard Illumina chemistry, so the v22 component
orders and the Rev. C 145–160 bp gel window are drawn as inferred
with the kit named, without an exact study revision. The per-sample
RPI index stays a labelled placeholder. Read 1 is a candidate contact
on the RA5 copy, 50 cycles as in SRR1168293 🟡.
