# CAP-seq — CXXC affinity purification sequencing

## Review of the delegated MAP and Solexa preparation

The defining paper’s Methods (JATS lines 218, 224–226) delegates input
preparation and Solexa library construction to Skene et al. (reference 57).
The publisher’s [Skene supplemental experimental procedures](https://ars.els-cdn.com/content/image/1-s2.0-S1097276510001103-mmc1.pdf)
were reviewed in “Methyl-Specific DNA Chromatography” and “Library Preparation
and Illumina Solexa Sequencing” (extracted lines 149–174).

- 🟢 Skene’s MAP input preparation specifies sonication, phosphorylation and
  end repair, then dATP-dependent 3′ tailing and ligation of Illumina paired-end
  adapters. The CAP paper explicitly uses this preparation before CXXC enrichment.
- 🟢 The delegated Solexa workflow specifies PCR of adapter-ligated DNA followed
  by gel selection. The CAP paper independently specifies single-end acquisition.
- 🟡 The schematic depicts one dA on each 3′ end, with opposite-strand
  polarity retained and the insert symbolic. The cited Skene study’s
  fragment and gel-selection sizes and 37-base run are kept as predecessor
  settings. The CAP study’s versions of those values remain open.
- The Illumina paired-end stock is named without a kit identifier or strand
  sequences. Exact ligation junctions, PCR oligos and the sequencing primer
  remain open. The cited supplement refers to the standard Illumina sequencing
  protocol without identifying a revision. The historical vendor procedure
  still needs to be identified before any sampling of public reads.

## Name boundary

This page covers **CXXC Affinity Purification plus sequencing**, the named DNA method introduced by Illingworth and colleagues. It is not the similarly named capped-RNA “Cap-seq”/CIP–TAP workflow; that is a distinct protocol and should receive its own page if added.

## Sources read

- 🟢 Illingworth *et al.*, “Orphan CpG islands identify numerous conserved promoters in the mammalian genome,” *PLOS Genetics* (2010), DOI `10.1371/journal.pgen.1001134`, PMCID `PMC2944787` (defining paper and methods).
- 🟢 Earlier MAP/CAP preparation methods cited by the defining paper were used only to interpret the named chromatography steps; no unprinted oligo was imported from them.

## Molecular interpretation

- 🟢 CAP enriches genomic fragments containing clusters of **unmethylated CpGs** by binding them to recombinant CXXC immobilized on nickel-charged Sepharose.
- 🟢 The sequencing adapters are ligated to input DNA **before** affinity purification. This matters: selection acts on an already sequenceable library rather than on naked DNA followed by a separate library build.
- 🟢 Binding occurs in column buffer containing 0.1 M NaCl. Human libraries are washed at 600 mM NaCl; the optimized mouse workflow uses 560 mM because mouse CpG islands are, on average, less CpG-dense. Bound material is eluted at 1 M NaCl.
- 🟢 Recombinant CXXC (expressed as in reference 7) was pretreated with DNaseI to remove bacterial DNA and bound to nickel-charged Sepharose at 50 mg/ml bead volume (Methods line 218).
- 🟢 Input DNA preparation and post-capture library construction follow the
  cited MAP and Solexa preparations summarized above. Eluted fractions were
  pooled, concentrated and precipitated as for MAP. CAP was performed once per
  sample, with at least two technical replicates per DNA sample.
- 🟢 The enriched libraries were sequenced single-end on the Solexa platform
  at the Wellcome Trust Sanger Institute. Reads were mapped with MAQ and retained
  at mapping score ≥30, a computational filter.

## Final readout

A mapped read marks an adapter-ligated genomic fragment retained because its clustered unmethylated CpGs bound CXXC under the chosen salt conditions. CAP-seq reports affinity enrichment, not a base-by-base conversion call.

## Bounded follow-up

Skene’s supplemental “Library Preparation and Illumina Solexa Sequencing”
places QIAquick PCR purification between amplification and gel extraction.
The CAP graph now shows that workup, with the column-recovered material
entering the gel. The defining methods delegate this portion of library
construction to Skene.

The PCR output is shown as a selected duplex amplicon with symbolic
bases. Column purification and gel selection carry that product forward.
The conditional legacy PE primer contacts remain separate from the
unassigned primer contacts on the recovered CAP template.

The defining JATS supporting-information inventory (lines 254–334) lists CpG
island datasets, result figures and Table S1. The Table S1 worksheet identifies
sample and lane metadata and analysis parameters. Skene’s supplement identifies
the adapter stock and primer roles but leaves its historical Illumina procedure
revision open. The bundle scraper also surfaced primers from the earlier
Illingworth et al. 2008 reagent and assay methods, including expression cloning
and locus-specific PCR, which do not specify CAP-seq sequencing-library oligos.
GSE21442 is the defining paper’s public deposit (JATS line 252). The unresolved
vendor procedure blocks sampling the reads in this pass.

The ligation reference shows the published legacy Illumina PE DNA adapter before sealing, with the marked 3′ dT and phosphorylated donor. The separate sealed dA/dT reference preserves both strand orders and the divergent fork. The cited MAP method establishes the PE adapter family, but the CAP study does not assign the exact stocks or native junctions. [Illumina Adapter Sequences, v22, PE DNA](https://support-docs.illumina.com/SHARE/AdapterSequences/1000000002694_22_ilmn-adapter-sequences.pdf)

The CAP-seq schematic now shows the cited MAP workup between
dA-tailing and ligation. The recovered duplex enters the ligation
with an inferred 3′ dT adapter end from Illumina’s legacy
PE DNA ordering sheet. The sheet supports this kit-family feature.
The CAP study’s exact adapter stock and sealed junction remain open.
[Skene supplement, Methyl-Specific DNA Chromatography](https://ars.els-cdn.com/content/image/1-s2.0-S1097276510001103-mmc1.pdf)
[Illumina legacy PE DNA oligo sheet](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsPairedEndDNA.htm)

### Recovery from the CXXC elution pool

The defining Methods delegates concentration and precipitation of the
pooled CAP eluate to the cited MAP method. The MAP supplement places an
Amicon Ultra 30 kDa concentration step before ethanol precipitation.
The model follows the DNA-containing concentrate through precipitation
and into PCR. The exact CAP recovery and carryover remain open.
[Defining Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC2944787/)
[Skene et al., supplemental MAP methods](https://ars.els-cdn.com/content/image/1-s2.0-S1097276510001103-mmc1.pdf)

Skene’s Solexa preparation specifies a single Finnzymes Phusion 2× premix.
The period F-531/F-532 product sheet identifies polymerase, nucleotides and
reaction buffer as components of that stock. The graph carries all three
components into PCR from one supply. The study’s exact premix formulation
and historical sequencing procedure revision remain open.
[Finnzymes Phusion master mix product sheet](https://web.as.uky.edu/biology/faculty/mirabito/BIO%20510%202009/pdf%20files/neb%20F-531.pdf)

## Human blood run metadata

GEO GSM535953 identifies the human blood CXXC preparation, explicitly
using the 600 mM NaCl condition. Its experiment SRX019589 contains five
single-end Genome Analyzer runs. The SRA mean lengths are 72, 36, 36,
37 and 54 bases in SRR040502 through SRR040506, respectively. The 37-base
Skene predecessor setting therefore supplies historical context for the
sequencing step. The CAP-seq schematic leaves a single common length
unassigned.

The GEO extraction description lists MiniElute and an approximately
250 bp band. The cited Skene supplement specifies QIAquick and fragments
over 200 bp. The model uses the defining article's adapter-before-capture
order, labels the Skene post-PCR column as a reference, and uses the
blood sample's approximately 250 bp gel band. The two records place
their columns at different stages. Whether both were used, the exact
band width, the CAP adapter stock and primer occupancy remain open.
No reads were sampled.
[GEO sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM535953)
[NCBI run metadata](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRX019589)

The study-cited Skene Supplemental Experimental Procedures specify
amplification with adapter-complementary primers. The private PCR output
now shows one conditional daughter duplex made by copying both legacy PE
reference arms in sequence. The adapter-derived bases come from the
manufacturer's obsolete PE ordering table, and the genomic interval
is a placeholder. The exact CAP adapter lot, occupied primer sites and
native run geometry remain open.

[Skene supplement, Library Preparation and Illumina Solexa Sequencing](https://ars.els-cdn.com/content/image/1-s2.0-S1097276510001103-mmc1.pdf) · [Illumina legacy PE orders](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsPairedEndDNA.htm)

The private graph keeps a required source item for native library
geometry. The computed legacy PE reference supplies a visible product
in the PCR step. The native stock, occupied primer sites and run
settings must still be verified before publication.

🟢 The cited Solexa procedure captures the gel-recovered library on the flow cell for cluster generation. The private CAP schematic includes this transfer while leaving CAP-specific cluster geometry and acquisition details open.

## Source follow-up

The defining CAP-seq Methods delegate library construction to Skene et al. The latter’s “Library Preparation and Illumina Solexa Sequencing” section puts gel extraction after PCR cleanup and before flow-cell capture. DNA now leaves the selected gel as a recovered fraction. Spent gel and unrecovered material have a separate fate. The native CAP stock, polymer geometry and extraction details remain open.

## QIAquick handoff before Solexa library gel extraction

Skene et al., Supplemental Experimental Procedures, “Library Preparation
and Illumina Solexa Sequencing,” uses QIAquick PCR purification columns before
gel extraction. The [QIAGEN July 2002 handbook](https://kirschner.med.harvard.edu/files/protocols/QIAGEN_QIAquickSpin_EN.pdf#page=18)
covers that kit’s binding, wash and elution routes. The conditional kit
view follows the selected PCR duplex through the column into the gel
input. The study lot, exact eluent and recovery remain unassigned.

### Reference read contact and deposited lengths

The legacy PE Read 1 primer pairs over its full length on the selected
vendor-reference amplicon and points into the enriched genomic insert.
For the human blood sample GSM535953, the official SRA experiment XML
reports one fixed length within each deposit. SRR040502 through SRR040506
contain reads of 72, 36, 36, 37 and 54 bases, respectively, with zero
reported length variation within each run. The deposited lengths are
separate from the original instrument cycle settings and loaded primer
identity. No reads were sampled.
[SRA experiment](https://www.ncbi.nlm.nih.gov/sra/SRX019589)

## Molecular state follow-up

The library PCR now carries the 10–12-cycle condition explicitly from
the cited Skene supplement, “Library Preparation and Illumina Solexa
Sequencing.” This is a cited-method reference. The CAP study-specific
cycle setting, occupied adapter and run geometry remain open.

The flow-cell preparation now proceeds to a separate Genome Analyzer acquisition step for the selected blood library. The instrument and single-end layout come from the matched experiment. The common run length and loaded oligo remain open. [SRX019589 RunInfo](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRX019589)

The recovered CAP DNA carries a paired genomic interior with
unassigned bases. The opposing adapter ends remain unresolved.
The legacy Illumina PE primer views are conditional comparisons
pending the exact study stock and native junctions.

## Period Illumina PE stock reference

Illumina’s June 2008 guide (1005063 Rev. A, pp. 5, 12–13 and 16)
identifies PE Adapter Oligo Mix 1001782 and PCR Primers PE 1.0 and PE 2.0
(1001783 and 1001784), and specifies the single 3′ dT overhang. Its December
2008 sequence circular gives the two adapter orders and the two PCR primer
orders in the Paired End DNA section. These support the existing legacy PE
reference views. Skene names the Illumina paired-end adapters but gives no
stock identifier, so the exact study strand and loaded sequencing primer
assignments remain open. No reads were sampled in this check.

[2008 preparation guide](https://doczz.net/doc/7675532/preparing-samples-for-paired-end-sequencing) · [December 2008 oligo circular](https://www.seqanswers.com/filedata/fetch?id=303239#page=2)


The paper specifies hg18 (NCBI36) for human reads and mm9 (NCBIm37)
for mouse reads. The GSM535953 record identifies human blood and gives
a mouse assembly in its alignment field. The model uses the human
sample identity and leaves the assembly used in that processing
record unresolved. [GEO sample record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM535953)


### Bounded public read screen

After checking the defining Methods and the cited Skene library
procedure, we screened the first 10,000 spots in SRR040502 and
SRR040506 with `fastq-dump -X 10000 --stdout`. Both runs are
single-end deposits for SRX019589, human blood GSM535953. The sampled
reads were 72 and 54 bases, respectively. The GEO alignment field
specifies the MAQ score filter and gives no trimming step.

The exact legacy PE donor body with one upstream A,
`AGATCGGAAGAGCGGTTCAGCAGGAATGCCGAG`, appeared in 1,277 sampled
SRR040506 reads at several offsets. No exact matches appeared in the
sampled SRR040502 reads. This supports a sequenced interval from the
54-base run. The complete ordered adapter, the identity of the
upstream A, native covalent junctions and occupied primer sites remain
open. [Run records](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRR040502%2CSRR040506)

A follow-up on the same saved read subset found 1,254 exact SRR040506
motif matches with at least two downstream bases. Of these, 1,145
continue with AC. The flanking bases extend an observed read interval.
The native adapter order and physical provenance of either flank
remain open. [SRR040506](https://www.ncbi.nlm.nih.gov/sra/SRR040506)


The PCR inputs display the legacy PE Primer 1.0 and Primer 2.0 orders as **inferred reference candidates**. The cited Skene library method nominates the stock family, and the vendor table supplies those orders. The observed donor-body motif in one blood run supports a sequenced interval but does not establish either PCR reagent or its occupied site.

## Default view of the selected blood library

The first page shows one genomic Read 1 from enriched human blood and the
36–72-base span across the five deposited runs. The main workflow follows
adapter attachment, CXXC capture and recovery, then PCR and gel selection.
The ligation-ready view places the inferred legacy paired-end fork next
to the retained dA-tailed genomic substrate and checks the marked dT/dA
contact. Skene's cited MAP preparation assigns the PE adapter family, and
the donor interval already observed in SRR040506 supports that regional
inference. The observed read does not identify a native phosphodiester
junction or primer site. The readout shows the computed Read 1 direction on
the conditional amplicon. The source DNA end-preparation, capture-matrix
preparation and archive lengths have separate disclosures. The archived run lengths
do not establish the acquisition mask or lane-to-run crosswalk.
[Defining article](https://pmc.ncbi.nlm.nih.gov/articles/PMC2944787/)
[Selected blood experiment](https://www.ncbi.nlm.nih.gov/sra/SRX019589)

## Standard PE chemistry and publication review (2026-12-20)

The remaining graph hold (`native_library_geometry`) asked for the exact
historical adapter stock, occupied PCR sites and run settings. Skene et al.
2010 Supplemental Experimental Procedures (lines 149–174, re-read) name
"Ilumina Paired end adaptors", PCR "with primers complementary to the adaptor
sequences" and "the standard Illumina protocol" on the Genome Analyzer. These
are standard vendor components. Under the 2026-12-20 project rule the model
now draws them from the standard Illumina paired-end oligos (`lib/illumina.py`),
marked 🟡 inferred with the Illumina PE kit named:

- 🟡 Every adapter-bearing state from ligation to the gel-selected library now
  carries the full inferred PE fork on both ends (PE adapter 1 arm with its
  3′ dT, PE adapter 2 donor after the insert dA).
- 🟡 PE PCR Primer 1.0 and 2.0 remain the closed primer views; the sequencing
  plan now declares the PE Read 1 sequencing primer on the reference amplicon.
- 🟢 The bounded SRR040506 observation (A + PE adapter 2 donor body in 1,277 of
  10,000 spots) is consistent with Read 1 running through short inserts into the
  opposite adapter; it is corroborating, not a junction assignment.
- The lane-to-run mapping in Table S1 is a deposit detail; each archived run's
  fixed length is shown separately. The hg18 versus NCBIm37 processing-field
  conflict stays declared as a `SourceDiscrepancy` on the page.

The page now renders the workflow before the sequencing readout and carries the
graph-completion marker.
