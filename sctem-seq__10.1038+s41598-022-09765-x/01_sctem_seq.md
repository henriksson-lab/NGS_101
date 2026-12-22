# scTEM-seq

## Selected single-cell routes reviewed 2026-12-19

This schematic follows endogenous genomic DNA and polyadenylated RNA from
one cell. The genomic branch uses the second-generation Alu well A1
example with zero stagger. The matched RNA follows the independently
cited G&T and Smart-seq2 route. The two libraries remain separate through
physical pooling and sequencing.
[Defining article](https://doi.org/10.1038/s41598-022-09765-x)
[Original Supplementary Information](https://www.ebi.ac.uk/biostudies/files/S-EPMC8986802/41598_2022_9765_MOESM1_ESM.docx)

### Genomic Alu library

1. The described G&T separation sends genomic DNA into magnetic-bead
   bisulfite conversion. Hunt elutes it directly into uracil-tolerant
   Alu PCR and leaves the MagBeads in the well. 🟡 The page draws one
   representative converted Alu strand whose primer sites follow from the
   published AluYa5-designed primers (the C-free forward region has the
   converted-strand sense; the C-rich reverse region anneals to that strand).
   Only the reverse primer can initiate on the native converted strand; the
   forward primer anneals to the first-cycle copy. Individual loci can
   mismatch these consensus sites (2026-12-20 unresolved-primer round).
2. Published Tables S1/S2 select i501_F and i701_R for the A1
   example. The forward and reverse reads start with the respective
   internal 8-base indexes `TAGATCGC` and `TCGCCTTA` on the compatible
   product. The common partial adapters face outward before pooling.
3. Recovered Supplementary Figure S2C shows both second-generation
   orientations. Each carries internal 8-base well indexes before a
   pooled PCR adds two separate 8-base outer adapter indexes. In the
   A1 orientation the published E7780-compatible primer families
   extend across the two partial adapters. The protocol selects the
   named NEBNext family and leaves the kit revision and native
   outer index members open.
4. The study purifies the first PCR, measures and normalizes it,
   then pools the wells for the five-cycle indexing PCR. It purifies
   and normalizes indexed pools again before MiSeq. The protocol
   reports paired reads and demultiplexing by outer indexes, followed
   by the internal indexes. Neither the 10-base analysis trims nor the
   physical 8-base index widths establish exact instrument cycle counts.

### Matched RNA library

The cited Macaulay G&T procedure uses a biotin-TEG
`AAGCAGTGGTATCAACGCAGAGTAC`–dT30VN capture primer on streptavidin beads.
It switches templates with `AAGCAGTGGTATCAACGCAGAGTACrGrG+G` and amplifies
with `AAGCAGTGGTATCAACGCAGAGT` (ISPCR). The diagram shows one compatible
on-bead RT and template-switch product. These orders come from the
G&T procedure, with exact study-specific oligo stock and copy registers
unassigned.
[Macaulay et al. G&T-seq](https://doi.org/10.1038/nmeth.3370)

The other directly cited RNA method, Angermueller et al., uses Nextera XT
on the G&T cDNA. The compatible RNA library shows an S5/S7-tagged
fragment, its staggered ends filled during the initial PCR hold, and
reciprocal index-PCR copies with both terminal arms. The study reports
paired NextSeq processing and a separate PhiX spike-in. The selected RNA
index members, their acquisition and exact mate lengths remain open.
The study’s separate reference to Guo et al. needs follow-up for its
procedural applicability. No raw reads were sampled.
[Angermueller et al. original](https://pmc.ncbi.nlm.nih.gov/articles/PMC4770512/)
[Guo et al., additional cited source](https://doi.org/10.1038/nature13544)

## Earlier source passes


**Defining source:** doi:10.1038/s41598-022-09765-x.

## Molecular boundary

🟢 DNA and mRNA from one cell are separated. Bisulfite-converted DNA is amplified with indexed SINE Alu or LINE-1 primer panels while the RNA branch is processed separately.

## Evidence boundary

🟢 The source publishes 28 SINE Alu primer pairs, internal dual indexes and 0–5 N staggers; they are a panel, not one universal oligo.

## Primer evidence

🟢 Supplementary Table S1 in the published article's MOESM2 workbook is an
ordering-level table of the SINE Alu and LINE-1
PCR primer panels. Its first-generation rows include:

| Primer | 5′→3′ sequence as published |
|---|---|
| Sine.Alu_F | CTACACGACGCTCTTCCGATCTAAAAATATAAAAAATTAGTTGGG |
| Sine.Alu_R | CAGACGTGTGCTCTTCCGATCTNNNNNNNNCCCAAACTAAAATACAATAAC |
| LINE.L1_F | CTACACGACGCTCTTCCGATCTTTTTGAGTTAGGTGTGGGATATA |
| LINE.L1_R | TGCTGAACCGCTCTTCCGATCTNNNNNNNNAAAATCAAAAAATTCCCTTTC |

The published article and its supplements define the protocol version shown here. Superseded preprint designs are not used.

🟢 The second-generation indexed SINE Alu rows in that workbook give each
individual eight-base index and 0–5 N stagger; use the row corresponding to a
well rather than substituting the four pilot primers above. The article methods
(PMC8986802, “scTEM-seq library preparation”) say the 5′ partial-adapter arms
are completed with NEBNext dual-index oligos, catalogue E7780S. The matched
RNA branch follows Smart-seq2, so its RT and amplification oligos belong to that
source and the particular implementation.

🟡 The current local model illustrates the published A1 Alu primer pair,
with other panel members and the selected NEBNext index choices remaining open. Its unresolved read-primer placement is thus
partly a model gap; the source does not identify one universal sample-specific
indexed primer. The large MOESM1 DOCX was over the source tool's size cap,
but the primer table itself was retrieved as MOESM2.

## Bounded curation round 3 (2026-10-16)

Inspected: Published PMC8986802 JATS124–135, Library preparation and Sequencing.

Separated35-cycle TE PCR from1.2xAMPure purification/pooling and5-cycle NEBNext indexing PCR. Named uracil-tolerant KAPA polymerase. Removed superseded-preprint primer comparison from public caveat; published primer row remains authoritative.

Deferred: Published SupplementaryTablesS1/S2 full primer-family validation and binding geometry, final0.9xAMPure cleanup, transcriptome predecessor and exact run lengths. This capped pass does not establish a complete source review or publication-wide absence.

## Local chemistry ownership migration — 2026-10-18

The DNA drawing now explicitly uses the second-generation Alu A1 illustration:
Table S2 pairs i501_F with i701_R (its names use the Sine.AluYa5 prefix; Table S1
uses Sine.Alu). The actual published oligos are consumed as separate forward
and reverse inputs, with zero stagger for these members. The two eight-base
internal indexes encode well identity; there is no additional synthetic cell
barcode. They are distinct from the selected NEBNext dual indexes, whose
sequences and positions remain unassigned. The older four pilot oligos remain
a separate first-generation/LINE-1 inventory, not substitutes for A1.

The TE PCR consumes converted genomic DNA, while index PCR consumes the actual
partial-adapter amplicons. Their unavailable geometry now describes those
substrates. Primer-derived candidate ends do not establish genomic binding
coordinates or yield. The source-stated 0.9X AMPure step now follows indexing.
The matched RNA library is a separate Smart-seq2 route delegated to published
Methods refs 9/17; the model adds no shared generic RT/PCR sequence or synthetic
molecular cell label. DNA paired MiSeq acquisition and RNA NextSeq identity
remain explicit with unassigned cycle/primer details.

Re-read two originals: published article Methods lines 124–140 and MOESM2
Tables S1/S2 selected rows. The bundle primer scraper was run and source
pointers checked. Remaining target, kit and predecessor questions are model
and review limits; no missing-information claim was accepted.

## Outer indexing PCR footprints

The terminal portions of the E7780 i5 and i7 common arms in the vendor compatibility reference have computed inward matches on the selected A1 duplex. The vendor document identifies the compatible family sequence. The exact study primer members, outer index assignments, and genomic Alu landing coordinates remain open.

## Matched RNA cDNA and sequencing-library handoff

The defining Results identify Smart-seq2. The Library preparation Methods
cite Guo and Angermueller. The scM&T-seq Online Methods describe Nextera XT
library preparation from single-cell cDNA, so the schematic shows that
separate stage as a reference-based assignment. Guo's published Methods
cover embryo RNA extraction and expression analysis. That reading leaves
the contribution of the Guo citation to the matched scTEM RNA preparation
open. Exact local cDNA oligos, kit revision and first-cycle PCR contacts
are still unresolved.

The NextSeq section specifies PhiX in the loading preparation, and the
analysis section specifies paired-end processing. The graph adds PhiX only
after the matched RNA library has been prepared.
[scTEM-seq](https://pmc.ncbi.nlm.nih.gov/articles/PMC8986802/) ·
[scM&T-seq](https://pmc.ncbi.nlm.nih.gov/articles/PMC4770512/) ·
[Guo et al.](https://doi.org/10.1038/nature13544)

The published scTEM-seq Library preparation section delegates the matched
RNA library to earlier methods. Angermueller et al. identify Nextera XT
in the scM&T-seq Online Methods (PMC4770512 JATS line 88).
Illumina 15031942 v07, *Tagment Genomic DNA*, separates adapter tagging
from neutralization before library amplification. The graph shows these
steps and the subsequent index PCR and cleanup as a conditional reference
for matched cDNA. The study’s ordered indexes, tag occupancy, and cleanup
formulation remain unresolved.

In the conditional Nextera XT reference, a symbolic tagged cDNA strand interval now carries into the stopped material used for index PCR. The actual tags, complementary strand architecture and occupied contacts remain unresolved.

## Primary and internal index readout

The published Methods, “Library preparation” and “Data processing and
analysis (scTEM-seq),” specify NEBNext dual-index oligos and initial
demultiplexing by the primary Illumina indexes. Cutadapt then demultiplexes
the DNA pool using the two internal well indexes. The outer members,
acquisition cycles and occupied primer sites remain unassigned. The
matched RNA library has a separate paired-end NextSeq readout.
