# snmC-seq2 — native source notes

## Active source scope

Inspected in the capped2026-10-18 migration: Published PMC6147798 Results87–95 and Methods141–153; original MOESM1 SupplementaryMethods RP-H oligos861–892, indexed-primer mix/Table2 reference1055–1063, recovery/priming/pooling/Adaptase/PCR/cleanup1093–1260 and Table2 primer/code rows6639–6846; MOESM2 Description of Additional Supplementary Files, software description only.

## Native declarations

Source-printed AD002_H and dual-index pair1 retained as representatives. Table2 prints10bp codes; native subregions derived by finding those codes in the printed primers, including the P7 reverse-complement code at22–32 rather than assuming a canonical24-base prefix. Actual original/copy mixtures and ss Adaptase precursor replace final-duplex shortcuts. Independent genomic/lambda populations,5′C3/H9, eight-way pooling, ExoI/rSAP chemical fates, three final0.8×SPRI recoveries and physical U before copying are explicit.

🟢 The published RP-H order is `/5SpC3/TTCCCTACACGACGCTCTTCCGATCTCGATGT` followed by nine H1 mix specifications, with the first written `(H1:33340033)`. Main Results defines H as A/C/T. The native expected copy retains the5′C3 until PCR makes new primer-defined product strands. Original DNA templates and copies are distinct molecules; original/copy duplex occupancy before denaturation is unassigned.

🟢 Representative Table2 P5 code is `ACGATCAGAC`; P7 code is `CATTGCCTAT`, both explicitly10bp. The P7 primer contains its reverse complement after22upstream bases, not after a guessed canonical24-base arm. This fixes a repository endpoint-assembly assumption; it is not a publication discrepancy. The PCR output declaration uses exact source-primer ends while leaving the Adaptase-dependent span outside the installed P7 footprint unassigned. Complete input-site chemistry remains unresolved.

🟢 Eight separately RP-indexed reactions are combined before0.8×SPRI/Adaptase. The displayed AD002/index-pair1 lineage is representative within a physical mixture, not an experimentally purified single-nucleus library. Later indexed source plates are consolidated during three final0.8×SPRI cleanups. Acquisition cycles are not derived from source10bp oligo codes.

Deferred: Native Adaptase-added extent, target-site geometry and vendor original; experiment-specific barcode/dual-index assignments and acquired cycle recipe; Remaining detailed source-supplement content, source software and predecessor isolation material; no absence gate accepted. This capped pass does not establish complete source review or publication-wide absence.

The PCR output and all subsequent cleanup drawings explicitly retain possible co-carried original DNA and blocked native template lineages, with integrity/abundance/partition unassigned. The expected amplified library is a separate molecule population in that same state. Cleanup fractions therefore do not silently assert physical elimination of originals or native precursor templates.

The source order is random extension → ExoI/rSAP treatment → eight-way pooling → pooled SPRI recovery → denaturation/Adaptase. The summary follows that order; original-template rows occur once in the copied-mixture state.


## Regional indexing PCR check, 2026-12-03

The published Results and Figure 1 describe simultaneous tailing and 3′ adapter
ligation. The cited [snmC-seq predecessor supplement](https://papers.cnl.salk.edu/PDFs/Single-cell%20methylomes%20identify%20neuronal%20subtypes%20and%20regulatory%20elements%20in%20mammalian%20cortex%202017-4505.pdf)
also places the Adaptase adapter at the copied strand’s 3′ end and uses the same
Swift module catalog number. The Adaptase product now shows the variable
synthetic tail and the ligated stub as separate unresolved intervals.

If the initial P7-driven extension reaches the RP-H end, the complement it makes
provides an 18-base site for the printed P5 primer. The indexing PCR shows that
regional inference within the same 15-cycle program. The original 33096 kit
specification and exact native P7 landing remain open. No predecessor primer
bases, fixed tail length or read-trimming parameter is transferred to snmC-seq2.

The first pooled SPRI workup retains the priming products on the beads, washes them three times, and elutes them in EB. The physically transferred supernatant enters a clean plate for denaturation and Adaptase. The selected indexed priming product remains visible throughout the workup. [Luo et al., Supplementary Methods, Steps 6–10](https://pmc.ncbi.nlm.nih.gov/articles/PMC6147798/).

## Column pools and sequencing input

Published Supplementary Methods steps 22–26 combine eight second-SPRI
eluates from each column. Each of the 12 column pools is then purified,
measured independently, normalized, and combined for sequencing. The graph
preserves the other seven eluates as members of the selected column and
distinguishes the other measured column pools at the final transfer.
Peer index assignments and recoveries remain open.
[Published Supplementary Information](https://doi.org/10.1038/s41467-018-06355-2)

### Retained NovaSeq input and native Adaptase junction

The open molecular route now follows the representative product through
all three SPRI cleanups, column pooling, and normalization for NovaSeq.
The printed Table 2 primers establish both outer ends of that
representative molecule. The exact nucleus and per-run index assignment
remain open. The final pool shows the selected lineage among independently
prepared libraries.
[Published Supplementary Methods, Steps 17–26 and Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC6147798/)

The Results describe tailing and 3′ adapter ligation in the same
Adaptase step. The method description reports a variable tail made
from two nucleotides. It averages eight bases and appears at the start
of Read 2. Its sequence and exact length remain open for the
representative product. Neither the installed P7 primer sequence
nor the alternative oligos in the cited Swift patent assign the
native stub order or the first P7 binding footprint.
[Published Results and Figure 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC6147798/)
· [Swift patent, US9896709B2](https://patents.google.com/patent/US9896709B2/en)

The scNOMe protocol’s original reference list identifies Swift
**PRT-018 Adaptase Protocol Rev. 2** for the same module family.
The snmC-seq2 paper gives catalogue number 33096 and leaves its own
manual revision unspecified. The Swift host currently fails to resolve
and Wayback and Arquivo searches did not locate the PDF.
Download request #218 tracks this historical guide.
[scNOMe reference 4](https://s3.amazonaws.com/protocols-files/public/83706ed0a7fe5af737522c77e2f080255c67f37d78b6aa199683a94917302a09/b2drbbnkx.pdf)
· [Original Swift PDF locator](https://swiftbiosci.com/wp-content/uploads/2019/11/PRT-018-Adaptase-Protocol-Rev-2.pdf)

## Adaptase stub drawn as an inferred TruSeq Read 2 site, 2026-12-20

🟡 The Adaptase adapter stub is now drawn as `{{= snmc_seq2.ADAPTASE_STUB }}`,
marked inferred. Two published facts support it. The Results place the
two-nucleotide synthetic tail at the beginning of reverse reads, so the
standard Illumina Read 2 primer must end where the tail begins. The 3′ end of the
printed Table 2 P7 primer also matches the first 27 bases of the TruSeq Read 2
primer. The indexing PCR therefore uses exact geometry for both printed primers.
Swift does not print the stub. Its exact 5′ end chemistry and any bases beyond
the Read 2 site stay open until the historical guide is recovered (request #218).
The tail stays a variable placeholder because its sequence and length vary.
[Published Results and Supplementary Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC6147798/)
