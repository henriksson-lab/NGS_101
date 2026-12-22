# DAP-seq

[O'Malley et al., defining Cell article](https://doi.org/10.1016/j.cell.2016.04.038), *Cistrome and Epicistrome Features Shape the Regulatory DNA Landscape* (2016).

Native DAP-seq prepares an adapter-ligated genomic library from young
Arabidopsis leaves. In a separate preparation, Halo-tagged transcription
factors are expressed in wheat germ extract and immobilized on beads.
The captured genomic fragments are washed, released and amplified with
indexed primers. The retained fragment sequence identifies the native
DNA bound by the transcription factor.

The native preparation preserves the genomic DNA through the binding
step. The separate ampDAP comparison copies the genomic library before
binding, while ChIP-seq uses an independent preparation. The 2017 DAP-seq
protocol prints an extended B strand and an index primer with a
different 3′ end from the corrected 2016 orders. The native diagram
follows the 2016 article and its correction.
[Later detailed protocol](https://escholarship.org/content/qt3k8311t2/qt3k8311t2.pdf#page=8)

## Recovered preparation and candidate library geometry

The original supplement identifies the end-repair kit, dA tailing,
both truncated adaptor orders and the Universal PCR primer. The
published correction supplies the Adaptor B 5′ phosphate and the
index primer’s synthesis orientation. The computed 12-base adaptor
stem leaves a 3′ dT at the ligating end. The diagram shows an inferred
two-ended product where both overhangs pair and both nicks seal.

The index primer contacts the 20-base Adaptor B strand. On the other
strand, the Universal primer contacts the added dA and 12 bases from B.
The first indexed copy creates the full reciprocal Universal primer
site. The resulting duplex retains the captured DNA and a six-base
sample index. Exact End-It revision, native ligation occupancy and
sample index acquisition remain open.
[Original supplement](https://www.ebi.ac.uk/biostudies/files/S-EPMC4907330/NIHMS790647-supplement-mmc1.pdf) ·
[Published correction](https://doi.org/10.1016/j.cell.2016.08.063)

The paper reports single-end 100-base acquisition on HiSeq 2500.
The matching native Col-0 MYB98 experiment SRX1412467 (GSM1925487)
contains SRR2926557 with one fixed 100-base stored read.
[Typeset article](https://www.ebi.ac.uk/biostudies/files/S-EPMC4907330/NIHMS790647-supplement-mmc5.pdf) ·
[Selected run](https://www.ncbi.nlm.nih.gov/sra/SRR2926557)

## Publication review (2026-12-21)

The last publication hold covered the End-It revision, ligation
occupancy and index assignment. End-It is a standard T4 DNA
polymerase/PNK end-repair kit; its blunt, 5′-phosphorylated product
does not depend on the revision, so no historical manual is needed.
Occupancy remains a scoped inference from the corrected orders 🟡,
and the per-sample six-base index stays a labelled placeholder. The
two supplement errors corrected on p. 1598 (missing Adaptor B 5′
phosphate; index primer printed as its reverse complement) are shown
on the schematic page and declared in the discrepancy register.
