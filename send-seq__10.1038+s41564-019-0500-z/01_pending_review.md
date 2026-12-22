# SEnd-seq

## Sequencing readout

The selected example is the archived total-RNA library from wild-type
laboratory K-12 MG1655, log-phase replicate 2 (GSM3307950). The paired
reads provide two observations of the sequencing insert. The published
analysis merges those reads, recovers the linked 5′ and 3′ transcript
ends, and infers the intervening RNA interval by mapping those ends to the
reference. An inferred full transcript can extend beyond the sequence
bases directly read. The separate standard RNA-seq comparison uses a
different acquisition.

The defining Methods report two 150-base reads for SEnd-seq, compared
with two 75-base reads for standard RNA-seq. The exact sample record
identifies the SEnd-seq total-RNA library as paired NextSeq 500, and run
SRR7609042 stores two fixed 151-base reads. The readout leaves the exact physical register and index acquisition open.
[Published article](https://doi.org/10.1038/s41564-019-0500-z),
[GEO sample GSM3307950](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3307950)

## Source scope

This archived readout was checked against the author-hosted version of
record and the exact GEO sample. A source-qualified molecular route and
native verifier are still pending. No raw reads were inspected in this
capped pass.

## Route rebuilt from the Methods (2026-12-21)

The Methods ("SEnd-seq pipeline") and Supplementary Table 5 were read in the
author-hosted version of record and its supplement, and the module
`tools/send_seq.py` now models the total-RNA route as one connected workflow.

- 3′ adaptors 1 to 3 are RNA oligos with a 5′ phosphate and a 3′ ddC; each is
  N4 or N6 followed by a barcode and the shared RT-primer tail
  CCUGCUAUCAACUG. Which adaptor this sample used is not reported; adaptor-1 is drawn.
- The biotinylated RT primer GGGCAGT/iBiodT/GATAGCAGG pairs with that tail and
  leaves its 5′ GG unpaired.
- Reverse transcription (Eubacterium rectale maturase), alkaline hydrolysis,
  5′ phosphorylation, circularization with TS2126 RNA ligase I, shearing and
  streptavidin capture are drawn from the Methods. A fragment spanning the
  former circle junction carries the transcript 5′ end beside the RT primer and the
  transcript 3′ end on the other side of the adaptor copy.
- INFERRED: the Methods name only the NEBNext second strand kit (E6114), the
  NEBNext Ultra II kit (E7645) and Q5 master mix. The priming of second strand
  synthesis on single-stranded DNA, the adaptor and the PCR primers are not
  printed. Standard NEBNext hairpin, USER and index-primer chemistry is drawn as
  inferred (user rule of 2026-12-20). Index sequences are not reported.
- Read layout: 2 x 150 (stored 151/151 for SRR7609042); no raw reads were sampled.
- Not modelled: optional rRNA removal use for this sample, the 5′ adaptor used only
  for processed-RNA enrichment, and the primary-RNA variant (17 cycles).

No published discrepancy was identified.
