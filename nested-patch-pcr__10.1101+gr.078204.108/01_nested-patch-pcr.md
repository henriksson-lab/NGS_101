# Nested Patch PCR — downstream human DNA library

Varley and Mitra, *Nested Patch PCR enables highly multiplexed mutation discovery in candidate genes*, [Genome Research 18, 1844–1850 (2008)](https://doi.org/10.1101/gr.078204.108).

## Universal PCR and pooling

The [published paper, Figures 1–2 and Methods](https://ptacts.uspto.gov/ptacts/public-informations/petitions/1555961/download-documents?artifactId=_qVKfiOpsgcriuEGeviKJ_xihauTCts5ODHyC3Nr_StrtlB8HhOX7bo) identifies the exonuclease-selected amplicons as templates for final universal PCR. Each sample remains separate through this PCR. The 3′ portion of each amplification primer matches a ligated universal handle. Its 5′ tail supplies a six-base sample barcode and the outer 454 A or B sequence. Consequently the barcode appears at the start of sequencing from either side. The two samples’ amplified products are cleaned and quantified separately, then pooled with equal DNA quantities for 454 FLX sequencing.

## Source scope

This handoff is documented from the issue-version paper reproduced as a USPTO exhibit. The original supplementary oligo table and historical 454 loading protocol remain open for the exact reaction strands, barcode values, and library loading geometry. The authors’ 2009 detailed procedure is a later source and remains unreviewed. No reads were sampled.

## Selection before universal PCR

Figure 1 and the published “Nested Patch PCR” Methods describe dU-bearing
initial amplicons, primer removal with UDG, endonuclease VIII and
exonuclease I, then apyrase treatment before adding the patch splints,
universal oligos and Ampligase. The private workflows now follow both
samples through these stages. The selected strand view shows the two
universal-handle junctions and the distal 3′ C3 spacer on Universal 2.
Exonuclease I and III treat the resulting mixture before column recovery
and universal PCR. The actual locus-specific sequences, paired intervals
and native ligated products still require Supplemental Material 1. No
reads were sampled.

Figure 1C (p. 1845) shows two patch oligos spanning separate nicks on
one selected target strand. The inferred local view marks the target–
Universal 1 and target–Universal 2 ligations, with the latter’s reported
5′ phosphate and 3′ C3 spacer. The paired windows capture the strand
arrangement without assigning the sequence, footprint length or locus
register. The exact oligo table remains a source blocker.
[Varley and Mitra, Figures 1–2 and Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC2577855/)
