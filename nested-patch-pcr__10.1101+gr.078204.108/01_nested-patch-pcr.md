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

## Supplemental reference for the final PCR

The inventors’ published patent US20120289414A1 reports the matching
colon tumor and adjacent normal tissue experiment, including 94 targeted
exons and 55,068 reads. Table C lists separate 454-tailed tumor primers
(SEQ IDs 381–382). The private preview draws those orders as a
reference. The forward priming arm is the terminal 21 bases of the
listed Universal 1. The reverse priming arm is complementary to the
listed Universal 2.

The article’s “Sequencing data analysis” section assigns the first six
bases to the sample barcode for both samples. The patent’s printed
normal primers (SEQ IDs 379–380) put each priming arm directly after the
454 tail. The model leaves the normal orders and exact study assignment
open pending the article’s Supplemental Material 1. The Cold Spring
Harbor follow-up protocol’s full text was inaccessible in this pass.
[Published patent, Table C](https://patents.google.com/patent/US20120289414A1/en)
[Defining article](https://pmc.ncbi.nlm.nih.gov/articles/PMC2577855/)

## Initial multiplex PCR boundary

The defining Methods identify separate forward and reverse locus-primer
pools, AmpliTaq Stoffel Fragment, nucleotides and buffer. Both sample
routes carry their own dU-bearing products into primer removal. The
original supplement is still needed for the individual orders and
occupied target contacts.
[Published article, Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC2577855/)

### Checkpoint 3980 source follow-up

The issue-version Methods place NanoDrop quantification after separate QIAquick cleanups and before pooling equal DNA masses. The model now carries the two analytical measurements independently to the pooling step. Original Supplemental Material 1 and the historical 454 loading protocol remain open. [Published article](https://pmc.ncbi.nlm.nih.gov/articles/PMC2577855/)

The published patent’s Example 2 identifies the same human paired-sample
experiment and Table C gives the two universal ligation handles as SEQ IDs
377–378. The selected ligation products show those handle sequences as an
inference for the matched experiment. The publication's original
oligonucleotide supplement and exact occupied patch contacts remain open.
[Published patent, Example 2 and Table C](https://patents.google.com/patent/US20120289414A1/en)
