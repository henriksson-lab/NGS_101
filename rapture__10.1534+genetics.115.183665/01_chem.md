# Rapture: bounded source-qualified preparation

Ali et al. (2016), **RAD Capture (Rapture): Flexible and Efficient Sequence-Based Genotyping**. [Published primary article](https://pmc.ncbi.nlm.nih.gov/articles/PMC4788223/), DOI10.1534/genetics.115.183665 (online29December2015, issueFebruary2016).

🟢 Published new-RAD Methods270–278, sequencing280–281 and Fig1 caption151–152 were read through the primary browser original. Unlike the traditional comparator, the selected route physically isolates biotin-adapter-tagged fragments before an **unmodified** historical NEBNext library preparation. Capture of chosen RAD loci is a subsequent operation; an organism or bait-panel substitution is not another method.

🟢 Source50ng gDNA: SbfI-HF2.4U/12ul,37°C1h,80°C20min; add2ul50nM indexed biotinylated RAD adapter, then2ul ligation mix and20°C1h/65°C15min. Eight-base well indexes are fixed sample labels. Pool only5ul from each96-well reaction; preserve reserved remainder. AMPure1×,210ul lowTE; Bioruptor9×30son/90soff, fragment-analyzer check and conditional additional shearing.

🟢 SbfI-cut genomic DNA has a 3′ TGCA end, and the File S1 adapter ends in the matching 3′ TGCA (see below). Figure 1B shows that the well barcode stays on the DNA recovered after SbfI release from the beads; File S1 places the release cut in the adapter's own SbfI site, upstream of the barcode. [NEB R3642 cut diagram](https://www.neb.com/en/products/r3642-sbfi-hf) · [Published Figure 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC4788223/)

🟢 M280-streptavidin30ul/equal-volume2×binding buffer captures tagged fragments. Wash twice1×buffer, twice56°Cbuffer and twiceNEBuffer4. SbfI-HF2ul/40ulbuffer37°C1h releases DNA: **recover supernatant**, retain bead/biotin-remnant fractions separately. AMPure1×, elute55.5ul; historical NEBNext Ultra DNA Library Prep for Illumina **without modifications**. No traditional-RAD custom P2 or USER omission is imported.

🟢 Independently plate-indexed libraries are pooled before MYbaits capture. Pre-capture sequencing is a separate arm. Universal postcapture primers preserve source terminal phosphorothioate notation: `AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGAC*G` and `CAAGCAGAAGACGGCATACG*A`. Capture uses the recommended-bait case; one-fifth-bait comparison remains separate. HiSeq2500 PE100; new-RAD well barcode/partial site can occur on either read. Shear endpoints and computational duplicate removal are not synthetic UMIs.

The archived published PDF supports an offline check of both complete
post-capture primer sequences and their printed phosphorothioate marks across
pp. 398–399. Figure 1 and p. 391 identify the capture baits as biotinylated
RNA complementary to trout RAD tags. [Published Genetics article](https://watershed.ucdavis.edu/sites/g/files/dgvnsk8531/files/products/2022-05/RAD%20Capture.pdf)

The main explicitly develops the traditional RAD approach (Baird2008/Miller2012); that is a scoped method-development relationship, not permission to inherit its molecular constructors. The page now draws one representative well (A01) and plate (1).

## Published supplements (2026-12-20)

🟢 The version-of-record supplements were retrieved from the OUP Genetics article page
(File S1 `files1.xls`, File S2 `files2.xls`, File S3 `files3.xls`; manifest rows in the
source directory). The earlier genetics.org locator returned HTTP 403; the OUP route works.

🟢 File S1, sheet "New RAD", lists 96 well adapters. Well A01:
`/5Biosg/GTACGTCCTGCAGGACAAGCTATGCA` and `/5Phos/TAGCTTGTCCTGCAGGACGTAC`. Every row has the
same structure: biotin – GTACGT – SbfI site CCTGCAGG – eight-base well barcode – 3′ TGCA,
and a 5′-phosphorylated bottom oligo complementary to everything except the TGCA. The TGCA
pairs with the 3′ TGCA that SbfI leaves on genomic DNA, so ligation restores TGCAGG at the
genomic junction but not a full SbfI site (the barcodes do not end in CC). SbfI release on
the beads cuts the adapter's own CCTGCA^GG and leaves GG–barcode–TGCAGG on the released DNA,
with the biotinylated GTACGTCCTGCA stub on the beads.

🟢 File S3 lists, for all 288 samples, the plate barcode ("TruSeq": AGTCAA, AGTTCC, ATGTCA
for plates 1–3) and the inline read start (for A01: `GGACAAGCTATGCAGG`). A check of all 96
File S1 rows against the plate 1–3 File S3 inline sequences found complete agreement.
The selftest checks the A01 transcription and read start against both files.

🟢 File S2 lists the 500 bait sequences; they enter the model only as the capture reagent.

🟡 NEBNext Ultra (E7370) was used "with no modifications" and the plates were made "with
unique barcoded primers". Under the 2026-12-20 standard-vendor rule the page draws the
standard NEBNext hairpin adaptor (USER-opened), end preparation with 3′ dA, the NEBNext
Universal PCR primer and a TruSeq-style single-index primer carrying the File S3 plate
index, all marked inferred. The exact historical kit revision is not needed. The released
TGCA 3′ overhang is removed by end preparation, which is why every read begins GG.

🟢 The published universal post-capture primers match P5 + the start of TruSeq Read 1
and the start of P7, so the exact PCR geometry on the captured plate libraries is drawn.
MYbaits capture is a standard vendor hybridization selection that does not change the
retained molecules.

🟡 Read layout: the adaptor ligates in either orientation, so the well barcode and partial
site can be in either mate (Methods p. 399). The physical plate index is an i7; the run's
index read is not described and stays unassigned. SRR2650312 stores two fixed 100-base mates.

The hold "historical kit/adapter/end/read geometry" is discharged on this basis.

## Selected archive metadata

The Plate 1 RAD Capture archive SRR2650312 confirms HiSeq 2500 with two fixed 100-base
mates. SRP064715 records the pre-capture and diluted capture comparisons separately.
[NCBI run](https://www.ncbi.nlm.nih.gov/sra/SRR2650312) ·
[Published article and supplements](https://academic.oup.com/genetics/article/202/2/389/5930231)
