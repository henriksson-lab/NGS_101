# Rapture: bounded source-qualified preparation

Ali et al. (2016), **RAD Capture (Rapture): Flexible and Efficient Sequence-Based Genotyping**. [Published primary article](https://pmc.ncbi.nlm.nih.gov/articles/PMC4788223/), DOI10.1534/genetics.115.183665 (online29December2015, issueFebruary2016).

🟢 Published new-RAD Methods270–278, sequencing280–281 and Fig1 caption151–152 were read through the primary browser original. Unlike the traditional comparator, the selected route physically isolates biotin-adapter-tagged fragments before an **unmodified** historical NEBNext library preparation. Capture of chosen RAD loci is a subsequent operation; an organism or bait-panel substitution is not another method.

🟢 Source50ng gDNA: SbfI-HF2.4U/12ul,37°C1h,80°C20min; add2ul50nM indexed biotinylated RAD adapter, then2ul ligation mix and20°C1h/65°C15min. Eight-base well indexes are fixed sample labels. Pool only5ul from each96-well reaction; preserve reserved remainder. AMPure1×,210ul lowTE; Bioruptor9×30son/90soff, fragment-analyzer check and conditional additional shearing.

🟡 SbfI-cut genomic DNA has a 3′ TGCA end. Direct ligation supports a compatible adaptor end, and the panel marks the two local seals. Figure 1B explicitly shows that the well barcode stays on the DNA recovered after SbfI release from the beads. File S1 is needed to place the release cut relative to the barcode and the genomic adaptor junction. [NEB R3642 cut diagram](https://www.neb.com/en/products/r3642-sbfi-hf) · [Published Figure 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC4788223/)

🟢 M280-streptavidin30ul/equal-volume2×binding buffer captures tagged fragments. Wash twice1×buffer, twice56°Cbuffer and twiceNEBuffer4. SbfI-HF2ul/40ulbuffer37°C1h releases DNA: **recover supernatant**, retain bead/biotin-remnant fractions separately. AMPure1×, elute55.5ul; historical NEBNext Ultra DNA Library Prep for Illumina **without modifications**. No traditional-RAD custom P2 or USER omission is imported.

🟢 Independently plate-indexed libraries are pooled before MYbaits capture. Pre-capture sequencing is a separate arm. Universal postcapture primers preserve source terminal phosphorothioate notation: `AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGAC*G` and `CAAGCAGAAGACGGCATACG*A`. Capture uses the recommended-bait case; one-fifth-bait comparison remains separate. HiSeq2500 PE100; new-RAD well barcode/partial site can occur on either read. Shear endpoints and computational duplicate removal are not synthetic UMIs.

The archived published PDF now supports an offline check of both complete
post-capture primer sequences and their printed phosphorothioate marks across
pp. 398–399. Figure 1 and p. 391 identify the capture baits as biotinylated
RNA complementary to trout RAD tags. The publisher's File S1 workbook
returned HTTP 403, and the PMC object listing supplied no supplement.
The exact adapter orders, File S2 bait orders, and historical capture
workup remain open. [Published Genetics article](https://watershed.ucdavis.edu/sites/g/files/dgvnsk8531/files/products/2022-05/RAD%20Capture.pdf)

The main explicitly develops the traditional RAD approach (Baird2008/Miller2012); that is a scoped method-development relationship, not permission to inherit its molecular constructors. This private graph leaves historical kit, actual oligo/target assignments and read geometry unassembled.

## Conditional NEBNext finishing contact

The published new-RAD Methods delegate library construction to the
NEBNext Ultra DNA Library Prep kit without modifications. The
E7370L reference manual, revision 9.1_1/23, Figure 1 and §§1–4,
shows end preparation followed by ligation to the optional
uracil-loop NEBNext adapter. The private preview draws the paired
RAD fragment with opposed 3′ dA tails and the reference adapter’s
3′ dT. The guide postdates the study. Its exact adapter stock,
USER-treated product, plate-index PCR and sealed native junction
remain open. The sequencing plan records the reported paired
100-base reads and leaves the index cycles open. No reads were
sampled.
[Defining Rapture Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4788223/)
[NEBNext Ultra E7370L reference, Figure 1](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7370.pdf#page=2)


## Selected archive metadata

The published universal primer orders define outer sequence intervals in an inferred final copy. The terminal phosphorothioate marks belong to the primers. Exact precursor contacts and index registers remain open. The Plate 1 RAD Capture archive SRR2650312 confirms HiSeq 2500 with two fixed 100-base mates. SRP064715 records the pre-capture and diluted capture comparisons separately. The printed File S1 link returned HTTP 403 and Europe PMC could not distribute the supplementary archive. [NCBI run](https://www.ncbi.nlm.nih.gov/sra/SRR2650312) · [Original File S1 locator](https://www.genetics.org/lookup/suppl/doi:10.1534/genetics.115.183665/-/DC1/FileS1.xls)
