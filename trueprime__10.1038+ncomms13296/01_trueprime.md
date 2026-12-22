# TruePrime

**Source.** Picher et al., *Nature Communications* 7, 13296 (2016), [doi:10.1038/ncomms13296](https://doi.org/10.1038/ncomms13296), PMCID PMC5141293.

- 🟢 Figure 9 and Methods: TthPrimPol primes denatured DNA, then phi29 DNA polymerase extends the primers and displaces downstream strands. Newly exposed ssDNA receives further primers. The local priming view leaves the genomic primer length and site open. The 7–9-nt range describes the separate Figure 3d pulse–chase assay.
- 🟢 No synthetic random primer is added to TruePrime.
- 🟢 Figure 3a uses a synthetic 3′-TTTTTTTTTTGTCCTTTTTTTTTTTTTTT-5′ template to assay primase initiation at `GTCC`. It is an assay substrate, not an amplification primer or part of the WGA workflow. The paper also gives two mycoplasma-detection PCR primers in the cell-culture Methods; those are quality-control reagents, not TruePrime primers.
- 🟢 Whole-genome amplification of purified DNA: Buffer D alkaline denaturation for 3 min, Buffer N neutralization, then 3 h at 30 °C followed by 10 min at 65 °C. This page models that purified-DNA branch; the intact-cell L2-lysis branch has its own TruePrime Single Cell WGA page.
- 🟡 A later [4basebio WGA handbook](https://www.4basebio.com/s/3x0xxx_TruePrime-WGA-Kit-1.pdf), p. 5, corroborates the purified-DNA Buffer D/N schedule and 42.5 µl amplification mix. It cannot establish the exact kit revision used for the 2016 experiments.
- 🟢 Sequencing Methods (`ncomms13296_PMC5141293.xml.txt` line 156): amplified DNA was ethanol-precipitated, Covaris-fragmented, prepared with “NebNext,” and paired-end sequenced on HiSeq 2500 v4 at GATC Biotech. The Results (line 78) and ENA runs tie this sequencing to the single-cell, comparator and non-amplified HEK293 samples, not to the purified-DNA reactions drawn here.
- 🟢 Supplementary Figure 2 legend (`ncomms13296_supp_ncomms13296-s1.pdf.txt` lines 211–216): 1 ng, 1 pg and 1 fg of purified genomic DNA were amplified for **6 h** and sequenced on the **Ion Torrent** platform. The paper reports no other sequencing of purified-DNA products. The model shows this as a separate sample path from the 3 h Figure 4 yield experiments. The Ion Torrent library preparation remains unresolved.
- 🟢 The Methods “TruePrime RCA kit workflow” (line 142) is a separate 25 µl M13mp18 circular-ssDNA reaction (9.3 µl H2O, 2.5 µl each of buffer, dNTPs and TthPrimPol). It is not drawn here.
- 🟢 The paper-linked [ENA study SRP085855](https://www.ebi.ac.uk/ena/browser/api/xml/SRP085855) contains four HiSeq 2500 experiments for the cell-WGA comparison. It contains no identified Ion Torrent run for Supplementary Figure 2.
- 🔴 The Ion Torrent library preparation for the Supplementary Fig. 2 products is not described. Since 2026-12-20 the schematic draws it as a standard non-barcoded Ion fragment library (🟡 inferred, user decision; see below). A previous model version attached the HiSeq 2500/NEBNext passage to this purified-DNA branch; that was a model mistake, corrected 2026-10-17.

In the 2026-12-03 bounded source check, Supplementary Figure 2 established the 6 h products and Ion Torrent platform. Searches for a linked Ion Torrent accession or library preparation record did not identify one for those three inputs. The amplification uses genomic-template-dependent primers, and the original source does not assign a concrete sequence to this branch’s library preparation.

The purified-DNA Methods explicitly add the water, reaction buffer,
dNTPs and both enzymes to the neutralized DNA before amplification.
The graph now represents that addition and follows repeated priming
and displacement within the same Figure 4 reaction. Supplementary
Figure 2 describes its 6 h Ion Torrent experiment separately.
[Published article, Whole genome amplification Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC5141293/)

The private preview now shows the Supplementary Figure 2 library
handoff to Ion Torrent separately from its unresolved library
preparation. The original shows no sample-linked adapter, and the
printed Figure 3a oligo belongs to a separate enzyme assay. The
purified-DNA workflow therefore still lacks a source-positive visible
reaction sequence.

The published Fig. 3a–b primase assay tests defined short GTCC-family oligonucleotides. The preceding Dean et al. study uses a defined primer for a different M13mp19 experiment. Neither experiment supplies a native sequence for purified human genomic WGA or a library adapter for the separate 6 h Ion Torrent sample in Supplementary Fig. 2. Those inputs remain unassigned.

## Purified-DNA readout and separate adapter reference

The preview follows the 1 ng purified genomic DNA allocation from
Supplementary Figure 2 through six-hour amplification to an Ion Torrent
library. The sequencing result asks whether reads can be assigned to
human genomic DNA. The library diagram carries a representative copied
interval and leaves the study adapter ends, index and read length open.
The separate three-hour yield experiment illustrates a de novo primer
on its genomic template and the longer DNA daughter produced by
strand displacement.
[Published article and Supplementary Figure 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC5141293/)

The April 2016 Ion Plus bulletin, MAN0006846 Rev B.0, p. 23, gives the
A and P1 adapter structures for its non-barcoded amplicon example.
These platform oligos now form the inferred library ends (see below).
The study provides no linkage to that kit or to either installed
adapter. Public reads were left unsampled.
[Ion Plus manufacturer bulletin](https://documents.thermofisher.com/TFS-Assets/LSG/manuals/MAN0006846_PrepAmpliconLibr_using_IonPlusFragLibraryKit_UB.pdf#page=23)

## Standard Ion fragment library (user decision, 2026-12-20)

The user decided to "assume standard" for the unpublished Supplementary
Figure 2 library. The graph now draws a 🟡 inferred non-barcoded Ion
fragment library built with the Ion Plus Fragment Library Kit, following
the manufacturer bulletin MAN0006846 Rev B.0: workflow (p. 5), end repair,
then ligation and nick repair in one tube with DNA Ligase, Nick Repair
Polymerase and dNTPs (pp. 13–14), and the printed non-barcoded adapters (p. 23).

- 🟢 (vendor) Ion A adapter top strand `CCATCTCATCCCTGCGTGTCTCCGACTCAG`; its lower strand is the complement with a 3′ `T*T*` phosphorothioate tail.
- 🟢 (vendor) Ion P1 adapter top strand `CCACTACGCCTCCGCTTTCCTCTCTATGGGCAGTCGGTGAT`; lower strand likewise ends in `T*T*`.
- 🟡 Neither adapter strand is printed with a 5′ phosphate, so only the adapter top strands join the 5′-phosphorylated, end-repaired fragment; the lower strands leave one nick per end, which the nick-repair polymerase translates through. The library strand reads 5′-A adapter–fragment–`ATCACCGACTGCCCATAGAGAGGAAAGCGGAGGCGTAGTGG`-3′.
- 🟡 Ion reads begin at the `TCAG` key that ends the A adapter and run into the fragment towards P1.
- Open: fragmentation method and size, barcode adapter (if any), optional library amplification, chip, read length and any public Ion run. Mixed A–A and P1–P1 ligation products are not drawn.

Hold `study_ion_library_prep` is covered as modelled on this basis.
