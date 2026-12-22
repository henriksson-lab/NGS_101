# NJU-seq: selected HeLa MgR/no-MgR preparation

Tang et al., **An integrative platform for detection of RNA 2′-O-methylation reveals its broad distribution on mRNA**, DOI10.1016/j.crmeth.2024.100721.

## Total HeLa RNA profiling

The schematic follows the total HeLa RNA preparations used to evaluate rRNA sites in Figure 1C–G. Both arms start with RNA fragmentation. The paper’s rRNA-depletion subsection is relevant to the separate profiling of rRNA-depleted RNA. The HeLa rRNA profile and the separate gene-expression RNA-seq library also have different archive accessions. [Published Results and STAR Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10985248/)

## From fragmentation to the E7580 library

1. The source fragments total RNA, recovers it by precipitation and allocates 1 µg to each treated and matched untreated preparation.
2. Figure 1C places the reported poly(A) RNA tail at the fragment’s 3′ end. Methods prints the incoming RNA oligo as `pAGCUAAAAAAAAAAAAp` with phosphates at both ends. The exact starting RNA end groups, ligation stock and fate of the distal phosphate remain open.
3. The treated RNA undergoes 3′→5′ exonuclease digestion. The enriched retained end lies one nucleotide beyond the modified base (Nm+1). The control receives the same workup without the exonuclease. The stopped position is an enriched class of products.
4. Following cleanup, the study uses T4 PNK **3′-phosphatase minus** with added ATP to install the 5′ phosphate. The named E7580 kit needs a ligatable 3′ hydroxyl, 5′ phosphate and compatible input conditions. How the untreated library obtains the needed 3′ hydroxyl from the literal tailed substrate and whether residual ATP is removed remain open. The drawing shows the template class that can enter kit ligation.
5. The E7580 protocol first ligates the 3′ SR adapter. The SR RT primer anneals to the attached adapter and masks excess free adapter before 5′ SR adapter ligation. The same primer supplies first-strand synthesis. PCR then supplies P5 and P7 and the sample index. The matched preparations produce separate library fractions. [NEB protocol v1](https://doi.org/10.17504/protocols.io.t7qermw)
6. The paper reports recovery of “fragments smaller than 50 nt” from 6% PAGE before HiSeq X Ten sequencing. The compatible duplex has more than 50 base pairs of kit sequence even before the insert contributes any length. The reported threshold leaves the intended size measure open. [Published STAR Methods, Library construction](https://pmc.ncbi.nlm.nih.gov/articles/PMC10985248/)

## Reported donor and inferred E7580 Set 2 oligos

The Key Resources Table names **NEB E7580**. The following kit orders come from the E7580-specific table on p. 17 of the [NEB combined manual v9.0_07/25](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7300_e7330_e7560_e7580.pdf?rev=b5bb668e4a334d62afc95086500dfe5e). This revision postdates the study. The sequence model uses the shared kit-family geometry. The particular study lot and index members remain open.

| Component | 5′→3′ order |
|---|---|
| Reported poly(A) tail | `pAGCUAAAAAAAAAAAAp` |
| 3′ SR adapter | `rAppAGATCGGAAGAGCACACGTCT-NH2` |
| 5′ SR RNA adapter | `rGrUrUrCrArGrArGrUrUrCrUrArCrArGrUrCrCrGrArCrGrArUrC` |
| SR RT primer | `AGACGTGTGCTCTTCCGATCT` |
| SR PCR primer | `AATGATACGGCGACCACCGAGATCTACACGTTCAGAGTTCTACAGTCCG*A` |
| Set 2 indexed PCR family | `CAAGCAGAAGACGGCATACGAGATNNNNNNGTGACTGGAGTTCAGACGTGTGCTCTTCCGATC*T` |

`*` marks the final phosphorothioate bond. The common primer pairs to a 21-base segment on the cDNA copy of the 5′ RNA adapter and contributes P5. The six-base i7 varies among the printed members. The indexed primer has a 21-base overlap with the copied SR RT-primer interval on the common-primer daughter and contributes P7. The graph computes both extensions, then carries the resulting duplex through gel recovery and submission.

The October 2018 v1 protocol’s [attached `manualE7300.pdf`](https://content.protocols.io/77pfw26.pdf) is a directly linked follow-up original. Its exact public URL was recovered from the official metadata for protocol 16336. The PDF was verified accessible and remains unread in this bounded pass.

## Sequencing readout

For the selected total HeLa RNA profiling, the matching [study deposit PRJNA685323](https://www.ebi.ac.uk/ena/browser/view/PRJNA685323) identifies paired-end HiSeq X Ten runs for the treated replicates SRR13333787, SRR13333776 and SRR13333771 and control SRR13333788. These records leave nominal lengths open. The paper reports adapter trimming and counting aligned 3′ ends, and leaves each mate’s role in the analysis and the acquired index cycles open. The inferred Read 1 contact enters the insert from the RNA 5′ end and the inferred Read 2 contact enters from its 3′ end in the opposite direction. No reads were sampled in this capped pass while the contemporaneous kit attachment remained unread.
