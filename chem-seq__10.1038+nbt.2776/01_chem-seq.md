# Chem-seq with biotinylated JQ1

Anders et al., *Nature Biotechnology* 32, 92–96 (2014). The capture
workflow was read in the published Online Methods (recovered 2026-12-20)
and in the associated author manuscript, which has a different title; they
agree on every capture, wash, elution and recovery step. The published
Supplementary Methods on p. 3 identify the prepared bio-JQ1(S) probe.
The article cites Marson et al. (ref. 33) for library construction and
sequencing and gives no adapter, primer, cycle count or read layout of its
own, so the Solexa model below remains an inference from Marson. [Article](https://doi.org/10.1038/nbt.2776) ·
[Author manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC4189815/)

## Capture and DNA recovery

🟢 Treat exponentially growing MM1.S cells with 5 µM bio-JQ1(S) and
1% formaldehyde together for 20 min. Quench in 300 mM Tris, pH 7.5,
pellet the cells, and wash three times in PBS. Lyse the cells and wash
the retained nuclei once in 200 mM NaCl Tris buffer. Sonicate on ice
at 18 W for ten 30 s pulses with 30 s pauses. Centrifuge and retain the
cleared supernatant.

🟢 Block streptavidin T1 beads with 0.5% BSA in PBS. Capture the probe
and its associated chromatin for 16–20 h at 4°C. Wash twice in
sonication buffer, then once each in high-salt sonication buffer
(500 mM NaCl), LiCl buffer, and Tris–EDTA.

🟢 Elute in 50 mM Tris, pH 8, 10 mM EDTA and 10% SDS for 15 min at
65°C. Reverse crosslinks in the eluate overnight at 65°C, then treat
with RNase and proteinase K. The in vitro variant fixes untreated
cells and loads the beads with 200 µM bio-JQ1 for 6 h before four
PBS/BSA washes and chromatin capture. Both variants share the five
post-capture washes and the eluate recovery.

🟡 The manuscript cites Lee et al. for DNA purification. Its
*Purification of DNA*, steps 36–40, describes aqueous-phase recovery,
ethanol precipitation, a pellet wash and resuspension in Tris.
The workflow uses that order after the Chem-seq digestions.
[Lee et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC3004291/)

## Solexa library

🟢 The manuscript cites Marson et al. for sequencing. Its published
Experimental Procedures, p. 530, identify the modified Solexa Genomic
DNA preparation and linker-mediated PCR with Illumina oligos.
Their published Supplemental Data, p. 7, describe end repair,
addition of a single dA, directional ligation using the Illumina
Adaptor Oligo Mix, 18 cycles of linker-mediated PCR and a 150–300 bp
band. The Chem-seq sample record independently agrees on the cycle
count and selection window. The 26 cycles on the Genome Analyzer
describe the Marson run.
[Marson et al.](https://bartellab.wi.mit.edu/publication_reprints/Marson_Cell08.pdf) ·
[Supplemental Data, p. 7](https://ars.els-cdn.com/content/image/1-s2.0-S0092867408009380-mmc1.pdf#page=7)

🟡 Illumina's legacy Genomic DNA orders supply the following inferred
stock assignments. The adapter has a 12-base stem and a 3′ dT overhang.
In the representative ligation, separate copies of that adapter pair to
the opposed 3′ dA ends on the captured DNA.
After ligation, primer 2.1 pairs across the adapter and the neighboring
genomic dA. Primer 1.1 uses its 3′ end to bind the copied Read 1 arm
and adds P5 through its 5′ extension. The modeled sequencing primer
reads into the genomic insert. Exact study stock and 5′ end states of
the incoming genomic fragment remain unassigned.
[Illumina oligo orders](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsgDNA.htm)

| Oligo | Order, 5′ to 3′ |
|---|---|
| Adapter strand with 3′ dT | `ACACTCTTTCCCTACACGACGCTCTTCCGATCT` |
| 5′-phosphorylated adapter strand | `P-GATCGGAAGAGCTCGTATGCCGTCTTCTGCTTG` |
| Genomic PCR primer 1.1 | `AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT` |
| Genomic PCR primer 2.1 | `CAAGCAGAAGACGGCATACGAGCTCTTCCGATCT` |
| Genomic DNA sequencing primer | `ACACTCTTTCCCTACACGACGCTCTTCCGATCT` |

🟢 The submitted metadata for the matching in vivo 20-minute sample
reports 18 PCR cycles, isolation of a 150–300 bp agarose band, and
purification. Its HiSeq 2000 deposit stores one 40-base read at each spot in the exact SRR675382
full-run record. The run lists zero read-length variance. The generic ChIP extraction wording in the deposit is
supplementary to the article's Chem-seq capture procedure. Index
acquisition and adapter trimming of the deposited reads remain
unassigned. [GSM1078906](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1078906) ·
[SRR675382](https://www.ncbi.nlm.nih.gov/sra/SRR675382)

The corresponding 30-minute sample has the same reported read layout.
Raw read files are listed for both runs. The publisher archive supplied
the Marson supplement. The published Chem-seq Methods have now been read and add no library
detail, so only bounded raw-read sampling (adapter/index) remains deferred.
[GSM1078907](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1078907) ·
[Published Chem-seq article](https://doi.org/10.1038/nbt.2776)
