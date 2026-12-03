# pairSEQ — downstream sequencing-library handoff

Howie et al., *High-throughput pairing of T cell receptor α and β sequences*, [Science Translational Medicine 7, 301ra131 (2015)](https://doi.org/10.1126/scitranslmed.aac5624).

## Library handoff

For the human blood samples, the [corrected published Methods](https://www.therenegadecell.com/wiki/images/c/cb/High-throughput_pairing_of_TCR_alpha_and_beta_sequences.pdf#page=7) identify the purified first-PCR product as the input to a second PCR. This second PCR keeps products from each well separate while adding Illumina adapter sequences and well identifiers. Only after indexing are aliquots taken from the individual products and pooled for sequencing. The instrument used a single insert-read direction even though the library carried paired-end adapters. Physical linkage of the two receptor chains is not part of this library handoff.

## Source scope

The published PDF available through the mirror carries the 14 October 2015 correction notice. The [publisher’s erratum](https://www.science.org/doi/10.1126/scitranslmed.aad5480) identifies equations 1 and 6 as the changes. The study supplement and its library oligo tables remain unverified, so the exact adapter ends, index assignments and sequencing-primer landing are open. This is a bounded downstream note for human blood libraries. No reads were sampled.
