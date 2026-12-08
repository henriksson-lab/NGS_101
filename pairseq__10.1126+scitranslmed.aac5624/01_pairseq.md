# pairSEQ — downstream sequencing-library handoff

Howie et al., *High-throughput pairing of T cell receptor α and β sequences*, [Science Translational Medicine 7, 301ra131 (2015)](https://doi.org/10.1126/scitranslmed.aac5624).

## Library handoff

The [corrected published Methods, pp. 6–7](https://www.therenegadecell.com/wiki/images/c/cb/High-throughput_pairing_of_TCR_alpha_and_beta_sequences.pdf#page=6) trace each well separately from isolated human blood RNA to single-stranded cDNA made with SuperScript VILO. The first PCR uses a pool of V-gene forward primers for TCRA and TCRB and one C-segment reverse primer per receptor chain. SPRIselect purification precedes the second PCR, which incorporates paired-end Illumina adapter sequences and an eight-base well identifier at each amplicon end. Aliquots are pooled only after well indexing.

The authors report 15 cycles to acquire the well identifier and 150 cycles from a receptor C-segment primer in one insert-read direction. The exact cycle positions of the eight identifier bases are unresolved. Pairing is inferred from shared wells after sequencing. TCRA and TCRB amplicons remain separate molecules through the library preparation.

## Source scope

The published PDF available through the mirror carries the 14 October 2015 correction notice. The [publisher’s erratum](https://www.science.org/doi/10.1126/scitranslmed.aad5480) identifies equations 1 and 6 as the changes. The study supplement and its library oligo tables remain unverified, so the exact adapter ends, index assignments and sequencing-primer landing are open. This is a bounded downstream note for human blood libraries. No reads were sampled.


The cited [Carlson et al. 2013](https://doi.org/10.1038/ncomms3680), Fig. 1 and Methods “Synthetic TCRG template design,” uses 16-base identifiers to track synthetic V/J templates for multiplex-PCR bias assessment. Those identifiers do not specify pairSEQ's distinct eight-base well tags. The publisher supplement containing Tables S1–S3 remained inaccessible in this pass. That pass did not reach the QIAsymphony, VILO or Illumina procedural references. The private workflow preserves reported operation order and strand state. Exact sequence and run geometry still block publication.

The [historical Invitrogen VILO guide, part 100002609, 15 April 2008](https://www.ulab360.com/files/prod/manuals/201508/12/9316002.pdf) names two separate stocks under Description and First-Strand cDNA Synthesis. The reaction mix contains random primers. The enzyme mix contains SuperScript III and RNaseOUT. The graph uses these stock roles as a conditional kit-family reference. The pairSEQ Methods do not name a kit part or revision, and the guide gives no primer orders or occupied receptor sites. The historical extraction and loading guides remain unread. The publisher's [original supplement locator](https://stm.sciencemag.org/content/suppl/2015/08/17/7.301.301ra131.DC1) was retried and Tables S1–S3 remain unread. No reads were sampled.
