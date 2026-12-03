# iSeq — separate mouse brain RNA library inputs

Cattenoz et al., *Transcriptome-wide identification of A > I RNA editing sites by inosine specific cleavage*, [RNA 19, 257–270 (2013)](https://doi.org/10.1261/rna.036202.112).

## Library handoff

The [published Methods, p. 266](https://rnajournal.cshlp.org/content/19/2/257.full.pdf#page=10) describe two library inputs from one mouse brain total-RNA preparation. The RNase T1-released fraction is collected as I-RNA. The remaining bead-bound RNA is eluted separately with formamide as B-RNA. Both are deprotected by heating. The I-RNA then receives TAP and PNK treatment before 200 ng enters the TruSeq Small RNA workflow (RS-200-0012). A separate 500 ng B-RNA aliquot enters the TruSeq RNA workflow (FC-122-1001), whose fragmentation step removes the original tagged 3′ end from the sequenced fragments. Both libraries were sequenced as paired-end 65-nt reads on Genome Analyzer IIx.

## Published size-selection discrepancy

The Results (p. 259) describe no fragmentation or size selection for the I-RNA library. The Methods (p. 266) explicitly name an AMPure selection for I-RNA inserts over 100 nt. The library handoff above uses the Methods for the RNA allocations and kit identities. The I-RNA size-selection history is unresolved. The B-RNA Results describe both fragmentation and size selection.

## Source limits

The relevant published PDF sections were read in the follow-up. The [linked Supplemental Protocol](https://rnajournal.cshlp.org/content/suppl/2012/12/10/rna.036202.112.DC1) remained inaccessible. The two exact historical kit manuals and study-specific adapter and PCR junctions also remain open. No reads were sampled, and no sequence absence is asserted.
