# RNA-BS-seq (Squires 2012)

Squires et al., *Widespread occurrence of 5-methylcytosine in human coding and non-coding RNA*. [Published article](https://doi.org/10.1093/nar/gks144)

The private model starts with the study's 500 ng bisulfite-converted HeLa RNA aliquot. The authors report tobacco acid pyrophosphatase treatment, phenol/chloroform workup, polynucleotide kinase treatment, and a second organic workup before SOLiD Whole Transcriptome Analysis library preparation. They omit the kit's fragmentation step because conversion had already fragmented the RNA.

The same-kit Applied Biosystems preparation manual supplies the reference handoff from adapter hybridization and ligation through reverse transcription, cDNA cleanup, size selection, and in-gel amplification. The model uses the study-specific insert range of approximately 50–120 nt and reports the SOLiD v3 50-nt color-space readout. The manufacturer's reference assumes a contemporary kit revision. The study does not identify its adapter-mix choice, exact primer geometry, or templated-bead procedure. The separate conventional cloning and Sanger validation route and its source primer table are outside this model. [Applied Biosystems Rev. F kit manual](https://assets.thermofisher.com/TFS-Assets/LSG/manuals/cms_065852.pdf)

## Rev. F kit PCR ends, 2026-12-04

The same-kit Applied Biosystems SOLiD Whole Transcriptome Analysis protocol, PN 4409491 Rev. F, Appendix A (printed p. 27, PDF p. 33), lists its two standard PCR primers. Their 5′→3′ orders are `CCACTACGCCTCCGCTTTCCTCTCTATGGGCAGTCGGTGAT` and `CTGCCCCGGGTTCCTCATTCTCTGTGTAAGAGGCTGCTGTACGGCCAAGGCG`. The first primer corresponds to SOLiD emulsion PCR primer P1. The reference model now shows the corresponding ends of a selected amplified duplex through PureLink cleanup. This is a conditional standard kit pair. The study's specific kit revision, adapter mix, use of barcoded alternatives, first-strand primer contacts and templated-bead chemistry remain open. No reads were sampled. [Defining library Methods](https://doi.org/10.1093/nar/gks144) · [Applied Biosystems Rev. F manual](https://assets.thermofisher.com/TFS-Assets/LSG/manuals/cms_065852.pdf)

The Rev. F standard-primer reference uses the two central gel slices in
separate in-gel PCRs, with the outer slices available as backup. The
reference combines the two standard-primer products before PureLink
recovery. The guide specifies separate handling if distinct barcoded
reverse primers are used. The Squires study's actual primer assignments
remain open.
[Applied Biosystems Rev. F manual](https://assets.thermofisher.com/TFS-Assets/LSG/manuals/cms_065852.pdf)

## Templated-bead handoff

The Applied Biosystems SOLiD 3 Templated Bead Preparation Guide
(PN 4407421 Rev. B, pp. 8–11) is the bead guide cited by the Whole
Transcriptome Analysis kit manual. It describes amplification onto
P1 beads in emulsion, recovery of washed beads, P2-mediated enrichment
and 3′ end modification before deposition. The private page now follows
this reference through the bead preparation. The selected strand uses
the standard primer pair from the Whole Transcriptome guide. The study's
adapter mix, exact kit revisions, and sequencing-primer placement
remain open.
[Applied Biosystems bead guide](https://assets.thermofisher.com/TFS-Assets/LSG/manuals/4407421b.pdf)

The study delegates upstream RNA bisulfite conversion to Gu et al. (2005),
with local modifications listed in the defining Methods. Gu et al. used
locus-specific primer extension and gel readout for yeast tRNA. The Squires
library route starts from the human bisulfite-converted RNA aliquot and has a
separate SOLiD preparation and acquisition. [Cited conversion precedent](https://pmc.ncbi.nlm.nih.gov/articles/PMC1234336/)

## Color-space readout

The selected library uses SOLiD v3 and the paper reports 50-nt color-space reads.
The analysis maps those reads with SOCS-B, whose conversion-aware alignment
allows C-to-T changes from bisulfite treatment. Retention of C at a reference
cytosine is candidate modification evidence. Figure 1 documents how the
positive and negative controls inform that interpretation. The SRR088928 taxon
discrepancy remains visible in the preview. The archive reports one fixed
50-position color-space read per spot. Exact adapter mix and guide revisions
and occupied bead/read-primer contacts remain open. No reads were sampled.

[Published article, pp. 5025–5026](https://doi.org/10.1093/nar/gks144)

[NCBI fixed read layout for SRR088928](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR088928&rettype=full&retmode=xml)

### Instrument output and reported bases

The final journal article distinguishes the SOLiD color-space output from the
reported RNA-sense C/T call. The SOCS-B alignment accounts for a T opposite a C in
the transcript reference as the expected conversion signal. Cytosine retention
nominates a modification candidate. The selected library contains 50–120 nt
inserts, while each reported read spans 50 color-space positions. The kit-based
primer and bead drawings are conditional reference structures.
[Final journal article, pp. 5025–5026](https://doi.org/10.1093/nar/gks144)
