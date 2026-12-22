# Dip-C

## What it is

Dip-C uses proximity ligation and multiplex end-tagging amplification
(META) to reconstruct single-cell diploid chromatin contacts. The open
diagram follows a representative linear product from the MboI branch.
The defining Figure 1A also shows circular ligation products.
[Published article](https://doi.org/10.1126/science.aat5641)

## From a ligated cell to the META library

The original Supplementary Methods describe two MboI variants. The
diagram follows the human GM12878 replicate 1 scope. The 2018 procedure
ligates compatible ends without biotin enrichment, then sorts intact
ligated single cells and releases the contact DNA. Reference 10
describes the precursor used to design the replicate 1 branch.
[Original Supplementary Materials, pp. 19–22](https://www.ebi.ac.uk/biostudies/files/S-EPMC6360088/NIHMS1005600-supplement-All.pdf)
[Stevens et al. 2017, cited reference 10](https://doi.org/10.1038/nature23001)

The original twenty-member META pool has a twenty-base tag upstream of
the nineteen-base mosaic end and a phosphorylated short complement.
The diagram selects two different members and shows their transfer to
opposite strands with the inferred Tn5 stagger. The template proceeds
through transposase removal and the initial copy-completion hold.
The first PCR uses the corresponding tag-plus-mosaic primers. The
second PCR uses a new forty-primer pool to add the two read-primer
handles. The third PCR uses the named NEB universal and index primer
family to add the outer P5 and P7 ends. The diagram shows the E7335 Set 1
register, with one six-base i7 interval. The study also names Sets 2–4.
Exonuclease I digests unused primers between rounds. The depicted
orientation is a representative full-ended library within the
amplification mixture.
[Original META oligo orders and PCR sequence, pp. 20–22](https://www.ebi.ac.uk/biostudies/files/S-EPMC6360088/NIHMS1005600-supplement-All.pdf)
[NEB period E7335 oligo manual, pp. 7–9](https://www.yumpu.com/en/document/view/11511029/manual-nebnext-multiplex-oligos-for-illumina-new-england-biolabs)

The indexed preparation proceeds through column cleanup and bead size
selection. The source quantifies sequenceable molecules by qPCR because
partial and incompatible adapter products can remain. The original
library table reports cell-specific bead ratios and paired 250-base
acquisition.
[Original Table S2](https://www.ebi.ac.uk/biostudies/files/S-EPMC6360088/NIHMS1005600-supplement-S2.xlsx)

## Sequencing readout

HiSeq 2500 reads run inward from the two compatible read sites. Each
mate contains its twenty-base META tag and nineteen-base mosaic end
before genomic DNA in the selected molecule. The pinned analysis
searches the motif in both mates and recognizes read-through in reverse
complement. The original sample index member and any index-read
acquisition remain open. The public deposit SRP149125 remains unsampled.
[Original trimming patch](https://github.com/tanlongzhi/dip-c/blob/418051ab7206cc790afacdb8d3fdff099014be67/patch/trim.c#L310)
[Original study deposit](https://www.ncbi.nlm.nih.gov/sra?term=SRP149125)

The later Dip-C methods describe additional enzyme and library options.
The diagram uses the original 2018 source for the selected preparation.
[Later detailed method](https://pmc.ncbi.nlm.nih.gov/articles/PMC8225968/)
