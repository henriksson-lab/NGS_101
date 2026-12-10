# adductSeq

Premi et al. (2019), *Genomic sites hypersensitive to ultraviolet radiation*. Figure 1 and the main Methods support a private model of the lesion-derived library handoff in the human-cell experiment. [Published article PDF](https://news.yale.edu/sites/default/files/files/1907860116_full.pdf)

T4 endonuclease V incises the CPD-derived site after background-end processing and leaves a 5′ phosphate before the downstream pyrimidine. Photolyase reverts the remaining adduct. Semirandom priming and extension supply a double-stranded end, which receives an A extension before linker ligation (Figure 1C–D). The biotinylated linker is installed before Covaris shearing. Affinity purification then selects the linker-bearing fragments for library preparation.

The exact Supplementary Methods file is identified in the publisher material. Its original, the complete semirandom primer and linker orders, exact end chemistry and final library geometry remain open. No public sequencing reads were analyzed. [Supplementary Methods](https://www.pnas.org/doi/suppl/10.1073/pnas.1907860116/suppl_file/pnas.1907860116.sapp.pdf)

Figure 1B–D distinguishes the native 5′ phosphate generated at the CPD
from the A subsequently added to the copied strand. The model now
shows the duplex after primer extension and its separate A-extension
product, with the original 5′ phosphate carried into ligation. This is
a local view of the UV CPD experiment. The Supplementary Methods file
remains inaccessible, so exact A-extension reagents and linker strand
orders remain open.
[Published article, Fig. 1B–D](https://news.yale.edu/sites/default/files/files/1907860116_full.pdf#page=2)

## Post-capture library handoff

Figure 1E shows affinity selection of sheared DNA through the biotinylated
lesion-end linker. The downstream fragment view preserves that tag and leaves
the distal shear end unassigned. The Results section “CPD Hyperhotspots”
describes paired-end sequences distinguishing recurrent observations in
primary human fibroblasts. That result establishes paired-end acquisition for
the fibroblast route. The read lengths, read-to-end assignment and the steps
that turn affinity-enriched fragments into a sequencing-ready library remain
open pending the linked Supplementary Methods.
[Published article, Fig. 1E and CPD Hyperhotspots](https://news.yale.edu/sites/default/files/files/1907860116_full.pdf)

The private graph now carries the affinity-enriched fragments into a
source-qualified downstream library preparation. The Results document
paired-end acquisition in primary human fibroblasts, and the
Acknowledgments identify Illumina library preparation and sequencing.
The Supplementary Methods link returned no readable PDF through the
publisher or PMC routes checked in this pass. The transition therefore
retains the unresolved physical preparation and primer contacts.
[Published article](https://news.yale.edu/sites/default/files/files/1907860116_full.pdf),
[linked Supplementary Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6883822/bin/pnas.1907860116.sapp.pdf)


## Primary fibroblast sequencing handoff

The original records for SP33_1 and SP33_2 identify L17 and list Bioanalyzer sizing, size selection, end repair, barcoded Illumina adapter ligation, and PCR after recovery of the lesion-tagged fragments. Their HiSeq 2500 runs SRR10096344 and SRR10096362 are paired with a mean of 152 bases per deposited spot. The parser detects a linker at the read start, clips it, and designates the lesion-end mate Read 1 in the processed files. It designates the distal mate Read 2. RunInfo does not assign individual mate cycles or physical library orientations. The exact L17 strands, adapter and primer orders and native contacts remain open. No reads were sampled. [SP33_1](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4073616) [SP33_2](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4073634)

## Lesion-end junction and sequenced pyrimidine

The archived Yale copy of the exact published paper shows a copied
3′ A opposed by a linker T in Figure 1D. The phosphorylated native
genomic end supplies the seal on the T-bearing strand. The drawing marks
the opposing linker end as blocked. Its exact chemistry and the full
L17 strand orders remain open. The graph preserves the local T and
downstream pyrimidine boundary across shearing and selection. Its PCR
view shows the copied boundary on a representative daughter and keeps
the covalent biotin on the separate original template class.

Figure 3A uses the restored 3′ pyrimidine in the lesion-end read and
assigns the adjacent 5′ pyrimidine from the aligned reference. The
regional view uses an unspecified pyrimidine class and its paired
purine class. It leaves the genome-wide insert sequence and
instrument-side mate assignment unresolved. [Published Fig. 1](https://news.yale.edu/sites/default/files/files/1907860116_full.pdf#page=2) · [Published Fig. 3](https://news.yale.edu/sites/default/files/files/1907860116_full.pdf#page=4)

## Capture linker and deposited reads

The published Figure 1D–E labels NotI in the capture linker. The diagram shows
the paired NotI recognition interval within that linker as an inference. The
position within the ordered linker, its complete strands, and its status in
the final PCR library remain open. The cited parser documents an L17 read
prefix for SP12L17 and SP13L17. The source does not assign that prefix to
the selected SP33 fibroblast samples. [Published Figure 1](https://doi.org/10.1073/pnas.1907860116) · [NotI recognition site](https://www.neb.com/en-us/products/r0189-noti) · [Cited parser at the inspected revision](https://github.com/sameetmehta/freqseq/blob/3a5b1db74817dfeb5169d5486eac9ecdcfa12090/Python/findLinkers.py)

The complete run records for SRR10096344 and SRR10096362 establish two
fixed 76-base reads per deposited spot. The parser names the linker-bearing
mate Read 1 after clipping and calls the distal mate Read 2. Those processed
names leave the acquisition order of the lesion-side mate open. [SRR10096344](https://www.ncbi.nlm.nih.gov/sra/SRR10096344) · [SRR10096362](https://www.ncbi.nlm.nih.gov/sra/SRR10096362)

### Amplified lesion-boundary duplex

The selected amplified library shows a paired copy of the linker T and the adjoining surviving pyrimidine class. A possible original tagged molecule remains a separate physical class. Both fibroblast downloads store fixed 76-base paired reads on HiSeq 2500. The parser identifies the linker-bearing mate and names it the first processed read, leaving its acquired mate number unassigned. The exact Supplementary Methods PDF, historical linker order and native sequencing-primer contacts remain open. [Published Figure 1](https://www.pnas.org/content/pnas/116/48/24196.full.pdf) · [SRR10096344](https://www.ncbi.nlm.nih.gov/sra/SRR10096344) · [SRR10096362](https://www.ncbi.nlm.nih.gov/sra/SRR10096362)
