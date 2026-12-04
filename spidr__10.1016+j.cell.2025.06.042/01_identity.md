# SPIDR

Wolin et al. (2025), *SPIDR enables multiplexed mapping of RNA-protein interactions and uncovers a mechanism for selective translational suppression upon cell stress*. [Defining article](https://doi.org/10.1016/j.cell.2025.06.042)

## Separate cDNA and antibody-tag PCR precursors

The selected Methods describe endogenous RNA–protein measurement in mammalian cells. The private preview begins with the mixed DNA eluate from a processed bead aliquot. The first streptavidin separation retains biotinylated antibody tags on beads for their own PCR. The transferred liquid contains barcoded cDNA.

The cDNA-containing liquid then encounters a junction-directed biotinylated antisense probe and a second streptavidin selection to reduce empty-insert products. The retained material for cDNA sequencing is the **second supernatant**. It is cleaned on Silane beads and supplied to the cDNA indexing PCR. The tag and cDNA remain distinct molecules and take different physical paths into amplification. Fractional recovery and depletion are unquantified. [STAR Methods, in-press copy](https://guttmanlab.caltech.edu/wp-content/uploads/2025/07/WolinGuo2025.pdf#page=24)

## Remaining source work

The accepted PMC manuscript and author-lab in-press copy agree for the selected handoff. The local probe and PCR sequences, remaining sequence-bearing steps, and the directly delegated splint and Silane procedures are open for review. The specific splint ligation cites Quinodoz et al. (reference 31) and the Silane cleanup cites Shishkin et al. (reference 102). The publisher supplement downloads attempted through PMC were gated. [Splint precedent](https://doi.org/10.1016/j.cell.2021.10.014) · [Silane precedent](https://doi.org/10.1038/nmeth.3313)

## cDNA indexing and size selection

The in-press STAR Methods “Library preparation” section (extracted
lines 2090–2124) and the associated PMC manuscript (JATS lines
333–339) describe Q5 indexing PCR of the Silane-cleaned cDNA,
AMPure XP cleanup, then recovery of the 300–1000 nt cDNA band from
the agarose gel. The private model follows the cDNA through those
steps. The distinct on-bead antibody-tag branch remains at its own PCR
input. Exact indexing oligos, primer landings, and run assignment
remain open.

The cited Shishkin et al. March 2015 RNAtag-Seq protocol, Appendix A,
confirms Silane cleanup as a cDNA workup. Its application there
precedes second-adapter ligation, while SPIDR cleans the second
supernatant after junction-directed depletion. No RNAtag-Seq adapter
or indexing stock was assigned to SPIDR. The splint original and
study-specific supplemental oligo tables remain open. No reads were
sampled.
[Shishkin et al., March 2015 protocol](https://guttmanlab.caltech.edu/wp-content/uploads/2021/07/RNAtagSeq_protocol.pdf)
