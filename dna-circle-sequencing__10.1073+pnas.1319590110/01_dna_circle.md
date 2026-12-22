# DNA circle sequencing

Lou, Hussmann, McBee et al. (2013), **High-throughput DNA sequencing errors are reduced by orders of magnitude using circle sequencing**, PNAS110,19872–19877. [Defining original](https://doi.org/10.1073/pnas.1319590110). This is DNA circle sequencing, distinct from RNA CirSeq and from vector-cloning CypherSeq.

The defining published article was retrieved from the [UC repository](https://escholarship.org/content/qt3gt268r9/qt3gt268r9_noSplash_fda4f316e06527ded407567209a30186.pdf). Its printed title, DOI and3December2013issue identify the final original. Repository upload/index dates do not change the publication version. Standard ePMC returned500, official PMCCloud supplied no usable original, and the exact supplement index printed in the article returned403. The available final main, not a later revamp or an upstream drawing, supplies this partial preparation.

One original inspected: Results128–177/215–260 and MaterialsMethods499–513, including Fig1B caption. Mandatory oligo scraper after retrieval returned0sequences/0sequence-positive files. That does not establish oligo absence; exact primer and detailed reaction information remain unresolved behind the unread SI. Other results, SI and linked material were not audited.

🟢 Selected source input is S288Cyeast genomicDNA, sheared and selected as a narrow nominal150bp slice from1.5percentlow-melting agarose. Actual sequence/cut coordinates and a perfect gel cutoff are not assigned. Source DNA is phosphorylated and denatured; both original strand populations and any remaining classes stay in the preparation. CircLigaseIIssDNAligase circularizes material at printed300ng/approximately3pmol per20µlreaction. These source quantities are not a predicted count/yield of closed single-strand circles. The exact ends, buffer, times and product population are unassembled.

🟢 Exonuclease processes uncircularizedDNA. Its identity and end specificity are not supplied by the inspected main. The graph retains circular/uncut populations, hydrolysis products and reagents; it does not invent an intervening bead cleanup. Exonuclease-resistant random primers are annealed with variable circle amounts. Their length and resistance chemistry are unassigned: they are not silently called hexamers or phosphorothioate primers.

🟢 Phi29 with dNTPs/BSA/inorganicpyrophosphatase performs strand displacement. Main explicitly says random primers also bind new single-strand products, producing double-stranded tandem-copy material. Original templates, partly copied substrates, primers and all reaction remnants remain in the graph mixture. No exact copy number or strand distribution is predicted.

The selected MaterialsMethods mixture includes UDG and formamidopyrimidine-DNAglycosylase(Fpg) during RCA. Earlier/no-enzyme and conventional-MiSeq treatment comparisons are separate experiments. Results discuss base excision and speculate that damaged templates cease serving as Phi29 substrates. These enzymes are not modeled as faithful U→C or damaged-base restoration, and their actual abasic/end/product inventory and yield remain unresolved. Native lesion chemistry is distinct from the base eventually called by sequencing.

The circle preparation precedes ordinary sequencing-library construction. The main supports MiSeq2×150 and2×250reads, but its exact downstream workup, adapter/junction chemistry, sample indexes and read-primer layout require the SI. The graph therefore ends through an explicitly unassembled library boundary. The sentence that “barcoded samples” were prepared using Schmitt2012 describes the comparison arm; it does not authorize importing the Duplex Sequencing constructor into this circle route or treating molecule barcodes as Illumina sample indexes.

`selected_reference()` reuses the neutral existing single-strand closure/RCA geometry with explicit caller-provided DNA, primer, traversal count and both end flags. It checks a unique exact primer site and derives a selected ideal traversal. Its returned local reference and rendered segments default to inferred. It is not an actual S288Ctemplate, published primer, observed repeat count, random-primer efficiency prediction or validation of polymerase/error statistics. It is not inserted into the source specimen graph.

No numerical error rate, independent-copy statistical guarantee or perfect damage removal is asserted by the model. Published2014comment/reply identities surfaced during discovery—[Schmitt et al.](https://doi.org/10.1073/pnas.1400941111) and [reply](https://doi.org/10.1073/pnas.1402606111)—but their originals remain uninspected. They are recorded as follow-up material, not silently adjudicated or called chemical publication errors.

The earlier gap list is superseded by the section on the published SI below.

## Strand topology review, 3 December 2026

The graph now represents both original phosphorylated strand classes as co-present after denaturation. Both feed circularization, with residual material accounted for. The amplification output illustrates selected single-stranded and secondary-primed duplex tandem copies. Displayed repeat lengths and counts are symbolic. The nucleotide input is distinct from the reaction buffer.

## Yeast sequencing handoff

The original S288C workflow reports paired-end MiSeq sequencing of libraries
prepared from the tandem-copy reaction. The model records the two acquired
read roles separately from library conversion. The Discussion reports both
2 × 150 and 2 × 250 bp configurations, with the run assignment for the
modeled preparation still open. The linked SI Materials and Methods remains
inaccessible through the publisher supplement index used in this review.
[Published article](https://escholarship.org/uc/item/3gt268r9)

## Random shearing of the copied DNA

Figure 1B and Results explain that tandem-copy products are randomly
sheared before library construction. Reads from opposite fragment
ends can start at different phases of the repeat. The model preserves
the tandem-copy interval through a representative fragmentation step
and into the sequencing library. The displayed cut positions and
repeat lengths are symbolic, and the original downstream adapter
and primer assignments remain open. The canonical PMC attachment
still presents a browser challenge, the publisher supplement route
returns HTTP 403, and PMC Cloud lists no archived object for this
PMCID. No reads were sampled.
[Published article](https://escholarship.org/content/qt3gt268r9/qt3gt268r9_noSplash_fda4f316e06527ded407567209a30186.pdf#page=5) ·
[Supplementary Methods attachment](https://pmc.ncbi.nlm.nih.gov/articles/instance/3856802/bin/1319590110_pnas.201319590SI.pdf)

## Supplement retrieval retry, 21 December 2026

The PMC Cloud bucket has no object for PMC3856802, and the Europe PMC
supplementary-file route returned no archive. The PNAS supplement index
returns HTTP 403. The SI Materials and Methods are still needed for the
library workup, adapters and read layout. The protocol stays disabled.
[PMC supplement attachment](https://pmc.ncbi.nlm.nih.gov/articles/instance/3856802/bin/1319590110_pnas.201319590SI.pdf)

## Published Supporting Information read, 22 December 2026

The user supplied the published PNAS SI (`user_dna_circ_seq_pnas.201319590si.pdf`, 14 pp.).
SI Materials and Methods, *Circle-Sequencing Biochemical Protocol* (reagents A1–A29,
equipment B1–B6, procedure steps 1–20) and the computational workflow on pp. 1–3 were read.
The oligo scraper found no study-specific oligo sequences; the SI prints none.

🟢 The SI fills the wet-lab gaps of the main text:

- Genomic DNA in TE is sheared to 150 bp on a Covaris S220 and a 150 bp slice is cut from a 1.5% low-melting agarose gel (steps 1–3).
- T4 PNK with ATP phosphorylates the fragments; MinElute cleanup; denaturation at 95 °C with a snap freeze in liquid nitrogen (steps 4–7).
- CircLigase II with MnCl2 at 60 °C overnight, plus a second enzyme addition; Exonuclease I and Exonuclease III remove linear DNA; MinElute cleanup (steps 8–11).
- Thermo SO181 exo-resistant random primers are annealed. Phi29 RCA runs with BSA, dNTPs, inorganic pyrophosphatase, UDG and Fpg, followed by ethanol precipitation (steps 12–14).
- Library: RCA product sheared to 1,500 bp and MinElute-purified. Adaptor ligation is done "as suggested by manufacturer (EX. TruSeq)", followed by 0.6× Ampure XP selection. KAPA HiFi PCR with P5 and P7 PCR primers runs for 10 cycles, then a 0.6× Ampure selection (or 1.5 kb gel extraction). Libraries are for MiSeq 2 × 250 (steps 15–20).

🟡 The SI says the library is "standard Illumina MiSeq library preparation". The only changes are the shearing of RCA products and the final purification. Under the 2026-12-20 standard-chemistry rule, the model draws these parts, marked inferred: TruSeq end repair, dA tailing, the single-index TruSeq Y-adapter, the P5/P7 PCR primers and the TruSeq Read 1/Read 2 primers. The SI premature-adapter filter uses the shared TruSeq read-through prefix AGATCGGAAGAGC and describes an index between the Read 2 site and P7. Both agree with that adapter. The per-sample index sequences and the index-read programme are not reported and are left unassigned.

The SI protocol targets 2 × 250 reads; the main text also reports 2 × 150 runs. The readout shows the SI configuration.

The Schmitt et al. 2012 clause in the main Methods concerns the barcoded comparison samples, not this route. It is not imported.
