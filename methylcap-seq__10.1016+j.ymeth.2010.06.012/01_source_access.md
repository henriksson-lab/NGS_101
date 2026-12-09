# MethylCap-seq

Brinkman et al. (2010), *Whole-genome DNA methylation profiling using MethylCap-seq*. The author-attributed typeset copy carries the defining DOI and in-press pagination. The journal-paginated version remains to be compared. [Defining in-press copy](https://www.academia.edu/13775069/Whole_genome_DNA_methylation_profiling_using_MethylCap_seq)

## Capture and fractionation

The selected route starts with sonicated genomic DNA. Bead-immobilized His₆–GST–MeCP2 MBD retains a methylation-enriched fragment population. The initial flow-through and early salt washes stay outside the sequencing fractions. The beads then supply three successive eluates, LOW at 500 mM NaCl, MEDIUM at 600 mM and HIGH at 800 mM. After each transfer, the residual beads proceed to the next elution. The assignments describe physical tubes, with sample-specific enrichment and recovery left open.

Each collected eluate is purified independently by QIAquick and supplies up to 10 ng for its own library. The source describes Illumina kit IP-102-1001, gel selection after adapter ligation, PCR enrichment and a separate GAII lane for each fraction. The official ChIP-Seq Sample Preparation Guide 11257047 Rev A gives a historical comparator, while the study-specific adapter/primer sequence and manual revision remain unassigned. [Illumina guide](https://support.illumina.com/content/dam/illumina-support/documents/documentation/system_documentation/cluster_station/11257047_ChIP_Sample_Prep.pdf)

## Historical library follow-up

The defining in-press copy, §3.5, names Illumina IP-102-1001 and the
manufacturer’s recommended procedure. Illumina’s own kit support identifies
guide 11257047 Rev. A. Its pp. 7–9 show phosphorylated blunt end repair,
QIAquick cleanup and Klenow exo-minus 3′ dA tailing ahead of ligation to a
single 3′ T adapter overhang. The private model carries each separately
allocated fraction through the first three stages with revision-level
inference marked. The complete ordered adapter and primer strands remain
unassigned. The study also specifies a 300 bp gel band after ligation, 14 PCR
cycles and a 36-base GAII run in a separate lane per fraction. The model carries each library through those stages independently.
The exact run primers remain open.

The journal-paginated full text could not be opened through the publisher
web reader. The external source bundle records that retrieval failure. The historical
Illumina comparator is cached and has been scraped. The accompanying supplementary material
and exact historical adapter and primer orders remain source-review items.
No public reads were sampled.

The Illumina guide identifies the adapter mix and PCR Primer 1.1/2.1
stocks. Its example uses a smaller gel band and 18 PCR cycles.
The three modeled preparations use the study’s 300 bp band and
14 cycles, and each reports its own 36-base GAII read.
[Historical Illumina guide, pp. 9–12](https://support.illumina.com/content/dam/illumina-support/documents/documentation/system_documentation/cluster_station/11257047_ChIP_Sample_Prep.pdf#page=9)

### Legacy adapter and PCR primer references

The kit guide identifies adapter mix 1000521 and PCR primers
1000537/1000538. The Illumina Genomic DNA list prints the legacy
adapter arms and full primer references. The private workflow checks
the adapter’s paired stem and shows its single 3′ dT overhang against
the dA-tailed DNA. Study-lot identity, occupied PCR sites and the sealed
product remain unresolved.
[Illumina legacy oligos](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsgDNA.htm)

The adapter-ligation panel now pairs the kit-reference stem and the T overhang with a representative dA-tailed duplex and marks the two sealed bonds at that end. The illustrated junction is conditional on the published kit assignment. The historical lot and full indexed PCR geometry remain open.

The Rev. A guide's ligation procedure dilutes the adapter stock, adds it with DNA ligase and buffer, and recovers the ligation product on a MinElute column. The schematic carries this guide-qualified eluate into the study's 300 bp E-Gel selection, then uses the retained kit-reference junction to show the conditional primer 2.1 contact. The study's E-Gel selection comes from its own §3.5. [Illumina guide, pp. 9–10](https://support.illumina.com/content/dam/illumina-support/documents/documentation/system_documentation/cluster_station/11257047_ChIP_Sample_Prep.pdf) [Defining in-press copy, §3.5](https://www.academia.edu/13775069/Whole_genome_DNA_methylation_profiling_using_MethylCap_seq)

## Conditional primer 2.1 binding on the sealed end

The historical IP-102-1001 kit guide identifies primer 1000538 and the
[Illumina Genomic DNA ordering table](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsgDNA.htm)
prints its full sequence. Primer 2.1 pairs across the phosphorylated
adapter arm and the adjacent insert dA in the sealed kit-reference
product. The private page shows this one checked contact separately
for each fraction. Study-lot identity, the opposite site and the
fully occupied PCR product remain unresolved.

### Checkpoint 4040 source follow-up

The defining full-text copy describes Experion library sizing, PicoGreen or Qubit quantification, and a separate library-generation qPCR in section 3.5. The graph allocates analytical material separately for each salt fraction, and the recovered remainder enters that fraction’s GAII lane. Exact assay volumes and study-era native contacts remain open. [Defining article, §3.5](https://www.academia.edu/13775069/Whole_genome_DNA_methylation_profiling_using_MethylCap_seq)

## Sequenced fragment and analysis extension

The DOI-matched in-press copy, §3.5, gives the separate GAII lanes and
the 36-base read. The analysis normalizes using both uniquely and
repetitively mapped reads within each fraction. Eligible unique
alignments are then extended in their mapped direction to 234 bp.
That extension is a computational interval. Neither it nor the gel band
length supplies a sequencing-cycle or primer assignment. The publisher
preview verified journal pagination and capture/fractionation scope.
The final-paginated §3.5 and study-era kit revision remain open.
No reads were sampled.
[Defining in-press copy, §3.5](https://www.academia.edu/13775069/Whole_genome_DNA_methylation_profiling_using_MethylCap_seq) ·
[Publisher preview](https://www.sciencedirect.com/science/article/abs/pii/S1046202310001660)

## Retained workflow in the default view

The default molecular view starts at the washed beads and follows the
500 mM NaCl eluate through its own library and 36-base GAII lane. The
capture and early washes are available in a disclosure. The separately
sequenced 600 mM and 800 mM fractions each have their own view. These
are the standard fractions described in §§3.2 and 3.5. The preliminary
salt-gradient screening did not define those three lane labels.
[DOI-matched defining in-press copy](https://www.academia.edu/13775069/Whole_genome_DNA_methylation_profiling_using_MethylCap_seq)

## Inferred legacy library at both ends

The DOI-matched in-press Methods name Illumina kit IP-102-1001.
The kit guide identifies adapter mix 1000521 and PCR primers 1000537
and 1000538. The corresponding historical Genomic DNA sequence
listing supports a conditional reference for those components.
Primer 2.1 copies from the phosphorylated adapter arm and adjacent
insert dA. Primer 1.1 uses the opposite arm on the resulting
daughter. The reference amplicon is carried through library recovery
and the separate LOW, MEDIUM and HIGH lane allocations. The
sequencing view derives the vendor Read 1 direction on that
amplicon and separately reports the study's 36-base single read.
The final-paginated Methods, exact study lot and native occupancy
remain open. No reads were sampled.
[Illumina IP-102-1001 guide](https://support.illumina.com/content/dam/illumina-support/documents/documentation/system_documentation/cluster_station/11257047_ChIP_Sample_Prep.pdf)
[Illumina Genomic DNA oligo listing](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsgDNA.htm)
