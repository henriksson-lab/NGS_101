# DAF-seq — selected published supplementary preparation

[Mapping single-cell diploid chromatin fiber architectures using DAF-seq](https://doi.org/10.1038/s41587-025-02914-3),2025.

This private partial model selects the published SI Supplementary Note's cell-input benchmark, specifically hg38chr3:179229955–179234791. No gene name is assigned. It uses three originals: associated author manuscript PMC13063407 (main150–168/244–250, with selected additional context); final Nature subscription preview and supplement identities; and published MOESM1 SI, Supplementary Note printedpp9–15. The actual recipe/whole primers at physicalPDFp15 and continuationp16 were rendered and inspected. Mandatory scraper pointers were verified there. The published Supplementary Tables workbook and reporting summary were not opened. Three originals were counted before opening, and source investigation stopped; no earlier preprint is authority.

🟢 DAF-seq converts accessible chromatin cytidines to uracil, producing a copyable stencil of protein occupancy. Protected/untreated cytidines remain unconverted. Unlike native-DNA methylase footprinting, the mark can survive amplification as C-to-T changes. Chemical U, PCR-reported T, computational ambiguity recoding and biological interpretation of a footprint are distinct. No perfect conversion, occupancy specificity or genetic-variant accuracy is modeled.

🟢 The published Supplementary Note calls the family SsDddA in its treated-nuclei/PCR discussion; the selected cell-input paragraph abbreviates DddA. The model uses that family identity and leaves WT versus SsDddA5 variant unassigned in this selected paragraph. The associated manuscript states all targeted reactions used WT; that separate version-specific statement is not silently made the published-SI variant assignment.

🟢 The selected source input is100000 permeabilized cells/nuclei. Higher250000/500000/1000000 inputs are benchmark branches, not an automatic new entry. Treat with4µM deaminase25°C10min; add20%SDS stock to5%final. Extract genomic DNA using MonarchSpin gDNA T3010 and quantify using Qubit1×dsDNAHS. Upstream nuclei preparation and the detailed historical extraction-kit fraction recipe remain unassembled in the selected SI route. The model begins with the stated permeabilized input rather than importing author-manuscript lysis defaults.

🟢 Select15–70ng treatedDNA for50µl PCR containing25µl repliQaHiFiToughMix95200 and1.5µl each10µM primer. Whole source orderings:

```
Forward AATCACTATATTTCCATACTACTCA
Reverse TACACCTAATRCAATAACARCCT
```

R is the constrained purine pool A/G, not N. Fixed stretches and both literal R positions are retained in the local Scene and whole-ordering fixtures. This degeneracy compensates for converted-template priming; it does not identify molecules and is not a UMI. Complete converted target populations and both-strand primer landing remain unassembled, so no single exact full amplicon is invented.

🟢 Programme98°C30s;30cycles98°C10s/53°C5s/68°C25s;68°C1min. Purify with MonarchSpinPCR&DNA CleanupT1130. Amplicons go to the historical standard PremiumPCR service from Plasmidsaurus. Its exact adapters, sample indexes, library finishing and run configuration remain unassembled; current service descriptions are not substituted. Qubit aliquots and untransferred DNA stock have separate physical fates.

🟢 The same published Note discusses primer design, source R=A/G choice, enzyme/annealing tests, shorter products and35-versus30-cycle chimera differences. Those validation comparisons do not make every PCR chemistry interchangeable. In particular the associated manuscript's35-cycle LongAmp route, bulk REPLI-G route, targeted ONT benchmarking and custom single-cell BioSkryb PTA are separate preparations outside this selected graph. One method entry can later contain additional branches once their authoritative components are curated.

The final main page returned a subscription preview, not complete Methods. Associated-manuscript observations do not establish full final equivalence. Published SI alone supplies the positive selected molecular preparation above; access to the full final main and detailed historical service remain open targets. No claim that sequence/reaction information is absent has been accepted. The narrow independent review verified the stated SI recipe, original primers and version boundary; it is not a complete source or absence audit.

## Targeted PCR precursor

The published cell-input comparison takes an aliquot of the extracted genomic DNA into targeted PCR. The graph now shows the original DNA duplex with the selected genomic interval and its two flanking regions. The printed primer orderings remain available separately. The binding sites and sequence of each experimental template remain unresolved. [Published paper and Supplementary Note](https://doi.org/10.1038/s41587-025-02914-3)

## Primer-bounded product sent for sequencing

The published Supplementary Note specifies the two PCR primers and sends
the purified host-derived amplicons to the historical PremiumPCR service
(MOESM1, printed pp. 14–15). The model derives the ends of the intended
full-length duplex class from primer incorporation and carries that
class through cleanup to the service input. The variable host-derived
interval stays unassigned. On the forward-oriented strand, each copied
reverse-primer purine corresponds to a C/T class. The drawing leaves
the original genomic primer footprints and any polymerase-dependent
terminal structure unresolved. The historical service's library
chemistry and acquisition remain open. No reads were sampled.

## Paired PCR intervals

The selected extracted genomic DNA now uses paired placeholders for its
unknown sequence. The inferred amplicon carries the paired genomic
interval and primer-derived regions through PCR cleanup. Its service
library ends and exact starting-template contacts remain open.


A reference comparison places the published forward primer at hg38 chr3
179229957–179229981 on the positive strand and an R=G/G reverse-primer
allele at 179234768–179234790 on the negative strand. These are zero-based,
half-open intervals in the UCSC hg38 sequence. The comparison uses the
printed primers and unconverted reference. The DNA entering PCR can have
different U-marking and sequence states, so exact occupancy on the
physical library precursor remains open. PRJNA1203351 includes different
platform routes. The deposit for this numbered benchmark remains
unassigned. [UCSC hg38 interval](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr3;start=179229700;end=179235050)
