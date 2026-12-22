# DAF-seq — selected published supplementary preparation

[Mapping single-cell diploid chromatin fiber architectures using DAF-seq](https://doi.org/10.1038/s41587-025-02914-3),2025.

This model selects the published SI Supplementary Note's cell-input benchmark, specifically hg38chr3:179229955–179234791. No gene name is assigned. It uses the published final article (version of record PDF, Methods), the published MOESM1 SI (Supplementary Note printed pp. 9–15; physical PDF pp. 15–16 inspected for the recipe and whole primers) and the published Supplementary Tables workbook. The published Supplementary Tables workbook (MOESM3) was read on 2026-12-20 (see the review section below). No earlier preprint is authority.

🟢 DAF-seq converts accessible chromatin cytidines to uracil, producing a copyable stencil of protein occupancy. Protected/untreated cytidines remain unconverted. Unlike native-DNA methylase footprinting, the mark can survive amplification as C-to-T changes. Chemical U, PCR-reported T, computational ambiguity recoding and biological interpretation of a footprint are distinct. No perfect conversion, occupancy specificity or genetic-variant accuracy is modeled.

🟢 The published Supplementary Note calls the family SsDddA in its treated-nuclei/PCR discussion; the selected cell-input paragraph abbreviates DddA. The published Methods ("DddA reactions") state that all targeted DAF-seq reactions used SsDddA WT. The cell-input benchmark is a targeted reaction, so the model labels the enzyme WT, with that scope.

🟢 The selected source input is100000 permeabilized cells/nuclei. Higher250000/500000/1000000 inputs are benchmark branches, not an automatic new entry. Treat with4µM deaminase25°C10min; add20%SDS stock to5%final. Extract genomic DNA using MonarchSpin gDNA T3010 and quantify using Qubit1×dsDNAHS. Upstream nuclei preparation and the detailed historical extraction-kit fraction recipe remain unassembled in the selected SI route. The model begins with the stated permeabilized input rather than importing the published Methods' cell-line permeabilization or tissue lysis recipes, which the SI benchmark does not assign.

🟢 Select15–70ng treatedDNA for50µl PCR containing25µl repliQaHiFiToughMix95200 and1.5µl each10µM primer. Whole source orderings:

```
Forward AATCACTATATTTCCATACTACTCA
Reverse TACACCTAATRCAATAACARCCT
```

R is the constrained purine pool A/G, not N. Fixed stretches and both literal R positions are retained in the local Scene and whole-ordering fixtures. This degeneracy compensates for converted-template priming; it does not identify molecules and is not a UMI. Complete converted target populations and both-strand primer landing remain unassembled, so no single exact full amplicon is invented.

🟢 Programme98°C30s;30cycles98°C10s/53°C5s/68°C25s;68°C1min. Purify with MonarchSpinPCR&DNA CleanupT1130. Amplicons go to the historical standard PremiumPCR service from Plasmidsaurus. Its exact adapters, sample indexes, library finishing and run configuration remain unassembled; current service descriptions are not substituted. Qubit aliquots and untransferred DNA stock have separate physical fates.

🟢 The same published Note discusses primer design, source R=A/G choice, enzyme/annealing tests, shorter products and35-versus30-cycle chimera differences. Those validation comparisons do not make every PCR chemistry interchangeable. In particular the published Methods' 35-cycle LongAmp route, bulk REPLI-G route, targeted ONT benchmarking and custom single-cell BioSkryb PTA are separate preparations outside this selected graph. One method entry can later contain additional branches once their authoritative components are curated.

The final published Methods were read from the version-of-record PDF (2026-12-20). The published SI supplies the selected molecular preparation above; the service's library chemistry remains open. No claim that sequence/reaction information is absent has been accepted. The narrow independent review verified the stated SI recipe, original primers and version boundary; it is not a complete source or absence audit.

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

## Source review, 2026-12-20 (hold discharged)

The earlier hold named three open items. Their disposition:

- 🟢 **Final main Methods.** The published version-of-record PDF was retrieved
  through institutional access on 2026-12-20. Methods "Nuclei isolation",
  "DddA reactions", "PCR amplification of SsDddA-treated gDNA" and "Library
  preparation and sequencing" were read. They agree with the SI benchmark on
  SsDddA WT (all targeted reactions), 4 µM, 25 °C, 10 min, 20% SDS to 5% final,
  T3010 extraction and Qubit 1× dsDNA HS quantification. 🔴 The deamination buffer
  for targeted reactions is not given (Buffer C is stated only for the bulk WGA
  route). The Methods' LongAmp 35-cycle PCR, T1030 cleanup and SMRTbell/Revio
  library are the main targeted route. They are a different preparation from the
  SI cell-input benchmark, which uses repliQa, 30 cycles, T1130 and the
  Plasmidsaurus service. The model does not merge the two.
- 🟢 **Supplementary Tables workbook (MOESM3).** All twelve sheets were opened.
  Tables 8 and 9 list target primers and PCR programs for NAPA, WASF1, UBA1,
  SLC39A4, COLO Reg2, NDP, TCL1A and C1–C5. None is the chr3 benchmark target, and
  no row changes the benchmark recipe. The other sheets are analysis tables. The
  scraper's workbook hits are these primers; its MOESM1 long hits are the SsDddA WT
  and SsDddA5 coding sequences (SI p. 16), not library oligos.
- 🔴 **Service finish.** The SI names only the "standard Premium PCR service from
  Plasmidsaurus". Neither the SI nor the published Methods give the service's platform,
  adapters, indexes or run settings. The page shows this as one explicitly
  unresolved service step rather than inventing chemistry. No raw reads were
  sampled; the PRJNA1203351 deposit assigns no accession to this benchmark.

The early workflow states draw the chr3 target with the two primer sites taken
from the unconverted hg38 reference (🟡 inferred; individual molecules can differ
by variants or deamination) and a placeholder interior.
