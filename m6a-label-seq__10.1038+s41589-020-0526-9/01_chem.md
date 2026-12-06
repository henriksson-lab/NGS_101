# m6A-label-seq

Defining article: [A metabolic labeling method detects m6A transcriptome-wide at single base resolution](https://doi.org/10.1038/s41589-020-0526-9).

🟢 Two originals read: the actual published SI31, FigS4 originalPDFpage5/legend207, plus final Nature HTML abstract661 and supplement identities1515–1535. The main is a subscription excerpt and does not expose core Methods. SI32 is labelled Reporting Summary by that main and remains unopened. Mandatory bundle scraper returned686candidates across eight extracted files; its hits are pointers, not proof of core-library oligo identity. No whole production adapter/primer is taken from the validation tables or synthetic-probe RT screens.

The source-positive biochemical workflow is distinct from ordinary antibody m6A-RIP: Se-allyl-l-selenohomocysteine feeds native methionine-adenosyltransferase/SAM metabolism, enabling native RNA methyltransferases to deposit N6-allyladenosine at candidate m6A-generating positions. Anti-a6A enrichment and iodination-induced cyclization allow an altered RT readout. The source does not establish that every native m6A site is quantitatively labelled or recovered.

## Published workflow boundary

🟢 The rendered FigS4 shows metabolically labelled mRNA, fragmentation with some saved as input, a6A-antibody immunoprecipitation, competitive elution witha6ATP(4), then untreatedIP and iodination/cyclization-treatedIP comparison libraries. Both branches undergo RT/library construction and high-throughput sequencing. The figure reports A readout for a6A versusT/C/G opposite cyc-A; this is a source-described readout, not a computed chemical-product or occupancy assertion.

The private model starts with already labelled mRNA. Upstream cell culture, metabolic donor stock doses, extraction and complete intracellular pathways remain unassembled. It retains a saved input portion, unresolved IP residual fraction, and separate untreated/treatedIP comparison routes with unspecified parallel-stock/split allocation; the figure does not establish a physical split recipe or disposal of residual IP material. The model represents an iodination molecular contribution without guessing its exact stock formulation or assigning a new polymerase from the analytical-probe screen. Production RT/library steps stay opaque: full core Methods are needed before assigning precise reagents, oligos, platform or read geometry.

The SI's Table1/2 synthetic probes and their analytical RT/PCR primers, locus-validation Table3 and SELECT Table4 are separate assays. They are not substitutes for sequencing-library oligos. The workflow graph is intentionally private and partial; it supports the positive preparative boundary, not a complete base-by-base library schematic or an absence claim.

## Remaining source need

The [actual final main](https://www.nature.com/articles/s41589-020-0526-9) core Methods are needed for a later pass. Its present response is a subscription preview. Full production chemistry, allocations, indexes and read masks remain unassembled; the uninspected reporting summary and result workbooks are ordinary deferred material, not invented missing disclosure documents.

## Source-backed cyclization example

🟢 Published Figure 5g identifies the QRICH1 site chr3:49057338 and its TGACA motif. Supplementary Table 4 associates the site with NM_017730. The two target-specific SELECT primer segments bracket A1103 in human RefSeq NM_017730.4. The preview shows reference positions 1094–1112 with the selected a6A at that site before cyclization and cyc-A after cyclization, following the source-described transformation in Supplementary Figure 4. The remaining transcript and fragment endpoints are unspecified. This selected molecule illustrates the conversion without estimating yield. [Figure 5](https://www.nature.com/articles/s41589-020-0526-9/figures/5), [RefSeq NM_017730.4](https://www.ncbi.nlm.nih.gov/nuccore/NM_017730.4)

The site example gives the model a visible sequence-bearing reaction. Publication remains pending the core production Methods and the library construction and read details they may delegate.

The authors’ later detailed protocol distinguishes first-strand synthesis from
the subsequent NEBNext Ultra II Directional RNA library preparation. It names
RevertAid for the input/IP preparation and HIV reverse transcriptase for the
cyclized preparation. These are documented for the later protocol. Applicability
to the defining study’s exact enzyme and library kit choices remains open. The
private graph now represents the first-strand cDNA separately from the downstream
library steps named in the defining supplement.
[Detailed protocol, step 11](https://pmc.ncbi.nlm.nih.gov/articles/PMC8760545/)


The published comparison figure now appears through both sequencing submissions in the private preview. The matched treated record establishes its HiSeq X Ten platform. The later authors’ protocol remains a separate source, and its library details do not close the defining study’s production Methods gap.

The later STAR Protocols paper specifies a directional NEBNext E7760/E7765
library workflow with a first-strand substitution. This is a comparator for
the native-RNA readout. Its orders have not been assigned to the original
2020 libraries. [Published follow-on protocol](https://www.sciencedirect.com/science/article/pii/S2666166721008029)
