# DLO Hi-C

Lin et al.2018, *Digestion-ligation-only Hi-C is an efficient and cost-effective method for chromosome conformation capture*, DOI10.1038/s41588-018-0111-2.

## Originals inspected

🟢 Published SupplementaryInformation MOESM1, DOI/title checked: FigS1–5 captions, Table1 originalp11 and FigS2 originalp3 rendered, Table2 timeline. Mandatory scraper found15 candidates; image inspection was necessary for the FigureS2 adapters/primers. The exact publisher mainHTML was fetched, but contains abstract/figurepreview rather than fullMethods; it establishes identity without complete recipe coverage. Operational coverage below comes from the published SI. ReportingSummary MOESM2 fetched but not chemically read. No upstream drawn page used.

## Chemistry and source branch

🟢 Selected original K562/HindIII branch: EGS/formaldehyde double crosslinking, HindIII digestion/half-linker ligation with T7DNA ligase, centrifugation retaining linker-bearing chromatin pellet and excluding excess linker, in-gel T4DNA ligase proximity ligation, reverse-crosslinking/DNA purification, MmeI digestion, nativePAGE recovery of approximately80bp contact products, Illumina adapter ligation and libraryPCR. The in-situ/MseI branch has a different linker, phosphorylation operation and timings; it is not silently imported.

🟢 Table1 K562 HindIII half-linkerA: `5'-p-GATAGCTCAAGAACTCCGAC-3'` and `5'-p-AGCTGTCGGAGTTCTTGAGCTATC-3'`; B: `5'-p-CTTAGCTCAAGAACTCCGAC-3'` and `5'-p-AGCTGTCGGAGTTCTTGAGCTAAG-3'`. Table1 describes T4PNK phosphorylation then95°C5min and cooling5°C/min to25°C. Model sequences are these actualK562 rows; THP1 rows differ. Paired strands retain5′phosphate. HindIII-facing AGCT is a5′overhang. The remaining half-linker end enables subsequent linker-linker joining, not arbitrary genomic assembly.

🟢 FigureS2 presents a40bp full-linker core between two20bp genomic tags, with MmeI-derived staggered ends. Its Illumina adapters have **two-base3′NN overhangs** and5′OH ends. These must not become standardA-tailed/Y-adapter geometry merely because primer sequences resemble Illumina. FigureS2 primer2 contains a sample-index window without an assigned length/member; the exact source fixed flanks are retained, full geometry remains unassembled. The graph does not invent a barcode sequence.

## Physical fates and readout

🟡 Source selected contact class is distinct from the mixture of unligated, homotypic/heterotypic-linker, random-ligation and unreacted material. Digestion creates actual shorter DNA and remnant fragments; only the following sourcePAGE/cleanup physically separates them. Linker-class classification and computational removal of linker/mapping-tail adjustments do not alter DNA. A QC assay consumes its own aliquot, not the entire production library. Exact A/B batch allocation/mixing timing is unassembled because the full mainMethods were not obtained; the graph leaves this operation opaque rather than supplying a chosen pooling design. Cost-table SE100/SE150 comparisons do not establish a particular experimental run. Exact acquisition/primer landing and downstream complete product geometry remain unreviewed.

## Scope and linked originals

This is a private incomplete source-owned graph, not a finished schematic or accepted missing-information audit. Source-specific end/ligation/PCR/read geometry remains incomplete. No automatic inheritance from Hi-C or ChIA-PET is claimed; directly cited component predecessors require exact scope/version review. Full mainMethods, source-owned supplemental adapter/primer member assignments and directly cited original reagent details remain explicit follow-up targets; no disclosure is declared absent.

## Bounded unlinked-page adjudication (2026-10-30, batch25)

The bounded pass adds source-positive EGS/formaldehyde molecular contributions without assigning unread main doses or packaging. Published SI FigS2 (actual p3) adapter1 and adapter2 are computed duplexes using their source-matching canonical fixed arms, two-base 3′ NN cohesive ends and 5′/3′ OH annotations. The NN is a degenerate cohesive-end ordering, not a sample barcode. Adapter components are produced from the actual aggregate source inventory, with no premix factory or fresh duplicate dose asserted. Their local known geometry does not assemble an occupied genomic contact library. FigS2 primer1 is the whole 58-nt source ordering; primer2 has P7, an unassigned-width/member sample index and the source literal tail ending GATC. That tail is represented as canonical TRUSEQ_READ2 minus its final T strictly to match the printed source, without claiming a publication error or silently completing it. PCR catalyst/nucleotide/buffer and actual primer classes derive from the aggregate source supplies; kit identity/doses and packaging remain unresolved. Original input half-linkers still preserve whole source orders and phosphorylation. A/B allocation, whole first-copy/contact assembly, full main Methods and experimental read geometry remain required in the unchanged uncovered `pending` item. No public page or source-absence conclusion.

## Local Figure S2 PCR footprints

The source Figure S2 shows an A/A contact linker between two genomic tags,
two cohesive-end adapter bodies and both PCR primer families. An inferred
productive opposite-adapter orientation supports a 33-base footprint for
each primer. Primer 1 carries a P5 tail. The primer 2 reagent includes P7
and its symbolic index. Its drawn footprint ends at the published GATC.

This view shows local base pairing. The figures leave the first-copy
strand continuity and any additional end processing open. The 5′ OH ends
and two-base adapter overhangs remain in the adapter inventory drawing.
The full defining Methods remain unavailable through the publisher preview.
[Defining article and Supplementary Figure S2](https://doi.org/10.1038/s41588-018-0111-2)


## Figure S2a contact fragment, 2026-12-04

The rendered original Figure S2a (published Supplementary Information p. 3) shows the A/A 40-bp linker between two genomic tags. The representative MmeI product now carries the visible AGCT boundary tracts, the central half-linker junction, 5′ phosphates and opposite two-base 3′ overhangs through native PAGE into the adapter-ligation precursor. Each stagger is represented by unknown bases, and the drawing shows the published A/A example among the actual fragment classes. The matching adapter members and strand-sealed junctions remain open. No reads were sampled. [Published Supplementary Information](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41588-018-0111-2/MediaObjects/41588_2018_111_MOESM1_ESM.pdf)

Published Supplementary Table 2 places reverse crosslinking and
DNA purification before MmeI digestion. The selected K562 graph now
types reverse crosslinking as deproteinization and carries its mixture
into the separate DNA cleanup. Exact conditions and retained companion
species remain open.
[Published Supplementary Information, Table 2](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41588-018-0111-2/MediaObjects/41588_2018_111_MOESM1_ESM.pdf)

## Final-library restriction quality control

Published Supplementary Table 6 identifies restriction digestion of the final library as the DLO Hi-C analytical QC step. The private graph separates the digested analytical aliquot from the library carried forward to sequencing. The enzyme identity, cut products and placement relative to sequencing are unresolved in this table. [Published article and supplements](https://www.nature.com/articles/s41588-018-0111-2).

The selected K562 deposit describes separate chromatin aliquots for the
two half-linker ligations, followed by mixing for in-gel proximity ligation.
Supplementary Figure 3 shows centrifugation to remove excess linkers.
The exact relative order of centrifugation and mixing remains open. GEO
identifies Illumina HiSeq 2000 and links SRX2336880, whose exact run
settings remain unverified.
[K562 source sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2386378)

## Separate pellet recovery and adapter-library handoff

Published article excerpts alongside Figure 2 resolve the earlier ordering
question. Excess linker is removed from each tube by centrifugation before
the two recovered pellets are resuspended and combined for in-gel ligation.
The library construction excerpt places T4 DNA ligase adapter attachment,
AMPure cleanup and PreCR repair in sequence before library PCR. The graph
now carries the retained DNA through those steps. The early readout leads
into this pathway from the PAGE-recovered contact fragments.

Figure 2b identifies ClaI and HindIII in the separate analytical digest.
The assay remains folded and its treated material stays outside sequencing.
The partial article excerpts leave the complete Methods, sealed adapter
junctions, occupied primers and actual acquisition mask open. No reads
were sampled. [Published Figure 2 and article excerpts](https://www.researchgate.net/figure/the-early-quality-control-step-in-the-DLO-Hi-C-method-a-Digested-chromatin-was_fig2_324781678)

## Original K562 archived read lengths

The selected HindIII sample GSM2386378 identifies Illumina HiSeq 2000.
The matching SRA experiment SRX2336880 has four paired runs. Both mates
are 125 bases in SRR5005048, SRR5005049 and SRR5005050, and 150 bases in
SRR5005051. The spot count of the last run matches the K562-HindIII entry
in the authors' 2020 retrospective analysis. That analysis uses Read 1
to classify the linker and identify both genomic tags. The archive
preserves the opposite mate. Native sequencing-primer landing, index
cycles and the complete ordered library geometry remain open. No reads
were sampled.
[K562 GEO sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2386378) · [Matched SRA experiment](https://www.ncbi.nlm.nih.gov/sra/SRX2336880) · [Retrospective analysis, Table 1 and §3](https://doi.org/10.3390/genes11030289)

## Conditional individual seals at the MmeI tag ends

The original Supplementary Figure 2 panels a and b draw the tag's
5′ phosphates and the adapters' 5′ hydroxyls. For a complementary
member of the adapter pair, the adapter 3′ hydroxyl can join to
the tag 5′ phosphate at each end. The opposing tag-to-adapter
joins are drawn open in that reference. The source does not establish
their native occupancy or complete molecular continuity after PreCR
and amplification. [Published article and Supplementary Figure 2](https://www.nature.com/articles/s41588-018-0111-2)

## Published article check, 21 December 2026

Europe PMC lists no PMC full text for this article (PMID 29700467). The
cached publisher page is a subscription preview. The published
Supplementary Information does not replace the defining Methods. The
protocol stays disabled until the main article has been obtained and read.
[Published article](https://doi.org/10.1038/s41588-018-0111-2)
