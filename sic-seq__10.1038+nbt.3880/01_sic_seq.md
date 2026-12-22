# SiC-seq — hydrogel-retained genomes with droplet barcoding

Lan et al. (2017), *Single-cell genome sequencing at ultra-high-throughput with microfluidic droplet barcoding*, [10.1038/nbt.3880](https://doi.org/10.1038/nbt.3880).

## Source scope

The defining published-version author manuscript was read as
`nbt.3880_PMC5531050.xml.txt`, Results workflow (39–43), Online Methods barcode
emulsions, microgel handling/lysis, tagmentation and barcoding (107–131).
The author-manuscript supplement Figure 1/2 captions were read; the publisher
MOESM21 PDF correction notice identifies the corrected 21 June 2017 revision
(Figure 11a taxonomy display). The molecular workflow does not rely on that
taxonomy panel. Complete rendered-figure review remains deferred. The source-bundle oligo scraper was run and relevant sequences verified.
This is a capped pass, not a complete missing-information audit.

## Physical retention and molecular operations

🟢 Microbial cells are encapsulated in agarose microgels. Following transfer to
aqueous buffer, cell-wall digestion and detergent/protease treatment release
high-molecular-weight genomes while the gel retains them. Washes physically
remove soluble material before tagmentation. The gel is re-encapsulated during
Nextera processing; transposase-associated fragments remain a macromolecular
complex. This is a source-declared qualitative retention mechanism, not a
computed diffusion or perfect genome-retention prediction.

🟢 A separate emulsion amplifies single random 15-base barcode templates.
Tagmented-gel droplets, barcode droplets and PCR reagents are merged. Barcodes
are spliced to genomic fragments via transposase-added handles. After PCR, large
coalesced droplets are **physically removed**, then the remaining emulsion is
broken, DNA column-purified and 200–600-bp products selected with AMPure.
The benchmark reports 150-base single-end MiSeq genomic reads after quality
filtering and a custom
cell-barcode index read. Results (43, 47), Fig. 2e (author-manuscript PDF p. 18),
and Online Methods (131) support a chimeric retained library bounded by the
printed FL127 and FL129 arms. The open diagram follows that molecular class
from the final PCR through physical recovery, size selection and loading.
It models anonymous DNA and uses the mixed benchmark only for the acquisition
description. The benchmark includes yeast and does not assign a yeast-only run.

On the strand starting with FL127, the opposite end is the reverse complement
of FL129. The barcode-facing constant intervals between that end and the
genomic splice are inferred from the printed barcode template and the FL128
and FL129 annealing intervals. The 17-base overlap with the printed custom
index primer is beside the 15-base cell barcode. 🟡 (2026-12-20) FL128 opens with
`nextera.ME_RC + nextera.S7_RC`, so the splice "via complementarity through the PCR
handles added by the transposase" (Results; Online Methods) is drawn with the standard
Nextera S5/S7 mosaic-end adapters of the FC-121-1030 enzyme (inferred vendor parts): the
retained strand reads FL127 (P5+S5), ME, insert, ME complement, S7 complement, then the
FL128-derived bases. With the S7 complement present the printed custom index primer
(28 nt) pairs in full and ends beside the 15-base code. 🔴 The article does not report the
barcode-read cycles or name the Read 1 primer. The barcode identifies a cell.

## Source oligos

🟢 Barcode template:
`GCAGCTGGCGTAATAGCGAGTACAATCTGCTCTGATGCCGCATAGNNNNNNNNNNNNNNNTAAGCCAGCCCCGACACT`.
FL127: `AATGATACGGCGACCACCGAGATCTACACTCGTCGGCAGCGTC`.
FL128: `CTGTCTCTTATACACATCTCCGAGCCCACGAGACGTGTCGGGGCTGGCTTA`.
FL129: `CAAGCAGAAGACGGCATACGAGATCAGCTGGCGTAATAGCG`.
Custom index primer: `GCCCACGAGACGTGTCGGGGCTGGCTTA`.
Canonical Illumina/Nextera regions are imported by the local module.

The source uses Nextera DNA Library Prep **FC-121-1030** for tagmentation, and
Nextera XT **FC-131-1024 NT buffer** later during barcoding. These are distinct
reagent roles, not an interchangeable modern tagmentation kit. Full loaded-end
geometry and outcome classes remain unassigned rather than borrowed from a
similar protocol. The graph begins with source-prepared cell-containing gels;
marine collection and gel fabrication are upstream scope items.

## Lineage and deferred originals

The article explicitly uses the barcode-droplet strategy attributed to Lan et al.
(2016), 10.1038/ncomms11784. Amini/CPT-seq is cited for the transposase-retention
mechanism, not as evidence that nuclei combinatorial indexing is used here.
These are component-scoped links requiring predecessor-source qualification.
Deferred: rendered supplement figures, directly cited barcoding/retention
originals, historical kit design, exact splicing/product/read geometry, other
sample branches and independent review. No sequence or reaction is confirmed
absent. Status remains notes.

## 2026-10-30 public synthetic-community preparation review

The closed two-original pass uses the associated manuscript for Results/workflow, synthetic-community validation and selected Methods, and the corrected publisher SI only for identity/correction notice and Supplementary Fig1 caption. The cell-encapsulation Methods paragraph was partly truncated in the reading output; the aggregate initial encapsulation/cooling/oil-to-aqueous transfer comes from the inspected Results. No uninspected detailed settings or whole-VOR equivalence are claimed. The mandatory bundle scrape returned 10 candidates and the five displayed oligos were checked directly in main text.

The graph exposes source stock and droplet provenance: named Phusion/Platinum/Nextera supplies are molecular preparations with copresent contributing components; component views do not mean physical fractionation or fresh extra doses. Later FL129 is a separate actual addition, not reuse of consumed barcode-factory input. Factory droplet preparation and physical gel/barcode/PCR merger precede chemical barcoding. Genomic gel retention remains qualitative; the old arbitrary 40-base placeholder is replaced by an unknown-length role. Coalesced-droplet removal, analytical aliquots and actual loading/remainder stay separate from computational filtering.

The source reports single-end 150-base MiSeq reads for the synthetic community. The 15-base molecular cell barcode is neither a UMI nor a sample index and does not assign index cycles. Whole occupied libraries, genomic coordinates, kit end chemistry, droplet occupancy/clonality, yield and quantitative retention remain unknown. Eleven source/provenance checks, normal graph gate, build, source guard and pairing pass; this is not a full independent or absence review.

The barcode microscopy branch is an analytical observation reference, not an asserted physical aliquot: the inspected text does not establish its sampling geometry or whether continuing production droplets contacted stain. Those exposures remain unassigned. Bioanalyzer contribution volume is also unassigned. Clonality is a source design intention, not a predicted property of every droplet.

## Initial gel recovery and re-encapsulation

The synthetic-community workflow distinguishes cell–agarose droplet
formation, cooling, bulk-oil removal and the ensuing workup. It shows
both perfluorooctanol passes, the residual-oil solvent extraction and the
aqueous wash series before lysis. Washed genomes then enter newly formed
tagmentation droplets with the source Nextera feed. Tagmentation takes
place in a separate incubation on that preparation. The oil stream is
carried into subsequent droplet handling.
[SiC-seq Methods and Supplementary Figure 1](https://doi.org/10.1038/nbt.3880)

The cited CPT-seq experiments support transposase association with
DNA after tagmentation. That observation supplies the basis for the
qualitative association view. Gel retention, occupied adapter ends and
barcode-splicing product geometry remain distinct open evidence limits.
[CPT-seq Results and Figure 1](https://doi.org/10.1038/ng.3119)
