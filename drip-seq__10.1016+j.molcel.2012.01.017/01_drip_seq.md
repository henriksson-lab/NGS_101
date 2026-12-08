# DRIP-seq — DNA:RNA immunoprecipitation sequencing

## Current source scope

- 🟢 Ginno *et al.*, “R-loop formation is a distinctive characteristic of unmethylated human CpG island promoters,” *Molecular Cell* (2012), DOI `10.1016/j.molcel.2012.01.017`. The defining published article was read as PMC3319272 JATS, especially Experimental Procedures, “Genome-wide R-loop profiling using DRIP-seq and DRIVE-seq,” line 113.
- 🟢 The publisher's supplementary PDF **mmc1** is now available in the source bundle. This pass inspected **Figure S5 caption, lines 73–87**. S5A describes an **in-vitro validation**: transcribed R-loop substrate mixed with dsDNA, S9.6 capture on agarose A/G beads, washes and proteinase K/phenol–chloroform recovery. Those validation reagents are not assigned wholesale to genomic DRIP-seq.
- 🟢 The publisher's **mmc2 ZIP** is also available. Its original `molcel_4184_mmc2.xlsx` workbook was inspected **in memory**, without copying source material into the checkout. The sheet identities and first header rows describe all GC-skewed regions, promoters with positive GC skew, and gene ontology classifications, including Hg18 coordinate annotations. This is a limited workbook identity/header check, not a complete cell-by-cell inspection or an accepted source-absence finding.
- The older PMC NIHMS supplement endpoints were gated. That historical route failure does not mean the published supplements are unavailable: the publisher originals above are on disk. Complete mmc1 inspection, including its OCR-bearing page 8, remains deferred. Equivalence of the old PMC package names to individual publisher files is not assumed.

## Defining 2012 chemistry

- 🟢 Total nucleic acids were extracted from Ntera2 cells using SDS/proteinase K at 37 °C, phenol–chloroform and ethanol precipitation.
- 🟢 HindIII, EcoRI, BsrGI, XbaI and SspI fragment the DNA. RNase H pretreatment is a **parallel control**, not an RNA-removal operation applied to the experimental captured population.
- 🟢 Genomic DRIP uses S9.6 immunoprecipitation following the cited MeDIP procedure **without denaturation**. The model represents the cited Weber *et al.* (2005) bead support, washes and recovery as inferred for DRIP.
- The model retains the **RNA:DNA hybrid and displaced DNA through immunoprecipitation**. Capturing a hybrid does not physically remove its RNA component. After sonication, the model records hybrid integrity and RNA fate as unresolved.
- 🟢 The pulled-down material, RNase H control and input DNA were **sonicated, size-selected and ligated to Illumina barcoded adaptors**, then sequenced on **GAIIx and HiSeq**. No numeric size window, adapter geometry, primer assignment or acquired read/index mask is supplied by this model.
- The transition from hybrid-associated material to the DNA library substrate is an explicit unresolved boundary. It does not select an RNA-destruction enzyme, an end-repair/dA-tailing route or a library PCR program. The adaptor-ligation state has unavailable physical end geometry.

## Protocol boundaries and model corrections

The authors' Sanz and Chédin *Nature Protocols* (2019) method, DOI `10.1038/s41596-019-0159-1`, remains a **separate later protocol**. Earlier notes had inspected that method, but the preceding model incorrectly included its end-repair, dA-tailing and PCR steps inside the 2012 graph while describing them as separate in prose. Those imported steps are now removed. The 2019 primer sequences do not establish the 2012 library ends.

The earlier Affymetrix Prep2Seq and single-end assignments were unsupported by the inspected 2012 passage and remain unassigned. The replacement graph also removes the generic 18-base adapters and 26-base insert shell; unspecified molecular regions use role tokens with unknown lengths. A final PCR is not invented merely to reach a familiar Illumina construct.

## Remaining work

- Inspect the complete publisher mmc1 PDF, including OCR-bearing page 8, and determine the exact chemistry-relevant supplementary scope.
- Complete the mmc2 workbook content review if required for a source-disposition decision; the current check covers identity and headers only.
- Resolve any study-specific changes to the cited MeDIP capture and recovery conditions.
- Establish the RNA fate, DNA-end processing, selected adaptor/index identities, any amplification, physical library geometry and sequencing run mask from applicable originals.

This bounded migration changes source ownership and corrects the represented chemistry. It is neither a complete protocol review nor an accepted missing-information audit.

## Restriction cleavage

🟡 The restriction-digestion panel shows one local sequence-defined product
of EcoRI, a named enzyme in the 2012 cocktail. EcoRI cleaves the palindromic
site `GAATTC` between the initial G and A on each strand, generating
a 5′ `AATT` overhang. The drawing represents a duplex end outside the hybrid,
with its flanking sequence and genomic locus unspecified. The panel retains
the distinct RNA:DNA hybrid and displaced DNA. The end is not assumed to be
the substrate for adaptor ligation after sonication.
[NEB restriction enzyme cleavage table](https://www.neb.com/en-us/tools-and-resources/selection-charts/alphabetized-list-of-recognition-specificities)

The Weber et al. (2005) original was located, but its full Methods were
inaccessible through the publisher and indexed copy during this pass.
GSE45530 describes later DRIP-seq experiments (2013, PMID 23868195);
sample identity has not been established for the 2012 libraries.
A subsequent MCF7 implementation names Affymetrix Prep2Seq 79800;
its specific adapter does not establish the reagent used in the original
Ntera2 libraries. No public sequencing reads were inspected.
[Weber et al.](https://www.nature.com/articles/ng1598)
[GSE45530 series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE45530)
[MCF7 implementation](https://doi.org/10.7554/eLife.17548)

The restriction workflow now draws the intact six-base EcoRI recognition duplex
on the extracted substrate as well as the derived cohesive end after cleavage.
The recognition sequence is defined by the restriction enzyme and the locus
remains unspecified. The MeDIP delegate's publisher index still provides its
abstract and supplement list, while the full Methods could not be inspected.
No adapter or read geometry was inferred from the EcoRI window.
[2012 Experimental Procedures](https://pmc.ncbi.nlm.nih.gov/articles/PMC3319272/)
[Weber et al. publisher record](https://www.nature.com/articles/ng1598)

A mirror of the Weber et al. 2005 original includes the MeDIP Methods.
It establishes anti-mouse IgG magnetic bead capture, IP-buffer washes,
proteinase K, and organic extraction followed by precipitation. The
2012 DRIP Methods (PMC3319272 JATS line 113) cites that workflow with
S9.6 substituted and denaturation omitted. The model now follows the
inferred recovery into sonication and size selection. The cited method
ends in MeDIP detection, leaving the 2012 sequencing adapter, DNA-end
processing and RNA fate open.
[Weber et al., mirrored original](https://www.academia.edu/50665225/Chromosome_wide_and_promoter_specific_analyses_identify_sites_of_differential_DNA_methylation_in_normal_and_transformed_human_cells)

The 2013 Ntera2 study refers back to the 2012 preparation and records
a second restriction cocktail. Its Methods (“Genome-wide R-loop
profiling using DRIP-seq”) leaves the earlier Illumina adapter
unassigned. The defining paper points to SRA048940.1. Attempts to
locate preparation metadata through that accession did not resolve
the adapter. The later GSE45530 records have a different publication
association and do not establish the 2012 sample identities.
The graph now tracks co-captured RNA separately at the DNA library
handoff, with physical separation, survival and degradation unresolved.
[2013 study](https://doi.org/10.1101/gr.158436.113) · [Later GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE45530)

### Scope of the supplemental pull-down diagrams

Published Supplementary Figure S5A shows the in vitro S9.6 validation
with input, flow-through, three wash lanes and elution. S5B shows the
MBP–RNaseH1/amylose route used in the separate validation. The selected
genomic DRIP-seq preparation follows the defining genomic Methods.
Its exact bead stock, wash count and downstream adaptor orders remain
open. [Published supplemental Figure S5, p. 8](https://ars.els-cdn.com/content/image/1-s2.0-S1097276512000834-mmc1.pdf#page=8)

The size-selected captured preparation now feeds adaptor ligation directly. The drawing marks DNA as the molecular substrate for adaptor ligation and preserves uncertainty about whether RNA remains in the mixture. The 2012 methods do not establish a separate RNA fraction or a specific RNA-removal step. [Ginno et al., Experimental Procedures](https://pmc.ncbi.nlm.nih.gov/articles/PMC3319272/)

### Original deposited read layouts

The defining NT2 DRIP-seq submission [SRA048940](https://www.ebi.ac.uk/ena/browser/api/xml/SRA048940)
contains distinct DRIP-seq and DRIVE-seq experiments. The experiment
descriptors identify the following DRIP-seq runs as single-end.
The SRA per-read statistics show 41 deposited bases with standard
deviation zero for SRR393964 and 58 with standard deviation zero
for SRR393965. These are run-specific spans. The formal platform field
for SRR393964 says Genome Analyzer II and the run alias says GAIIx.
Instrument cycles, any index acquisition and native adapter geometry
remain unassigned. No read sequences were sampled.
[SRR393964](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR393964&rettype=full&retmode=xml) · [SRR393965](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR393965&rettype=full&retmode=xml)
