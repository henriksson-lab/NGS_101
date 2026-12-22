# m6A-seq / MeRIP-seq — research notes

Defining source: Dominissini et al., 2012, “Topology of the human and mouse m6A RNA methylomes revealed by m6A-seq”, *Nature* 485:201–206, [doi:10.1038/nature11112](https://doi.org/10.1038/nature11112). Closed access (no PMC copy); read from the author-hosted PDF of the published article.

## Sources read

- 🟢 Author-hosted PDF of the published *Nature* article (<https://www.weizmann.ac.il/molgen/Sorek/files/publications/Dominissini_Nature_2012.pdf>, text twin `Dominissini_Nature_2012.pdf.txt`): Results first section (lines 69–79), Methods Summary (lines 768–779), Methods “RNA preparation” and “m6A-seq” (lines 957–980), “Calculation of coverage” (lines 1031–1040). Bounded pass 2026-10-17.
- 🟢 Publisher Supplementary Information PDF (MOESM81): Supplementary Note 1a (line 1225), elution only with excess free m6A nucleoside. The supplement figures and tables do not supply a library oligo table.
- The oligo scraper was run on the source bundle. The article's listed oligos belong to experiments outside the HepG2 library preparation drawn here.
- The [HepG2 IP1](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM908337) and [Input1](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM908341) records are original study submissions. Their extraction descriptions specify mRNA-seq box 1004814. The record titles and article establish the split into antibody IP and matched input. Both extraction fields repeat the same text about antibody capture.
- The [2013 author protocol](https://doi.org/10.1038/nprot.2012.148), Reagents and Steps 26–28, distinguishes box 1004814 from its separate TruSeq option. The [Illumina 1004898 Rev. D kit guide](https://doczz.net/doc/6528633/mrna-sequencing-sample-preparation-guide-topics), kit contents and pp. 18–22, identifies the PE Adapter Oligo Mix 1001782 and PCR Primers 1.0 and 2.0 for box 1004814. The [period Illumina sequence table](https://content.ilabsolutions.com/wp-content/uploads/2013/04/Illumina-adapter-Sequences.pdf#page=10) prints both adapter strands, both PCR orders and the PE Read 1 primer.

## Boundary

🟢 m6A-seq/MeRIP-seq enriches a population of RNA fragments; the modification does not become a barcode or a deterministic base change. As the Results note, fragmentation before IP makes the method blind to single-transcript patterns; peak position is broader than single-nucleotide resolution.

## Step by step (Methods)

1. 🟢 Total RNA (HepG2 or mouse liver PerfectPure kits, 5 Prime; human brain RNA from Biochain) is DNase treated; poly(A)+ RNA is enriched with one round of the GenElute mRNA miniprep kit (Sigma-Aldrich).
2. 🟢 Chemical fragmentation to ~100 nt: 5 min at 94 °C in 10 mM ZnCl2, 10 mM Tris-HCl pH 7; stopped with 0.05 M EDTA, ethanol precipitated, resuspended in H2O. Bioanalyzer fragment range 90–150 nt (“Calculation of coverage”).
3. 🟢 Fragmented RNA (mRNA or total RNA) is incubated 2 h at 4 °C with affinity-purified anti-m6A polyclonal antibody (Synaptic Systems) in IPP buffer (150 mM NaCl, 0.1% NP-40, 10 mM Tris-HCl pH 7.4), then 2 h at 4 °C with protein-A beads (Repligen), and washed extensively. Input control fragments are sequenced alongside.
4. 🟢 Bound RNA is eluted competitively with free N6-methyladenosine (Sigma-Aldrich) in IPP buffer and ethanol precipitated.
5. 🟢 IP and input RNA separately enter Illumina kit box 1004814 after fragmentation. Random primers with SuperScript II yield first-strand cDNA, followed by second-strand synthesis, blunt-end repair and 3′ dA tailing. Adapters ligate through the complementary 3′ dT overhangs.
6. 🟢 Gel selection retains the adapter-ligated DNA. Fifteen cycles of PCR amplify it. The historical guide identifies PE primers 1.0 and 2.0 for this box and specifies cleanup after amplification.
7. 🟢 Sequencing on Illumina GAIIx, 10 pM template per sample for cluster generation, genomic sequencing kit V2. The coverage analysis extends reads to 100 nt from a “sequenced 36-nucleotide stretch”.

The extracted text renders the µ sign as “m”, so quantities (RNA input, antibody, elution concentration) are left out of the model until checked against the rendered PDF.

## Final library and read layout

The selected route starts with poly(A)-selected untreated HepG2 RNA and follows both the antibody IP and its matched input to separate libraries. The period kit orders support an inferred duplex with a P5/Read 1 end and a P7/opposing end. PCR primer 2.0 pairs across the insert-terminal dA and phosphorylated adapter arm. Its first copy carries the reverse complement of the opposing long adapter arm. PE primer 1.0 pairs there, and subsequent copies carry both full PCR primer tails. The displayed Read 1 primer enters the cDNA insert in the reference duplex.

The study records 36 nt per read. Coverage analysis extends alignments to 100 nt in software. The read orientation relative to the starting RNA and any sample-index acquisition are unspecified. The exact stock revision and ordered oligos remain inferred from the kit documentation.

A bounded archive check used GSE37003 runs SRR456551 (IP1) and SRR456555 (Input1). ENA labels both single-end GAIIx, and the sample descriptions give no trimming recipe for the archived FASTQ. Among the first 4,096 reads of each run, all were 36 nt. Neither subset contained an 18-base opposing-adapter motif that distinguishes legacy PE from the later TruSeq option. The 12-base shared motif occurred in 3 IP reads and 16 input reads. The short fragments in this sample do not resolve exact adapter stocks. The sample kit number and the period manufacturer documents support the inferred schematic. [Author deposit](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE37003)

## GenElute selection

The MRN10/MRN70 GenElute Technical Bulletin identifies oligo(dT) polystyrene beads for binding and a separate elution from the filter-retained beads. The workflow draws a short A/T pairing window. Actual tail and bead-oligo lengths remain unassigned. [Sigma GenElute Technical Bulletin](https://www.sigmaaldrich.com/deepweb/assets/sigmaaldrich/product/documents/119/376/mrn10bul.pdf)
