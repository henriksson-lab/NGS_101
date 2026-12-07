# m6A-seq / MeRIP-seq — research notes

Defining source: Dominissini et al., 2012, “Topology of the human and mouse m6A RNA methylomes revealed by m6A-seq”, *Nature* 485:201–206, [doi:10.1038/nature11112](https://doi.org/10.1038/nature11112). Closed access (no PMC copy); read from the author-hosted PDF of the published article.

## Sources read

- 🟢 Author-hosted PDF of the published *Nature* article (<https://www.weizmann.ac.il/molgen/Sorek/files/publications/Dominissini_Nature_2012.pdf>, text twin `Dominissini_Nature_2012.pdf.txt`): Results first section (lines 69–79), Methods Summary (lines 768–779), Methods “RNA preparation” and “m6A-seq” (lines 957–980), “Calculation of coverage” (lines 1031–1040). Bounded pass 2026-10-17.
- 🟢 Publisher Supplementary Information PDF (MOESM81): Supplementary Note 1a (line 1225), elution only with excess free m6A nucleoside. The supplement figures and tables do not supply a library oligo table.
- Oligo scraper run on both texts: the only hits are the METTL3 siRNA and the biotinylated RSV RNA-affinity baits (Methods lines 978–991), neither of which is part of the library.

## Boundary

🟢 m6A-seq/MeRIP-seq enriches a population of RNA fragments; the modification does not become a barcode or a deterministic base change. As the Results note, fragmentation before IP makes the method blind to single-transcript patterns; peak position is broader than single-nucleotide resolution.

## Step by step (Methods)

1. 🟢 Total RNA (HepG2 or mouse liver PerfectPure kits, 5 Prime; human brain RNA from Biochain) is DNase treated; poly(A)+ RNA is enriched with one round of the GenElute mRNA miniprep kit (Sigma-Aldrich).
2. 🟢 Chemical fragmentation to ~100 nt: 5 min at 94 °C in 10 mM ZnCl2, 10 mM Tris-HCl pH 7; stopped with 0.05 M EDTA, ethanol precipitated, resuspended in H2O. Bioanalyzer fragment range 90–150 nt (“Calculation of coverage”).
3. 🟢 Fragmented RNA (mRNA or total RNA) is incubated 2 h at 4 °C with affinity-purified anti-m6A polyclonal antibody (Synaptic Systems) in IPP buffer (150 mM NaCl, 0.1% NP-40, 10 mM Tris-HCl pH 7.4), then 2 h at 4 °C with protein-A beads (Repligen), and washed extensively. Input control fragments are sequenced alongside.
4. 🟢 Bound RNA is eluted competitively with free N6-methyladenosine (Sigma-Aldrich) in IPP buffer and ethanol precipitated.
5. 🟢 IP and input RNA are used “for library generation with mRNA sequencing kit (Illumina)”.
6. 🟢 Sequencing on Illumina GAIIx, 10 pM template per sample for cluster generation, genomic sequencing kit V2. The coverage analysis extends reads to 100 nt from a “sequenced 36-nucleotide stretch”.

The extracted text renders the µ sign as “m”, so quantities (RNA input, antibody, elution concentration) are left out of the model until checked against the rendered PDF.

## Final library and read layout

🔴 The Methods give no kit catalogue number and no reverse-transcription primer, adapter or PCR oligo sequence. The model shows conditional cDNA preparation and retains role tokens for the final library ends. A 2026-10-17 model correction removed the dual-indexed TruSeq shell and 2 × 50 reads drawn earlier: neither the source nor a kit original supports them.

🟡 Read 1 is 36 nt (from the coverage Methods). A second read is not described, and the read's orientation relative to the RNA is not stated. Sample indexing is not described (“10 pM template per sample”).

## Open questions

- 🔴 The exact 2012 Illumina mRNA sequencing kit generation, its library steps (the kit normally includes its own fragmentation, which the Methods do not discuss for pre-fragmented IP RNA) and its adapter/primer sequences.
- The later author protocol, [Dominissini et al. 2013](https://doi.org/10.1038/nprot.2012.148), describes a detailed implementation. It is a later protocol and should not silently determine the 2012 library construct.
- RNA input, antibody amount and m6A elution concentration need checking against the rendered PDF.

## GenElute and historical Illumina source follow-up

The defining “RNA preparation” section names one round of Sigma GenElute selection before fragmentation. The MRN10/MRN70 GenElute Technical Bulletin, Product Description and Procedure, identifies oligo(dT) polystyrene beads for binding and a separate elution from the filter-retained beads. The workflow now shows a short A/T pairing window on the mammalian polyadenylated RNA route, followed by elution. Actual tail and bead-oligo lengths remain unassigned. [Sigma GenElute Technical Bulletin](https://www.sigmaaldrich.com/deepweb/assets/sigmaaldrich/product/documents/119/376/mrn10bul.pdf)

The Illumina historical expression guide describes mRNA-Seq kit RS-100-0801 as a Genome Analyzer-compatible option with random-primed cDNA construction, adaptor ligation, size selection, and PCR. The 2012 article identifies its Illumina library kit only by family name. The separately named V2 kit is the sequencing reagent kit, so it does not resolve the library kit member. The publisher preview of the 2013 companion did not provide its complete library methods. Historical library oligo assignments remain open. No public reads were examined. [Illumina historical guide](https://www.illumina.com/content/dam/illumina-marketing/documents/products/guides/2009_product_guide_gene_expression_analysis.pdf#page=5) · [2013 companion](https://doi.org/10.1038/nprot.2012.148)

## Conditional cDNA preparation from the period kit guide

The authors’ 2013 companion lists Illumina mRNA-seq box part 1004814
and, separately, a TruSeq option. Steps 26–27 start with fragmented
input and IP RNA and describe random-primer first-strand synthesis
with SuperScript II. The period Illumina guide 1004898 Rev. D lists
the same mRNA-seq box part and gives RNase H and DNA polymerase I
for second-strand synthesis, followed by blunting and dA tailing.
The public schematic shows those reference stages on both branches,
beginning with the already selected and fragmented RNA. The defining
2012 study does not identify a kit revision or establish the
sample-specific adapter and PCR orders. The final adapter and
sequencing contacts remain unresolved.
[2013 companion protocol](https://doi.org/10.1038/nprot.2012.148)
· [Illumina 1004898 Rev. D mirror](https://doczz.net/doc/6528633/mrna-sequencing-sample-preparation-guide-topics)

## Conditional adapter ligation and library enrichment

The period Illumina mRNA sequencing guide 1004898 Rev. D, pp. 18–22,
pairs a single adapter 3′ dT overhang with each dA-tailed cDNA end.
It follows ligation with column cleanup, gel recovery, amplification
with PE primers 1.0 and 2.0, and a final PCR purification. The input
and IP workflows now show these reference operations separately.
The original paper names the kit family. The actual study kit
revision, adapter mix, and PCR and sequencing contacts remain open.
[Published study](https://doi.org/10.1038/nature11112) · [Period Illumina guide](https://doczz.net/doc/6528633/mrna-sequencing-sample-preparation-guide-topics)

### Conditional legacy PE primer contact

The historical mRNA preparation guide names PE Adapter Oligo Mix and PE
PCR Primers 1.0 and 2.0. The period Illumina sequence table gives both
adapter strands and primer orders. On the inferred ligated cDNA, Primer
2.0 pairs across the terminal insert dA and the 5′-phosphorylated adapter
arm. Extension from that checked contact produces a representative first
daughter. The other end and exact study primer stock remain unassigned.
Public reads were not sampled while exact procedural applicability remains
open.
[Illumina Adapter Sequences, p. 10](https://content.ilabsolutions.com/wp-content/uploads/2013/04/Illumina-adapter-Sequences.pdf#page=10)
