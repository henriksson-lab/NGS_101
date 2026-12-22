# GAM — research notes

Beagrie et al., *Nature* (2017),
[doi:10.1038/nature21411](https://doi.org/10.1038/nature21411).

## Sources read

- 🟢 Defining article, Methods and Supplementary Guide (PMCID: PMC5366070).
- 🟢 Primary sequencing deposit GSE64881.
- 🟢 The later Multiplex-GAM paper
  ([doi:10.1038/s41592-023-01903-1](https://doi.org/10.1038/s41592-023-01903-1))
  was read only to separate the original one-profile-per-library protocol from the later
  multi-profile variant.

## What constitutes one GAM observation

GAM does not ligate spatial neighbours. A random approximately 220-nm plane through one
fixed nucleus selects many physically separate pieces of chromosomes. One column of the
eventual segregation matrix is the set of genomic windows detected in that nuclear profile
(NP); contacts are inferred because nearby loci co-segregate across many independent NPs.

1. 🟢 Mouse ESC nuclear architecture is strongly fixed, embedded in 2.1 M sucrose, frozen
   and cut into approximately 220-nm ultrathin cryosections.
2. 🟢 Sections are placed on PEN membrane slides. One visually identified NP is cut and
   laser-catapulted into an adhesive PCR cap. One cap in each eight-cap strip is empty and
   follows the entire WGA procedure as a contamination control.
3. 🟢 DNA is extracted and whole-genome amplified with the Sigma WGA4 single-cell kit.
   The defining methods disclose the temperatures, times and reagent roles but not the
   proprietary adapter bases.
4. 🟢 WGA material is purified. A TruSeq DNA HT library uses up to 1.1 µg and is Pippin
   selected to 300–500 nt; the alternative TruSeq Nano DNA HT workflow uses up to 200 ng
   and a bead selection centred near 350 nt.
5. 🟢 Ninety-six indexed NP libraries are pooled. The original mESC data comprise 408
   passing NPs after excluding samples with less than 15% uniquely mapped mouse reads.

## Final molecule and read entry

- 🟢 WGA leaves a 30-base amplification adapter on both ends of each genomic piece.
- 🟢 The final sequencing shell is the named TruSeq DNA HT/Nano chemistry. Its sample
  indexes identify an NP library, not a molecular contact or cell barcode.
- 🟢 Pools of 96 were sequenced "in single end 100 bp rapid-run mode on two lanes of an
  Illumina HiSeq"; because each library has 30 bp WGA adaptors at both ends, "the flow
  cell was not imaged for the first 30bp of each run" (dark cycles; custom recipe with
  Illumina). There is no Read 2 observation in this defining run.
- 🟡 Whether the 30 dark cycles are part of the 100 or precede 100 imaged cycles is not
  stated. An earlier version of this note and the model asserted 30 + 100 = 130 cycles;
  the model now uses the printed 100-cycle Read 1 and leaves the imaged genomic length
  open.
- 🔴 WGA4 adapter base sequences are proprietary. The schematic preserves their published
  30-nt length and marks the bases inferred/unknown rather than inventing an oligo.

## Protocol/version boundary

The later Multiplex-GAM protocol can put several NPs into one library and uses Nextera;
later GAM applications also introduced a public GAT-7N/GAM-COM DeepVent WGA. Those are
useful developments, but neither is silently substituted for the original 2017 GAM page.

## Bounded source pass 2026-10-17 (round breadth-first-10)

The source directory was missing; `tools/get_sources.py --slugs gam__10.1038+nature21411`
fetched the PMC Cloud author-manuscript JATS/PDF, NIHMS supplements and Springer ESM.
Read: PMC5366070 JATS Methods lines 171–201 (cell culture, cryosections, NP isolation,
WGA, library preparation, sequencing, mapping); Supplementary Guide (whole, 31 lines);
Supplementary Table 1 header and kit/index columns. GEO GSE64881 returned a reCAPTCHA
page this pass (manual row) and was not re-read.

- 🟢 Fixation 4% then 8% EM-grade PFA in 250 mM HEPES (10 min, 2 h), 2.1 M sucrose,
  ~220 nm Tokuyasu cryosections on PEN membrane slides, sucrose washed off (PBS, water).
- 🟢 WGA4 with "minor modifications to the previously described protocol" (ref. 38):
  proteinase K in single cell lysis and fragmentation buffer, 50 °C 4 h; 99 °C 4 min;
  library preparation buffer and stabilisation solution, 95 °C 4 min; library
  preparation enzyme 16/24/37 °C 20 min each, 75 °C 5 min; then amplification master
  mix and WGA DNA polymerase with the supplier's program. The model now separates
  lysis from the proprietary library-preparation step (a warned magic boundary).
- 🟢 Supplementary Table 1: 85 NP libraries TruSeq HT and 386 TruSeq Nano, plus 5 Nano
  negative controls, all with 8-nt i7 and i5 indexes; the positive control was
  TruSeq DNA LT with a 6-nt index. Acquired index cycles are not stated.
- Published discrepancy (positive control): the NP-isolation paragraph names
  WGA-amplified E14 mESC genomic DNA, while the WGA paragraph adds 1 µl human genomic
  DNA to an empty lid. Shown on the page; not resolved.
- Open: TruSeq DNA HT/Nano normally fragment input; the Methods still state that each
  library carries 30 bp WGA adaptors at both ends. The model follows that statement.
- Deferred: WGA4 kit technical bulletin; ref. 38 predecessor protocol (Baslan et al., Nat Protoc 2012, doi:10.1038/nprot.2012.039); GEO GSE64881.

## Batch02 native-graph migration (2026-10-18)

The native local graph now selects the original TruSeq DNA HT route. Its Pippin300–500nt selection is distinct from the alternative Nano350nt bead-selection branch. WGA PCR receives actual WGA4-prepared independent profile regions; it no longer receives a completed sequencing library. WGA MinElute recovery is explicit, followed by an unresolved manufacturer library-preparation boundary and the known HT Pippin selection. Native HT end processing/PCR/adapter geometry is not filled by a generic TruSeq shell.

The source30bp WGA4 adapter extents remain, but their bases and physical primer species are unassigned. Genomic molecular extent is no longer set to a30kb analysis-bin size. Profile regions remain separate molecular rows; no contact junction is created. The source Table1 provides8base HT NP index metadata, represented as an inventory with unknown native placement, not as an acquired8cycle index run. The source100bp single-end statement and first30 dark cycles retain their unresolved relationship, rather than assuming70 or100 imaged genomic bases. Other section/profile material has unresolved later disposition instead of an unsupported physical discard. The published positive-control species discrepancy remains visible.

This capped pass read two originals: published PMC5366070 JATS Methods183–197 (WGA4, MinElute, HT/Nano alternatives, pooling and dark cycles) and published SupplementaryTable1 NP/library/index columns. Mandatory bundle scraper ran; the large derived Table2 was not scanned or used. WGA native oligos/attachment chemistry, exact HT end processing/PCR and dark-cycle recipe remain deferred. Earlier evidence supports the retained nuclear-profile sampling/control labels; it was not comprehensively re-read. No publication-absence claim is accepted.

## Visible TruSeq HT library of nuclear profile F5C2

Re-read the defining Methods “Whole genome amplification” and
“Preparation of libraries for high-throughput sequencing” (JATS lines
183–197), and Supplementary Table 1, Sheet1. Row F5C2 is one nuclear
profile prepared with TruSeq HT. The recorded Index 1 and Index 2
sequences are TCCGGAGA and CCTATCCT. The
[Illumina TruSeq DNA Sample Preparation Guide, 15026486 Rev. C](https://support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_truseq/truseqdna/TruSeq_DNA_SamplePrep_Guide_15026486_C.pdf)
identifies the pair as D702 and D503 (Table 15) and documents end repair,
dA addition, adapter ligation and enrichment (chapter 4). The
[2012 Illumina adapter sequence sheet, p. 5](https://content.ilabsolutions.com/wp-content/uploads/2013/04/Illumina-adapter-Sequences.pdf#page=5)
gives the physical arms and index orientations. The visible library step
combines that architecture with the recorded index pair. The exact kit
revision, retained WGA ends per fragment, and occupied PCR geometry
remain open. The study's custom dark-cycle recipe also remains open.

The directly cited [Baslan et al. 2012 protocol](https://wigler.cshl.edu/lib/exe/fetch.php?media=baslan_et_al_nature_protocols_2012.pdf)
describes the WGA4 steps (steps 9–17) and 30-nt WGA ends. Its subsequent
sonication (steps 31–35) intentionally removes WGA adapters. GAM cites
Baslan for WGA and explicitly describes retaining the 30-base regions in
its sequencing libraries, so the model retains them in the illustrated
product. The [Sigma WGA4 bulletin, pp. 1–2](https://www.sigmaaldrich.com/deepweb/assets/sigmaaldrich/product/documents/359/853/wga4bul.pdf)
supports universal priming on the prepared termini but does not print the
kit's primer bases. No public sequencing reads were sampled.

## TruSeq HT fragmentation and end preparation

The defining Methods direct the selected WGA product into
TruSeq DNA HT according to the manufacturer's instructions.
The cited Illumina guide, Rev. C pp. 95–105, separates DNA
fragmentation, end repair, A-tailing and adapter ligation.
The F5C2 model now carries the product through the first three
reference stages before its indexed library step. It shows
a representative blunt duplex and then opposite 3′ dA
overhangs. The exact fragmentation instrument, WGA end
retention, kit revision and occupied PCR geometry remain
unassigned. No reads were sampled.

## Quantification and physical library pooling

The published Methods measure purified WGA DNA by PicoGreen before
selecting the available yield up to 1.1 µg for the TruSeq HT branch.
The graph separates that analytical aliquot from the selected input.
After Pippin selection, Qubit measures the indexed profile library.
The selected profile contribution joins other indexed libraries in the
reported batch of 96. Each pool enters two lanes of an Illumina HiSeq in single-end 100 bp rapid-run mode, with imaging skipped during the first 30 cycles of the custom recipe. The displayed strands represent
one member of that batch. The publication does not give analytical
aliquot sizes, pooling volumes or leftover stock quantities.

The WGA preparation keeps each nuclear profile in its own inverted cap during lysis. The plate is cooled, inverted and centrifuged to collect each lysate in its corresponding well before heat inactivation and template preparation. Supplementary Table 1 tracks profiles individually. The exact WGA4 adapter attachment and primer chemistry remain unassigned. [Published Methods, Whole genome amplification](https://pmc.ncbi.nlm.nih.gov/articles/PMC5366070/).

The WGA step now separates the reported 95 °C heating and cooling in preparation buffer and stabilisation solution from the later library-preparation enzyme incubation. The WGA4 bulletin identifies universal priming sites on the resulting OmniPlex molecules. The proprietary attachment chemistry and native PCR footprints remain open. [Published Whole genome amplification Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC5366070/) · [Sigma WGA4 technical bulletin](https://www.sigmaaldrich.com/deepweb/assets/sigmaaldrich/product/documents/359/853/wga4bul.pdf#page=2)

## TruSeq HT adapter strands and PCR primers, 2026-12-20

🟡 The ligation donor and the sealed end are now drawn as the standard TruSeq
DNA HT Y adapter, marked inferred (2026-12-20 standard-chemistry rule; the
Methods name TruSeq DNA HT). The i5 strand runs from P5 through the D503 index
to the Read 1 site and the ligating 3′ dT. The i7 strand starts with the 12-base
`{{= illumina.STEM }}` stem and runs through the D702 index to the P7
complement. The two strands pair only over the stem. The HT enrichment PCR
uses the TruSeq PCR Primer Cocktail components `{{= chem.PPC_P5 }}` and
`{{= chem.PPC_P7 }}` (inferred). Its geometry stays without a drawn binding view
because those contacts form only after the first copy of the forked adapter.
The WGA4 amplification has a PCR-primer exception: Sigma does not disclose the
OmniPlex universal primer. The 30-base WGA4 adapter bases therefore stay
symbolic.
