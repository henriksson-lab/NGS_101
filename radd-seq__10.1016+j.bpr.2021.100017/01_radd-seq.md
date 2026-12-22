# RADD-seq — selected oxidation-damage preparation

Defining paper: [From single-molecule to genome-wide mapping of DNA lesions: repair-assisted damage detection sequencing](https://doi.org/10.1016/j.bpr.2021.100017), 2021.

Private source-qualified partial model. Published main76–108/130–141 and DocumentS1 FigS1–S5captions were inspected(two originals; one slot remains reserved). DocumentS2 is an article-plus-supporting-material bundle, not an additional chemistry source read. The mandatory scraper found no oligo-like sequences in the fetched bundle; that establishes neither source absence nor a complete oligo audit. Historical kit oligos/ends remain unassembled.

🟢 U2OS cells receive50mMKBrO3 for1h and twoPBS washes. The damage sample is extracted immediately; independently prepared repaired samples recover1h at37°C before extraction. The graph starts from the selected2.2µg extracted DNA stock, not from a shared stock silently reused across those conditions. GenElute extraction chemistry is outside this graph boundary.

🟢 Oxidation labeling uses three consecutive reactions. First20µl includes2.2µgDNA,2µl10×NEBuffer4,2µlBSA(1mg/ml) and1µlhOGG1(0.5mg/ml),37°C30min. hOGG1 creates AP-site classes, with damaged/unprocessed DNA and released bases still physically present. Next1µlEndonucleaseIV(10,000U/ml) acts37°C30min. The source describes incised/gapped DNA; exact sugar-remnant and end populations are not assigned from another lesion-mapping protocol.

🟢 The third reaction adds BstLargeFragment0.5µl(8000U/ml), TaqDNApolymerase0.5µl(5000U/ml), TaqDNAligase0.4µl(40,000U/ml), buffer/BSA,1.2µl50mMNAD+ and0.3µl1mM nucleotide mixture ofA/G/C plusbiotin-dUTP, to30µl total,65°C30min. These enzymes are added in one mixture; the graph does not turn their proposed mechanistic roles into separate serial additions. Biotinylated U is a chemically incorporated label, not a UMI or sample index. Completion, specificity and exact incorporation count are not presumed.

🟢 Source96 transfers120µl hydrated DNA for CovarisS220 sonication:10min,175Wpeak,20%duty,200cycles/burst,4°C prechilling; target150bp is nominal. QIAquick PCR purification removes excess nucleotides **after** sonication. The30µl repair→120µl hydration→500µlIP input mass/volume relationships are unassigned source/model data, not an invented unavailable disclosure document or an assumption of quantitative whole-stock consumption. Actual transfers and untransferred remainder classes are explicit.

🟢 Main100 uses two real tubes.70µlProteinG beads are washed twice in70µlIPbuffer(10mMTrispH7/1mMEDTA/150mMNaCl), resuspended70µl, then physically divided50µl/20µl. Tube1 binds5µganti-biotin antibody to50µlbeads; tube2 preclears500µlDNA on20µlbeads. Both incubate2h at4°C with rotation/vibration. Magnetic separation discards tube1 antibody supernatant; tube2 DNA supernatant is transferred to the prepared tube1 beads. The nonspecific-bound tube2 fraction remains physically separate with an unresolved fate. Fresh antibody or beads are not added a second time at DNA capture.

🟢 Overnight4°C capture is followed by seven700µlIP-buffer washes,5min each at4°C. The retained bead-associated preparation receives40µlelutionbuffer(10mMTE/1mg/mlProteinaseK/0.5%SDS),50°C3h/900rpm. Proteolysis/release precedes magnetic separation; it does not instantly remove bead material from the tube. Co-separated beads and noncaptured DNA have explicit unassigned fates, while the transferred eluate receives QIAquick purification.
Both study QIAquick steps retain DNA on a silica membrane for washing
before elution. The spin handbook supports that mechanism, while the
study-specific elution volume, column revision and molecular recovery
remain open. [QIAGEN QIAquick Spin Handbook, January 2020, pp. 22–23](https://www.qiagen.com/ws/resources/download.aspx?id=a9de0fd4-e405-4bb7-b3a0-a74b336d613e&lang=en#page=22)

🟢 Historical TruSeqDNANano library preparation is used with **no additional fragmentation and no size selection**, then HiSeq2500 collects50bp single-end reads. The kit guide supports the local end-preparation handoff after physical enrichment. Exact study adapter and primer orders remain open.

The Nt.BspQI/PreCR nicking proof-of-concept is a separate route, not an extra enzyme in the oxidation preparation. Rapid-RADD uses fluorescent ATTO550-UTP instead of biotin-dUTP and is a separate quantitative optical assay. Read normalization/background masks and damage-to-repaired ratios are computational operations, not physical DNA selection. Published main describes adaptation from nonsequencing RADD assays; no ancestry from a merely similar NGS primer or capture endpoint is asserted. Full precursor/kit review and molecular end/ligation geometry remain unassembled, not absent.

## TruSeq Nano handoff

The published RADD-seq method sends the cleaned immunoenriched eluate to
TruSeq Nano DNA preparation and explicitly skips additional fragmentation
and size selection. The vendor guide revision D supplies the applicable
blunt end repair, opposed 3′ dA tails and complementary adapter 3′ dT.
The model shows this local ligation geometry and the kit's post-ligation
cleanup and amplification. Exact study adapter and primer sequences,
index assignments and PCR timing remain open. The guide's historical
revision does not identify the study lot.
[Published RADD-seq Methods](https://doi.org/10.1016/j.bpr.2021.100017)
[TruSeq Nano guide revision D](https://support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_truseq/truseqnanodna/truseq-nano-dna-library-prep-guide-15041110-d.pdf)

## Kit PCR and library recovery

Revision D, pages 21–23, identifies the primer cocktail and its two-adapter substrate class. The PCR now draws the representative paired insert and records both adapter-bearing ends. Exact strand paths, occupied contacts and study index assignments remain unresolved, as does the recovery of partially ligated species. The successful product class passes through the kit's separate post-PCR bead cleanup before sequencing. The graph follows the article's exception for additional fragmentation and size selection.

The private graph includes a conditional TruSeq Nano LT adapter 1 junction. Rev. D lists adapter 1 in an LT set. The manufacturer oligo table supplies its six-base index and both ligating strands. The model pairs the 12-base stem and shows both bonds at one selected dA/dT junction. The study does not identify this kit format, adapter member or occupied PCR sites. [Illumina Adapter Sequences, v22, p. 80](https://support-docs.illumina.com/SHARE/AdapterSequences/1000000002694_22_ilmn-adapter-sequences.pdf)

## Conditional amplification of an LT adapter 1 example

The new panels follow a representative strand with the printed TruSeq Universal Adapter at its 5′ end and the printed Index Adapter 1 at its 3′ end. Canonical P7 pairs to the distal arm of Index Adapter 1 and copies that strand. Canonical P5 then pairs to the copied universal region on the computed first product. The example preserves the printed sample index as a labelled feature.

Illumina revision D, “Enrich DNA Fragments” and LT Set B contents, identifies the PCR Primer Cocktail and lists AD001. Its kit instructions do not identify the cocktail's oligo sequences. The reference contacts establish pairing in this selected example. The exact study kit format, adapter, primer identities and occupied PCR sites remain open. No reads were sampled.

### Two post-ligation recoveries before enrichment

The RADD-seq NGS Methods name TruSeq Nano and omit additional
fragmentation and size selection. Guide 15041110 Rev. D, pp. 19–20,
directs Stop Ligation Buffer addition and two successive cleanup rounds
with fresh Sample Purification Beads. The first DNA eluate feeds
the second recovery and the second feeds PCR. The reference model
tracks both excluded fractions and retains the representative
adapter-bearing duplex through both cleanups. The study kit format,
recovery settings and complete occupied adapter and primer geometry
remain unresolved.
[Illumina TruSeq Nano DNA guide Rev. D, pp. 19–20](https://support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_truseq/truseqnanodna/truseq-nano-dna-library-prep-guide-15041110-d.pdf#page=19)

### Checkpoint 4020 source follow-up

The named TruSeq Nano Rev. D guide distinguishes qualitative library sizing from library quantification after PCR cleanup. The graph now separates a conditional analytical aliquot before the library proceeds to acquisition. The exact study assay choice, aliquot quantity and native primer geometry remain open. [Illumina TruSeq Nano guide, p. 24](https://support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_truseq/truseqnanodna/truseq-nano-dna-library-prep-guide-15041110-d.pdf#page=26)

### Recovery of precleared DNA from tube 2

Published Immunoprecipitation Methods distinguish incubation with Protein G in tube 2, magnetic separation, and physical transfer of the tube 2 supernatant onto the antibody-loaded beads in tube 1. The bead-associated and soluble fractions now separate at the magnetic step. The 500 µL input preparation still has an unresolved volume bridge from the preceding column. [Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC8651515/)

## Product of the LT adapter reference extensions

The conditional TruSeq Nano LT adapter 1 view now shows the resulting
daughter duplex after both reference extensions. It carries the example
index and genomic interval into the product. The exact study adapter
and occupied primer orders remain open.

### Shared TruSeq Nano intervals and native archive read length

Illumina's [TruSeq Nano guide](https://support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_truseq/truseqnanodna/truseq-nano-dna-library-prep-guide-15041110-d.pdf), Rev. D, distinguishes kit formats LT and HT. The [Illumina Adapter Sequences guide](https://support-docs.illumina.com/SHARE/AdapterSequences/1000000002694_22_ilmn-adapter-sequences.pdf), v22 pp. 78–80, gives the same proximal insert-facing intervals for both. The inferred ligated and amplified molecules carry those shared intervals. The separate LT adapter 1 comparator retains its candidate-specific index. The selected stock, distal adapter regions and actual occupied PCR sites are still open.

[GSE166843 sample GSM5086321](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5086321) is the immediate-damage U2OS hOGG1 preparation. Its HiSeq 2500 run [SRR13576545](https://www.ncbi.nlm.nih.gov/sra/SRR13576545) contains 72,344,889 single reads of 51 bases. The Methods separately report 50 bases. No TruSeq read-through prefix matched at 20 or more bases in a bounded inspection of the first 2,000 archived reads. This subset provides no evidence about the study's exact adapter member or primer contacts.

## Standard TruSeq library geometry (2026-12-21)

The earlier hold listed the TruSeq Nano adapter and primer orders, the
GenElute and QIAquick guides, and the volume bridge from repair through
sonication to IP. This pass reread the published Methods (lines 76–108)
and the Document S1 figure captions.

- 🟡 The study names TruSeq Nano without naming an adapter member. Under
  the 2026-12-20 standard-chemistry rule, the schematic draws the TruSeq
  single-index Y adapter (universal and indexed strands, 6-base i7) and
  the P5/P7 PCR primer cocktail from Illumina Adapter Sequences, marked
  inferred. The P7 primer pairs with the indexed arm of each ligated
  strand. The final library is P5, Read 1, insert, Read 2/Index 1, i7,
  P7.
- GenElute and QIAquick are standard silica cleanups. Their guides add no
  molecular geometry.
- The volume and mass bridge between steps stays an unassigned quantity
  in the graph. It is not a missing reaction.
- The open schematic starts at the dA-tailed enriched DNA, because the
  insert bases are unknown. Lesion repair labelling and biotin capture
  are in a labelled disclosure above it.
