# CATCH-Seq: BAC-derived RNA probes and genomic-library capture

Published defining original: Day et al., [PLOS ONE2014, DOI10.1371/journal.pone.0111756](https://doi.org/10.1371/journal.pone.0111756). This is **clone-adapted template capture hybridization**, distinct from Cas9-assisted CATCH and CATCH-IT.

## Closed source scope

🟢 Published main PMC4214737 Methods47–66, Results76–85/Fig1caption83, original PDFp2–4, and actual TableS1(s005) DOCX table cells. TableS1 contains acquisition/target summaries; region6 has24plex capture and sequencing with HiSeqPE100. These two originals support the selected standard24plex preparation and a source-declared acquisition example, without assigning every generic reference-recipe quantity to one historical cohort. No preprint/version merge, full source audit or accepted absence. Source investigation closed before implementation; third slot unused/reserved for the same-source peer.

Mandatory available-bundle scraper returned4hits/2representations of the main, with false line-wrap truncations. Whole adapter orders were verified in the actual printed PDFp2. TableS1 original ZIP/XML has no embedded images; header and region6 row cells were inspected directly. Other supplemental images and S2 cost comparison were not read/adopted.

## Known molecular component

🟢 Whole T7-adapter orders are `TACTACTAATACGACTCACTATAGGGT` and `CCCTATAGTGAGTCGTATTAGTAGTA`. These give 27- and 26-base strands, a 26-base-pair core and a protruding 3′ T. Ordered phosphorylation remains unassigned. The Results identify the subsequently added T7F as the forward adapter oligo and specify a duplex promoter on a single-stranded antisense template. The promoter orientation and the inferred dA/dT junction support assigning T7F to the first printed oligo. That pairing leaves the BAC interval single-stranded and places it downstream of the promoter. Full occupied BAC junctions and transcript start/stop positions remain open.

## Physical preparation and readout

🟢 Each sample genomic DNA input is quantified and gel-QCed, then700ng–2.5µg is adjusted to80µl for Covaris shearing. End repair, dA-tail and QuickLigation modules are separated by1.8×SPRI cleanups using source Sera-Mag/NaCl/PEG buffer. One nonmethylated inline-barcode adapter set is used per sample; selected contributions of independently prepared sample libraries form an equal24plex2µg capture pool. Adapter bodies, selected barcode values and exact ligation-end geometry remain unassembled rather than borrowed from a canonical Illumina kit.

🟢 BAC stocks are identity-QCed and physically pooled by contribution to composite target size, typically4µg total, before shearing and the same local repair/A-tail operations. T7 adapters replace the sample barcode adapters. After cleanup,100–200pmolT7F is annealed in35µl with PCR buffer/MgCl2. Cleaned template is eluted36µl and allocated into **three actual12µl IVTs**. Each MegascriptT7 reaction includes biotin-11-UTP, runs1.5h, receives DNase, then1µl0.5MEDTA and75°C10min. Only after these reactions are their products physically pooled;2µl is removed for gel QC. NucAway cleanup removes free nucleotides, followed by QubitRNA/Bioanalyzer QC and selected probe allocation. Biotin labels RNA nucleotides; it is not a sample barcode/UMI and does not imply every U is modified.

🟢 The selected standard24plex pool2µg receives40-foldCot-1 and is concentrated30µl. Probe amount follows2500×theoreticaltarget-mass guidance with exact amount unassigned, made20µl with1–2µlSUPERase-In. Preheated52µl2×hybridization buffer, heat-treated library/Cot-1 and probe form the source104µl reference reaction; volume-addition convention remains explicit because probe/inhibitor wording is not silently normalized. Hybridize65°C24–60h. C1 capture uses the stated35µl beads per52µl reference, followed by two room-temperature and four65°C washes. The exact104µl bead scaling/execution is unassigned in the partial model.

🟢 Standard libraries are eluted with0.1MNaOH10min; transfer eluate to70µl1MTris7.5, SPRI-clean and elute35µlwater. The bisulfite branch is separate and not mixed into this standard route. Selected template is amplified with source PlatinumTaq, standard functional Illumina primer pair, betaine/dNTP/MgCl2/buffer;18–22cycles. Source whole primers remain unassembled. SPRI cleanup, Bioanalyzer and KAPAqPCR QC precede selected final loading, preserving unused stocks. Source TableS1 region6 supports PE100; no complete primer-landing/index-cycle geometry is invented.

## Source wording and remaining limits

Methods prescribes40-foldCot-1, while the repeat-blocking Results describes a typically20:1 ratio and a2.5–20fold series. The model selects the Methods reference recipe and preserves both scopes without declaring an error or silently replacing40with20. PCRcycle range, sample DNA mass and historical stock doses remain ranges/unassigned study values. Targeted capture is not perfect purity; DNA/RNA/off-target and workup fractions stay explicit.

Full sample-adapter orders, allele/BAC/transcript sequences, historical reagent formulations, barcode/index acquisition and complete occupied products remain open. The 2014 Methods credits Phil Dexheimer for the inline adapter design and demultiplexing software. Day and colleagues' 2013 targeted bisulfite Methods names the barcode tool and PE1/PE2 amplification primers for its methylated iXpressGenes adapters. That comparison leaves the later nonmethylated Oblique Bio adapter set and standard-primer pair open. The cited HudsonAlpha software host no longer resolves, and the Internet Archive availability index returned no snapshot for its exact page. [Day et al. 2013, Targeted bisulfite sequencing and reference 62](https://link.springer.com/article/10.1186/gb-2013-14-9-r102)

The open views follow a representative inline-barcoded fragment through
hybridization, streptavidin capture, alkaline release and PCR into the
paired readout. The affected diagram shows one inferred dA-derived base.
The barcode width, actual positions within the reads and the exact physical
library ends remain open. Additional PCR indexing is a separate option
described in the Methods.

The paper identifies SRP042633 / PRJNA251432 for analyses of two chr11 targets.
The archive metadata lists six paired HiSeq 2000 runs, with no established
match to the Table S1 region 6 preparation. Public reads were not sampled.
[ENA run metadata](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=SRP042633&result=read_run&fields=run_accession,experiment_title,library_layout,instrument_model,fastq_ftp,submitted_format&format=tsv)


## Public preparation page

The open route follows the neutralized DNA through SPRI recovery,
post-capture PCR, quality-control aliquots and the selected loading
portion. The retained library carries the same inline sample barcode
through these steps. The published analysis uses the inline barcodes to
demultiplex FASTQ before AdapterRemoval and alignment. The mate, starting
position and width of the barcode remain open.

The published chromosome 11 comparison in Fig. 2 and Table 1 covers a
209.2 kb target within a ten-target capture. Table S1 region 6j lists the
matching chromosome 11 interval and ten targets, with HiSeq paired
100-base acquisition. The submitter records assign the comparison’s
original CATCH-Seq alignment file `chr11_target1.bam` to SRR1313342.
SRR1313308 contains the merged comparison WGS, and four other runs
contain the Cot-1 experiment. The CATCH-Seq BAM run metadata reports
93-base records in each mate class. Those records follow processing,
and their length alone cannot establish the exact trimmed interval,
inline barcode width, or terminal oligo orders. No sequence files were
opened. [Published Fig. 2 and Table 1](https://doi.org/10.1371/journal.pone.0111756) ·
[NCBI SRR1313342](https://www.ncbi.nlm.nih.gov/sra/SRR1313342)

The public page displays the source-defined preparation, known local oligos/duplexes, read setup, unresolved molecular boundaries and all material fates. Analytical fractions have the QC material type. A curator-written inventory covers external inputs and operations; repetition is parameterized only by the source-defined sample/IVT counts, without scanning the graph to manufacture coverage. Passing this workflow gate does not establish the unassembled molecular transitions or complete source review.

## Visible BAC adapter reaction

The defining Methods, “Biotinylated probe synthesis,” specifies the same end preparation for human BAC DNA as for the standard human genomic libraries, then substitutes its own printed T7 adapter pair. The reaction view shows the BAC 3′ dA ends, the confirmed 26-base-pair T7 adapter core and its protruding 3′ dT, one inferred sealed BAC junction, and the local T7F-bound promoter. Ordered terminal phosphorylation and occupancy of both BAC ends remain open.

The relevant delegated capture source is Gnirke et al. 2009, specifically “Hybrid selection” and “Catch processing and sequencing.” Its capture protocol is the antecedent for reaction assembly. Day et al. explicitly specifies its scaled assembly and its own separately prepared inline adapter sets. Gnirke's fragment-library adapters and PCR primers are not assigned to the Day study. Reference 14, DeAngelis et al., is the SPRI cleanup antecedent. The paper's own bead and buffer choices remain the domain of the CATCH-Seq model. [Gnirke et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC2663421/) · [DeAngelis et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC307455/)

The matching NEBNext manuals identify the named End Repair, dA-Tailing, and Quick Ligation modules as compatible. The 2014 paper sets its own cleanup and adapter inputs. Exact lot-specific kit formulations and the custom inline orders remain open. No public sequencing reads were examined. [NEBNext modules](https://www.neb.com/faqs/what-is-the-difference-between-the-three-nebnext-ligation-modules)

The three BAC probe reactions are explicit DNA-templated T7 transcription steps. Each consumes its own prepared DNA aliquot and has a separate biotin-11-UTP input. The output is a reaction mixture containing biotinylated RNA, residual DNA for the subsequent DNase treatment and free nucleotides for later column cleanup. The defining “Biotinylated probe synthesis” section establishes this handoff. Its delegated manufacturer procedure, full template and transcript boundaries, and nucleotide-level biotin occupancy remain open. [Day et al.](https://doi.org/10.1371/journal.pone.0111756)

## Outer caps (ends gate, 2026-12-20)

- 🟡 The post-capture PCR uses a "standard Illumina primer pair" (Methods, JATS line 66). The amplified library is
  drawn between an inferred P5 terminus and an inferred P7 terminus. The Oblique Bio adapter arms, their junction to the caps
  and the barcode position stay placeholders. The pre-PCR states carry no caps. The order of the primers is not printed.

## Standard Illumina PE arms drawn as inferences (unresolved-primer round, 20 December 2026)

- 🟢 2014 Methods (JATS line 50): "Standard Illumina libraries" with NEBNext End Repair,
  dA-Tailing and Quick Ligation, and "24 non-methylated inline barcoded adapter sets
  (Oblique Bio)"; line 66: post-capture PCR with "0.5 ul of each standard Illumina primer
  (25 uM each)", betaine, Platinum Taq, 98 °C 1 min then 95 °C 30 s / 62 °C 3 min 30 s.
- 🟢 Day et al. 2013 (Genome Biology 14:R102, PMC4053985, Methods "Targeted bisulfite
  sequencing", JATS line 583), same laboratory and same PCR recipe, names its primers
  "PE1 and PE2 amplification primer mix".
- 🟡 Model: the adapter arms are the standard Illumina PE adapter sequences
  (`ACACTCTTTCCCTACACGACGCTCTTCCGATCT` / `P-GATCGGAAGAGCGGTTCAGCAGGAATGCCGAG`) and the
  post-capture PCR uses PE PCR Primer 1.0 and 2.0 (Illumina document 1000000002694, obsolete
  PE oligos), all marked inferred under the 2026-12-20 standard-vendor-chemistry rule. The
  PCR is now exact geometry (33-nt contacts on each arm) and the readout declares the PE
  Read 1/Read 2 sequencing primers. Alternative: a TruSeq-type Read 2 arm would change only
  the right-hand arm; the PE1/PE2 naming in the same lab's 2013 Methods favours PE.
- 🔴 Not printed: the Oblique Bio inline-barcoded adapter oligos themselves — barcode bases,
  width and placement relative to the PE stem and the ligating 3′ T. The cited HudsonAlpha
  barcode-design page (constellation.haib.org) no longer resolves. The adapter-ligation
  geometry therefore stays `unavailable` with that specific reason; the barcode remains a
  placeholder at the start of Read 1. The archived 93-base alignment records (100-cycle
  run) are compatible with a 6-nt barcode plus T removed from each mate, but this was not
  tested against reads.
