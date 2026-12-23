# Topo-seq: gyrase cleavage complexes

Sutormin et al., *Single-nucleotide-resolution mapping of DNA gyrase cleavage sites across the Escherichia coli genome*, [defining article](https://doi.org/10.1093/nar/gky1222), published online2018/issue2019. [Actual correction](https://doi.org/10.1093/nar/gky1312) changes reference98 only, to Keane/Dorman2003; it does not change the selected preparation.

## Evidence scope

🟢 Three originals: published mainMethods70–78/Results50,128, published correction whole notice, and published SupplementaryFigures FigS1actualp2/caption37–51 (rendered original inspected). Mandatory oligo scraper run; tableworkbook hits are pointers only, and workbook remains uninspected atcap. No absence conclusion or whole historical kit reconstruction.

## Preparation and molecular boundary

🟢 Source100ml midlogE.coliDY330GyrA-SPA culture is bisected into drug-treated and untreated controls. Source alternatives are ciprofloxacin0.9/10µM, oxolinicacid120µM, microcinB17 10/50µM,15min37°C; exact choice/cohort remains local, not multiplied into methods. TwiceTES washes; resuspend1mlTESS with proteaseinhibitors/RNaseA; sonicate200–700bp (24×10son/20soff65%). Dilute1mlTES, select100µlmockcontrol aliquot (source allocation between dilution/capture unassigned) and capture using100µlantiFLAGM2gel1.5–2hRT. Retain actual mockcontrol and unretained fraction, not ideal purity.

🟢 Wash2×TESS/1×TES/1×TE. Bring gel to200µlTES, addProteinaseK0.5mg/ml55°C≥3h. Centrifuge2min2000g; use actual supernatant for phenol/chloroform extraction and ethanol precipitation. Mocks are deproteinized/extracted independently; this model does not assert complete mock libraries.

🟢 Main names historical AccelNGS1Skit following manufacturer. FigS1positively specifies DNA melting into fourchains, TdT addition ofG tofree3′ends, ssAdapter1oligoC annealing and Klenow extension, then double-strandedAdapter2 blunt ligation. Gyrase-peptide5′blocked chains ligate inefficiently; source describes preferential recovery of freechains, not demonstrated quantitative physicaldiscard. Source diagram gives no fixed tail length in the selected scope: do not draw a made-upG6 or treat ssDNAenzyme identity as an oligo sequence. Exact adapterwholeorderings/conditions/kit aliquots remain unassembled.

🟢 SequenceNextSeqPE150, main78. Computational fourbasegap calling is not physical purification. The selected protocol differs from silica-enriched CC-seq/TDP2unmasking and from simple noncovalent GyrA ChIP-seq by the poison-trappedcomplex and strand-selective library route. No whole kit inheritance follows from method family or primer similarity.

## Remaining scope

🟡 Private partial graph only. Contemporary or related kit details are not substituted for historical AccelNGS1S. Workbook and directly cited library predecessor remain deferred within cap; no unavailable document is invented for unassigned kit specifics. No fullsource, absence or whole molecular validation claim.

## Sequencing readout and kit scope

The open diagram shows the strand class with a recoverable free 5′ end
from Supplementary Figure S1C–E. The G tail and Adapter 1 C tract are
shown symbolically because the figure gives no fixed lengths. The
duplex receives Adapter 2 at the free blunt end. Figure S1E shows
sequencing entry from that side. The Methods specify paired 150-base
NextSeq reads. The analysis uses aligned 3′ ends and separate control
libraries to identify the staggered cleavage signal. The exact
sequencing-primer landings and index reads are unassigned.
[Published article and Supplementary Figure S1](https://doi.org/10.1093/nar/gky1222)

Swift’s 2015 Accel-NGS 1S Plus manual (15-0300, June 2015) describes
Adaptase end processing, tailing and first adapter addition as a single
stage. The authors’ schematic explains the first-end contact as separate
tailing and annealing. This leaves the native first-end interface,
exact kit revision and final indexed library unresolved. GSE117186 is
the study-level archive lead. Exact library and control assignments and
the cited single-strand preparation still need review before sampling.
[Swift manual, Protocol Overview](https://www.genetargetsolutions.com.au/wp-content/uploads/2015/05/Accel-NGS-1S-Plus-DNA-Library-Kit-for-Ilumina-Platforms-Manual.pdf) · [Study archive](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE117186)

## Library chemistry review (2026-12-21)

🟢 The Methods (PMC6379681 line 76) prepare libraries with the Swift "Accel NGS 1S kit" according to the manufacturer's protocol and sequence 150-base paired reads on NextSeq. The Introduction (line 50) says Topo-Seq employs the single-strand protocol of ref. 51. Ref. 51 ([Tin et al. 2014, PMC4020769](https://doi.org/10.1371/journal.pone.0096793)) uses TdT riboguanine tailing, an oligo-dC Illumina P2 primer extended by Klenow exo-, T4 blunting and P1 ligation. Supplementary Figure S1C–E draws the same G-tail and oligo-C Adapter 1 scheme.

🟡 The Swift Accel-NGS 1S Plus manual (2015, on disk) instead describes the proprietary Adaptase reaction: a low-complexity tail averaging 8 bases is added with the first truncated adapter, followed by extension, ligation of the second truncated adapter, and indexing PCR with TruSeq-LT index sequences. It prints no adapter bodies.

🔴 (Superseded 2026-12-23, see below.) Still held. Swift Adaptase chemistry is proprietary, not standard Illumina chemistry. The 1S and 1S Plus products may differ in the tail and first-adapter interface that Fig. S1 draws. The kit protocol for the study period (Swift Accel-NGS 1S kit for Illumina, about 2017–2018) has not been read, so the final library ends cannot yet be drawn.

## Adaptase tail and adapters: what is established (2026-12-23)

User decision 2026-12-23: the Adaptase tail may be drawn as an open, labelled undisclosed vendor
component, with the outer TruSeq-format ends drawn as inferred standard chemistry, once the
community and read evidence has been checked. Round `2026-12-23-topo-adaptase`.

### Vendor and community sources

- 🟢 Swift 1S Plus manual (15-0300, June 2015, on disk), Protocol Overview p. 5: Adaptase
  "simultaneously performs end repair, tailing of 3’ ends, and ligation of the first truncated
  adapter to 3’ ends"; Extension facilitates ligation of the second truncated adapter to the 5′
  ends; "The synthesized strand does not get sequenced". Data Analysis p. 10: a low-complexity
  tail averaging 8 bases, seen at the start of Read 2 and sometimes near the end of Read 1.
  Appendix p. 11: Illumina-compatible adapters; single-index Set A (TruSeq LT 6-nt) and dual
  D50X/D7XX indexes. No adapter bodies or truncation points.
- 🟢 [Swift technical note 16-0853 (04/16)](https://doczz.net/doc/8123629/accel-ngs-1s-plus-and-methyl-seq--tail):
  same tail description; trim 10 bases from both mates after adapter trimming. Bases not named
  for 1S Plus; the Methyl-Seq tail contains unmethylated cytosines.
- 🟡 [IDT FAQ](https://pages.idtdna.com/pages/support/faqs/does-the-adaptase-tail-need-to-be-bioinformatically-trimmed-for-methylation-sequencing)
  (xGen successor): the added bases contain unmethylated cytosines.
- 🟡 [Y-Trim, arXiv 2601.19002v4](https://arxiv.org/html/2601.19002v4) (preprint, Methyl-Seq
  data): Read 2 starts inside the tail; the prefix is dominated by G; tail lengths are
  heterogeneous and right-skewed. No percentages or adapter sequences.
- 🟡 [Swift patent US9896709B2](https://patents.google.com/patent/US9896709B2/en): TdT tailing
  limited by a blocked homopolymer "attenuator" that can carry an adapter ligated during tailing.
  The patent does not name a product, so it does not establish the Adaptase chemistry.
- No vendor, paper or forum source found gives the tail bases or the adapter truncation points.

### Study deposit and pipeline

- 🟢 GEO GSE117186 (SRA SRP153994, 31 NextSeq 500 paired runs). GSM3273141 confirms the Accel
  NGS 1S kit and alignment of raw reads with BWA-MEM default settings. Its treatment protocol
  gives 32 °C for the 15-min poison incubation; the published Methods give 37 °C (declared as a
  discrepancy; the model uses the Methods).
- 🟢 [Authors' pipeline](https://github.com/sutormin94/Gyrase_Topo-seq), `Raw_reads_processing.sh`:
  the active code maps untrimmed reads; a commented-out Trimmomatic step uses `All_TruSeq.fa`.

### Bounded read evidence (observation)

First 20,000 spots (`fastq-dump -X`) of SRR7527717 (Cfx Rep 2 +A+IP), SRR7527718 (Cfx Rep 2
+A−IP), SRR7527733 (Oxo Rep 1 +A+IP) and SRR7527715 (Cfx Rep 1 +A+IP). Reads, manifest and
scripts are in `/husky/temp/topo-seq_reads/`, outside the repository.

- Read 2 base 1: G 72–84%, A 15–28%, C and T at most 0.3% each. The leading G/A run has a
  median of 6–8 bases (mean 6.8–8.1). This includes chance extension into genomic sequence.
- Read 1 reads that reach the adapter (347–5,448 per run): a C/T run (median 6–7) precedes
  `AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC`, then the i7 index and `ATCTCGTATGCCGTCTTCTGCTTG`.
  The base before the adapter is C in 82–84% and T in 16–17%; G is absent.
- Read 2 reads that reach the adapter: genomic sequence runs directly into
  `AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT`, then the i5 index in dual-index runs, then P5.
- Index members found in the read-through: SRR7527717 D707 + D508, SRR7527718 D708 + D508,
  SRR7527733 single-index I4 `TGACCA`, SRR7527715 single-index I19 `GTGAAA`. Each is in the
  1S Plus manual appendix.
- NextSeq reads G as a dark cycle. The C/T calls before the Read 1 read-through confirm the
  composition independently of that.

### Inference used in the model

🟡 The tailed strand is the original strand in both the kit and Fig. S1. The reads put a C/T-rich
tail on its 3′ end, next to the Read 2-side adapter, which reads as G/A in Read 2. The first
truncated adapter carries revcomp(TruSeq Read 2), including its first A, and the second carries
TruSeq Read 1 joined to the original 5′ end. The truncation points and the PCR primer orders are
not disclosed; the page draws the full read sites and TruSeq-format indexing primers (inferred,
2026-12-20 rule). The representative library uses the D508/D707 pair observed in SRR7527717.

🔴 Figure S1C draws TdT G tailing and an oligo-C Adapter 1 annealed and extended by Klenow, as
in the cited method (ref. 51, Tin et al. 2014). A G tail on the original 3′ end would read as C at
the start of Read 2, which is absent in the reads. This is recorded as a published discrepancy
(Fig. S1 versus the Methods' kit, the manual and the reads). The figure may be a schematic of the
principle. The ligation selection it shows (blocked 5′ ends ligate inefficiently) is kept.

### Remaining uncertainty

The tail bases and exact length distribution, the adapter truncation points, the second adapter's
partner-strand chemistry, the indexing primer orders and the index read cycles remain open. The
study says "Accel NGS 1S"; no separate 1S manual for the study period was found, but the index
members in the reads match the 1S Plus appendix.
