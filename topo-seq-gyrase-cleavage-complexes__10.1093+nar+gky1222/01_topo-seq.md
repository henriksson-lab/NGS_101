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

🔴 Still held. Swift Adaptase chemistry is proprietary, not standard Illumina chemistry. The 1S and 1S Plus products may differ in the tail and first-adapter interface that Fig. S1 draws. The kit protocol for the study period (Swift Accel-NGS 1S kit for Illumina, about 2017–2018) has not been read, so the final library ends cannot yet be drawn.
