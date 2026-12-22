# SHAPE-Seq

**Defining source:** Lucks *et al.*, *PNAS* (2011),
doi:10.1073/pnas.1106501108.

## Evidence used

- 🟢 Each designed RNA carries a transcribed identity barcode at its 3′ end before pooling.
- 🟢 SHAPE chemistry acylates flexible 2′ hydroxyls; primer-extension stops encode the
  modification sites relative to a minus-reagent control.
- 🟢 A second adapter is ligated to cDNA and paired-end sequencing connects each stop
  with the barcode identifying the RNA template.
- 🟢 The original supplementary methods were recovered from the CaltechAUTHORS mirror.
  They print the v1 A_adapter_t, A_adapter_b, treated/control handle patterns and PCR
  construction; the protocol-owned model uses those sequences.

## Selected readout

The schematic follows the barcoded wild-type *Bacillus subtilis* RNase P
specificity-domain transcripts from the published barcode experiment. Their
3′ assay cassette carries the four-base barcode. The study also sequenced an
unbarcoded wild-type transcript alongside them. This is the experiment in the
main article's “Bar Coding Allows Multiplexed Structure Characterization”
section and the original SI's RNase P library description and Fig. S9.

Read 1 starts with the treatment handle and reads the cassette barcode after
the RT-primer interval. Read 2 starts at the ligated end and locates the RT
stop. The Genome Analyzer IIx collected 50 bases from each end. The cited
[Mortimer and Weeks primer-extension method](https://pmc.ncbi.nlm.nih.gov/articles/PMC4950915/)
explains how extension stops report RNA adducts. Its labelled primer design
does not establish the exact unlabelled study primer. The original SI
describes the study's adapter tail and handle as local exceptions.

## Published adapter and primer architecture

🟢 `A_adapter_t` / `PE_forward` is
`AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT`.
It is the P5 arm followed by the Read 1 site and forms the 5′ tail of each RT primer.

🟢 The RT primers then carry a four-base treatment handle—`RRRY` for the 1M7-treated
branch or `YYYR` for the solvent control—followed by a target-specific RT-primer sequence.
There is therefore no single universal terminal RT-primer sequence to assert.

🟢 The single-stranded ligation oligo `A_adapter_b` is printed as
`AGATCGGAAGAGCGGTTCAGCAGGAATGCCGAGACCGATCTCGTATGCCGTCTTCTGCTTG`
with a 3′ C3 spacer, which prevents concatemerization. 🟡 A 5′ phosphate is chemically
required for ligation to the cDNA. The ligation view shows the recovered ssDNA
with its 3′ hydroxyl alongside the separately declared adapter. Adapter 5′
phosphorylation remains unverified for this stock (SI p. 1, PDF text lines 40–51).

🟢 The cited Kozarewa *et al.* adapter supplement prints its own `A_adapter_b`
beginning `GATC`, while the SHAPE-Seq SI prints `AGATC`. The SHAPE-Seq model follows
the defining SI's complete oligo, not the predecessor's adapter. Kozarewa's
supplement also marks a terminal phosphorothioate on its `A_adapter_t`; the
SHAPE-Seq SI does not mark one on its RT-primer tail.

🟢 The defining experiment used 2×50 cycles on an Illumina Genome Analyzer IIx.
Read 1 begins with the treatment handle and RNA-identity end; the paired read reports the
SHAPE-dependent primer-extension stop from the opposite end.

🟢 Illumina's [11 January 2011 adapter sequence letter](https://www.seqanswers.com/filedata/fetch?id=303482),
p. 6, prints the paired-end Read 1 primer (the `A_adapter_t` Read 1 site) and Read 2
primer `CGGTCTCGGCATTCCTGCTGAACCGCTCTTCCGATCT`. The latter reverse-complements
exactly to the first 37 bases of `A_adapter_b`. These are source-supported binding
sites for the contemporary paired-end primer family; the paper does not state the
specific reagent lot used for its sequencing run.

## RNA bar-code position and read layout (2026-10-17 bounded pass)

🟢 SI "Synthesis of … RNAs" (SI p.1) states that every RNA except the non-bar-coded
RNase P RNA carries "a four nucleotide degenerate bar code between the reverse
transcriptase primer binding site and the 3′ linker region within the 3′ flanking
structure cassette". Fig. S1 draws the bar code between the two cassette hairpins, and
Table S1 shows each RNA ending `…GAUCCGCUUCGGCGGAUCC[NNNN]AAAUCGGGCUUCGGUCCGGUUC-3′`.
The RT primer therefore extends directly into the bar code.

🟡 Read 1 consequently reads the treatment handle, the target-specific RT-primer bases,
then the cDNA copy of the RNA bar code; the SHAPE stop lies at the A_adapter_b junction
and is reported by Read 2. This agrees with the main text ("the SHAPE modification
position and the RNA identity (bar code)—are on opposite ends of the cDNA molecules").
**Model correction:** the earlier schematic drew the bar code beside A_adapter_b.

🔴 The target-specific RT-primer bases are not printed in the SHAPE-Seq SI; the primer
extension procedure is cited to Mortimer & Weeks 2009 (*Nat Protoc* 4:1413), not read
in this pass. The PCR primers are described only as binding "the Illumina adapter
sequences" (SI p.1, citing Ingolia 2009); their bases are not printed there.

🟢 Other SI p.1 steps now in the model: 1M7 at 6.5 mM with a solvent (−) control; RT
with 9 pmol primer after a 95 °C step; RNA hydrolysis with 1 µL 4 M NaOH, 95 °C, 5 min;
CircLigase ligation of A_adapter_b (5 µM, 68 °C, 6 h, separate (+) and (−) reactions,
80 °C 10 min stop); AMPure XP removal of excess adapter; 9 or 12 PCR cycles (the main
text reports nine) and AMPure cleanup; no size selection.

**Model correction:** `A_adapter_t` was assembled as `P5 + Read 1 site`, duplicating the
shared `ACAC` (62 nt). It is now the 58-nt SI sequence.

## Construct logic

The original protocol is a multiplexed in-vitro accessibility assay for defined RNA
pools. It is distinct from SHAPE-MaP, where modifications are read as mutations rather
than termination sites.

## Native graph migration (2026-10-18, batch 12)

Read two published originals: article `pnas.1106501108_PMC3131332.html.txt`, Results “The SHAPE-Seq Pipeline” around lines 1266–1272 (physical channel split, separate RT channels, ssDNA ligation, handle/read logic); and original SI `pnas.1106501108_SI.pdf.txt`, p.1 lines 1–90 (seven-RNA pool, modification, RT architecture, hydrolysis, ligation, cleanups, PCR and computational processing). Mandatory bundle scraper run; the A_adapter_t and C3-blocked A_adapter_b hits were verified at SI lines 39 and 46.

The native graph selects the treated channel of the seven-RNA pool and shows its actual physical split from the control aliquot. The independent control is an unresolved downstream scope boundary, not discarded material. The eventual pooling timing and actual QC allocations remain unassigned. Source-reported modified-RNA recovery is an explicit unmodelled boundary pending the cited procedure.

Removed `_apply_linear_step`, `_finish_pcr` and the disconnected legacy workflow. Inputs now own native RT-primer and blocked-adapter states. Original RNA and its chemical 2′-O-adducts, independently extended DNA, original RNA hydrolysates and possible free primer/unligated DNA/adapter classes remain separate populations. NaOH hydrolysis changes the RNA chemically; it does not assert physical disposal. Ethanol and AMPure steps expose actual retained and waste fractions without claiming complete class removal.

The actual cleaned adapter-ligated ssDNA mixture feeds PCRGeometry. The original ligated adapter retains its nonnucleotide C3 spacer; newly copied PCR daughter DNA does not inherit that chemical group. Source exact adapter/read-site geometry remains as a component reference for the published 2×50 run, while native PCR primer sites, first-cycle assembly and target-specific RT-primer bases stay unassigned. Adapter 5′ phosphorylation remains unverified rather than source-verbatim. Handle binning, adapter trimming, mapping and stop-count filtering are computational operations, not physical purification.

Deferred: cited Mortimer RT procedure and target-specific oligos; Ingolia PCR chemistry/primers; applicable 5′-adapter preparation evidence; complete modified-RNA recovery; control processing, physical QC allocations and exact pooling point; complete linked-source absence audit. Existing missing-information status is unchanged.

## Candidate paired-end PCR binding

The SI prints both adapter-derived ends and describes amplification with
primers that bind those ends. The standard Illumina PE 2.0 primer pairs
to the printed ligated adapter in the representative native strand.
The extension copies the opposite arm, which accepts PE 1.0. These
checked views show a compatible primer pair. The exact study primer
orders are still unassigned, and the 3′ C3 block remains on the original
strand. [Illumina paired-end oligo table](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsPairedEndDNA.htm)

The published SI assigns CircLigase to intermolecular joining of the
C3-blocked adapter to stop cDNA. The enzyme's documented end requirement
supports the inferred 5′ monophosphate on the ligating adapter and the
3′ hydroxyl on cDNA. The SI prints the adapter body and distal C3 block.
The workflow now marks the two reactive ends and shows the sealed junction.
The stock preparation route remains open.
[Original Epicentre CircLigase manual, Introduction](https://biosearchtech.a.bigcontent.io/v1/static/manual_NXGENZ-002_circligase-ssdna-ligase#page=2)

## Scope of the cited PCR reference

Reference 5 follows the bead-cleanup clause in the defining supplement
(p. 2). Ingolia et al., Supporting Online Material §1.2, “cDNA Synthesis”
and “Sequencing,” specifies oNT1200 and oNT1201 for its relinearized
ribosome-profiling cDNA. The full oNT1200 order can pair within the
printed SHAPE A_adapter_b. The full oNT1201 order lacks a corresponding
site on the resulting representative SHAPE copy. The citation gives
no basis for assigning that pair or the ribosome-profiling PCR reagent
to SHAPE-seq. The paired-end adapter-compatible diagrams are conditional.
No reads were sampled.
[Defining SHAPE-seq and supplement](https://doi.org/10.1073/pnas.1106501108)
[Ingolia et al., Supporting Online Material](https://genetics.bwh.harvard.edu/courses/Biophysics205_2017_archive/Papers/All_papers/Ingolia_2009_supp.pdf)

The defining supplementary methods describe Bioanalyzer 2100 QC of
libraries from nine- and twelve-cycle PCRs after AMPure cleanup. The
workflow now separates the analytical sample from the retained
sequencing material and declares both acquired 50-base reads. QC
sample volumes and the treated/control pooling schedule remain open.
[Original supplementary methods](https://doi.org/10.1073/pnas.1106501108)

## Modified RNA before reverse transcription

The 2011 Supporting Information explicitly places half-strength TE resuspension after modified-RNA recovery and before primer extension. The recovery itself still depends on the cited Mortimer and Weeks procedure. Its original supplement was inaccessible in this pass.


The Supplementary Information separates recovery of the modified RNA from TE resuspension. The graph carries the recovered and remaining fractions separately and leaves the recovery chemistry and fate of the remainder unresolved.

## RT-primer region and PCR primers (2026-12-20)

🟡 Supplementary Table S1 prints every bar-coded RNA ending in
5′-…GGAUCC-[4-nt bar code]-AAAUCGGGCUUCGGUCCGGUUC-3′. Fig. S1 identifies
that 3′-terminal hairpin as the RT primer binding site. The model now
draws the target-specific RT-primer 3′ region as its full complement,
5′-{{= chem.SHAPE_RT_PRIMER }}-3′ (inferred; the RT primer itself is not
printed, and a shorter primer cannot be excluded). It extends directly
into the bar-code copy. 🟡 The SI prints A_adapter_t, which is identical
to Illumina PE PCR Primer 1.0, and A_adapter_b, which is the reverse
complement of PE PCR Primer 2.0. Under the 2026-12-20 standard-chemistry
rule the PCR primers are now drawn as those two Illumina primers
(inferred). PE 2.0 contacts the ligated A_adapter_b on the native ssDNA,
and the PCR daughter is drawn as the copied library rather than a
placeholder. The RT enzyme remains open pending the cited Mortimer
procedure.
