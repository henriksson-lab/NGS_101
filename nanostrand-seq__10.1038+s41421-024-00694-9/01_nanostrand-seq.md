# NanoStrand-seq — selected GM12878 preparation

Defining paper: [Simultaneous de novo calling and phasing of genetic variants at chromosome-scale using NanoStrand-seq](https://doi.org/10.1038/s41421-024-00694-9), 2024.

Private source-qualified partial model, not a finished schematic or complete molecular/absence review. Published main76/172–194, publishedSI FigS1caption and the whole TableS1 workbook context were inspected; three-original cap closed. Historical vendor kit originals and full tagged-product geometry remain unassembled.

🟢 The selected GM12878 route uses10µM RO-3306 for4h, followed by40µM BrdU24h; the80µM mouse routes are separate. After coldPBS washing, nuclei are isolated on ice10min and stained with Hoechst33258/PI10µg/ml each. Half-Hoechst G1 nuclei are sorted into2.5µl lysis buffer. Protease1mg/ml,0.3%Triton,20mMKCl/2mMTE act50°C3h→70°C30min; optional−80°C storage follows. Unselected nuclei remain outside the selected preparation.

🟢 Source main176 specifies the loaded Tn5 strands:

```
5′-phos-CTGTCTCTTATACACATCT-NH2-3′
TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG
```

Canonical mosaic-end/S5 bases come from `nextera`, with the source modifications retained locally. Stocks100µM are annealed to50µM adaptor. Vazyme complex assembly uses10µl enzyme(2µg/µl),7µl adaptor and33µl coupling buffer55°C10min; selected stock dilution is1:5000. The graph models independent oligo annealing/loading,1:5000 dilution and the1µl complex-stock allocation; remaining stock has an unresolved fate. The chosen loaded-stock aliquot supplies its enzyme and adapter components through a non-transforming same-stock representation, not new free ME/S5 additions to the nucleus. Exact loading stoichiometry/companion species remain unassembled. Tagmentation55°C10min precedes SDS55°C10min, Tween20 quenching5min at room temperature and Bst2.0 gap filling65°C30min.0.8×AMPure cleanup yields9µl.

🟢 Hoechst33258 plus365nm UVA3000J/m² nicks BrdU-associated daughter strands. The model retains labeled strand/remnant classes rather than declaring quantitative physical daughter-strand destruction. This is followed by two separate single-primer extension rounds, each94°C2min→62°C5min→68°C10min, with a distinct source24nt barcode in each primer. Each round has its own fresh Gflex addition, then2µlExoI37°C30min→80°C20min and0.8×AMPure cleanup(elute10µl first,11µl second).

The published whole ordering templates are:

```
ACACTCTTTCCCTACACGACGCTC[Bar1-24]TCGTCGGCAGCGTCAGATGTG
ACACTCTTTCCCTACACGACGCTC[Bar49-64]TCGTCGGCAGCGTCAGATGTG
```

The bracket labels denote sets of barcode names, not barcode lengths. The24nt widths are established by main188 and distinct first/second codes by main190. Their identifiers are cell barcodes; no UMI meaning is assigned.

**Apparent conflict in inspected source TableS1:** sheetTableS1 has only two columns, `Primer` and `Sequence`, dimensionA1:B47; all40 sequence entries forBar1–24 andBar49–64 literally repeat `AATGATACGGCGACCACCGAGATCT`. Original XLSX cells, headers, neighbouring ordering templates and all relevant barcode rows were checked; there are no hidden sheets, associated drawings, comments or sheet external links. Other sheets are indexed as benchmarking or SV-validation tables. This does not establish that the intended codes are absent from all linked material. The model leaves actual codes unassigned and does not use the repeated string as40 distinct codes. Main176 additionally specifies3′NH2 onME while TableS1 only writes its5′phosphate; the model retains the explicit main modification.

🟢 A single amplification-primer species `ACACTCTTTCCCTACACGACGCTC` is added for25µlPCR:94°C3min,21cycles98°C15s/62°C30s/68°C8min,68°C10min. Whole symmetric primer landing geometry remains unassembled.0.8×AMPure/Qubit precede equal-amount pooling of cells, then two separate0.7×AMPure long-fragment selections. Analytical sizeQC and the~1µg ONT input allocation remain distinct from unselected physical material. SQK-LSK109 finishing and PromethION48/R9.4.1 sequencing are source-known, but historical kit end/adapter geometry is not imported from another protocol.

🟢 Main76 explicitly develops the parental-template principle from Strand-seq. This supports a scoped ancestry link for BrdU/Hoechst/UVA strand selection. NanoStrand's single-adapter Tn5, sequential tagging and long-amplification preparation differ from the original MNase/Y-adapter route; no whole Strand-seq recipe inheritance is asserted.

## ME/S5 duplex and Tn5 binding

The published Tn5 preparation Methods (PMC11231365 JATS line 176)
prints both oligos and describes their annealing before Tn5 loading.
The model checks the 19-base terminal duplex, preserves the S5
extension and uses the reported ME 5′ phosphate and 3′ amine.
Loading is shown as binding of the prepared duplex. Native occupancy,
protein–DNA stoichiometry and the subsequent kit geometry remain open.

## Amplification-primer contacts

The published Supplementary Fig. S1d shows the amplified GM12878
host-genomic library with two inward-facing copies of the same
amplification primer site. The model checks these contacts on that
representative duplex and retains the distinct first and second 24-base
barcode roles without assigning barcode members. The actual register on
the twice-tagged substrate before the first PCR cycle remains open.
The historical SQK-LSK109 kit workflow and the barcode-sheet conflict
also remain open. No reads were sampled.

## Conditional SQK-LSK109 finishing

The published host-cell Methods (PMC11231365, line 194) transfer
purified pooled amplicons into adaptor library construction with
SQK-LSK109 and sequence on PromethION 48 with R9.4.1 flow cells.
The 2019 ONT Rev. AJ original for the same kit gives a conditional
molecular reference. Its repair and end-prep supplies share one
reaction. Adapter Mix and Quick Ligase then enter a separate ligation,
followed by bead recovery. The graph follows the guide's direct
ligation option without assigning whether the study used the optional
preligation cleanup. The study's exact PromethION procedure, control
and wash choices, adapter junctions and barcode assignments remain
open. No loading details from the MinION guide are transferred.
[Oxford Nanopore SQK-LSK109 Rev. AJ, pp. 6–11](https://ostr.ccr.cancer.gov/wp-content/uploads/2023/06/gDNA-sqk-lsk109-GDE_9063_v109_revAJ_14Aug2019-minion.pdf.pdf#page=6)


## Selected archive metadata

The defining article links BioProject PRJNA961850. Its GM12878 run SRR27447640 is recorded by ENA as single-read PromethION. This establishes the library-level acquisition layout. The barcode members, exact primer registers and native sequencing contacts remain open. [ENA run](https://www.ebi.ac.uk/ena/browser/view/SRR27447640)


## Barcode assignments for a named human cell

The defining paper links the NanoStrandseq-Project-Workstation repository. Its GM12878 workbook sheet assigns Bar19 first and Bar9 second to cell `20220708_GM12878.sc001`. The demultiplexing workflow resolves those names against the linked barcode FASTA, which gives two distinct 24-base words. The representative copied duplex places the second barcode forward at one end and the reverse complement of the first barcode at the other. The published Table S1 repeats a common sequence across numbered rows. The displayed example follows the author codebook for the named cell. The exact ordered oligos, loaded adapter and mapping from this named cell to SRR27447640 remain open.

[Author barcode FASTA](https://raw.githubusercontent.com/Ckenen/NanoStrandseq-Project-Workstation/d71ae2b6e24a13e802df2f526c448d23fde7d7b4/1_NanoStrandSeq/data/nanopore_96_barcodes.fasta) · [Author assignment workbook](https://raw.githubusercontent.com/Ckenen/NanoStrandseq-Project-Workstation/d71ae2b6e24a13e802df2f526c448d23fde7d7b4/1_NanoStrandSeq/data/NanoStrandSeq.xlsx) · [Demultiplexing workflow](https://raw.githubusercontent.com/Ckenen/NanoStrandseq-Project-Workstation/d71ae2b6e24a13e802df2f526c448d23fde7d7b4/1_NanoStrandSeq/2_SnakeDemux.smk)

## Archived acquisition and barcode example

The published Data availability statement points to PRJNA961850. SRA
experiment SRX23119764 identifies GM12878 cell sc0333 and its PromethION run
SRR27447640. The run has one variable read per spot and a deposited mean
length of about 2,251 bases. The library diagram uses the separately documented
demultiplexing workbook example 20220708_GM12878.sc001. The relationship
between that example and a deposited run remains open, as do the physical kit
adapter contacts. The open workflow follows the tagged genomic DNA through
copying, size selection and attachment of the sequencing adapter. Bench
handling and the measured aliquot are supporting details.

[Published article](https://pmc.ncbi.nlm.nih.gov/articles/PMC11231365/)
· [SRA acquisition example](https://www.ncbi.nlm.nih.gov/sra/SRR27447640)

## ONT adapter strands from the adapter-disclosure report, 2026-12-20

🟡 The AMX top strand now starts with the `AATGT` bases of ONT's Dorado SQK-LSK109 front template (`AATGTACTTCGTTCAGTTACGTATTGCT`, class b: Dorado v0.7.0 `AdapterDetector.cpp` l.49 and the Dorado 2.1.0 custom-primer documentation), followed by the 22-nt arm and the 3′ dT; the 22-nt partner strand comes from the rear template. Drawn inferred for the study's R9-era kit (SQK-LSK109). Applied to the adapter stock state (disabled page).

🔴 Still not published by ONT (class e): the motor protein and its loading, the leader and spacers 5′ of the drawn start, any modifications, and the partner strand's 3′ continuation or tether contact. The WO2018060740 SK007 patent adapter (class c) is not drawn as kit sequence. Evidence and locators: `ref/concepts/ont_adapter_disclosure.md`.

## Hold review and standard ONT finishing (2026-12-21)

The earlier capped pass deferred the Vazyme guide, the SQK-LSK109
finishing chemistry and the Table S1 barcode entries. This pass reread
the published Methods (lines 172–198), the Supplementary Figure S1–S2
captions, Table S1 and the author demultiplexing files (commit d71ae2b).

- 🟢 Tn5 loading: the Methods cite Vazyme S111-01 and then print the full
  loading recipe (10 µl Tagment Enzyme at 2 µg/µl, 7 µl of 50 µM adapter
  and 33 µl Coupling Buffer at 55 °C for 10 min). The proprietary coupling
  buffer adds no molecular geometry. The guide was not located online
  and is not needed for the drawing.
- 🟡 SQK-LSK109: standard ONT vendor chemistry (2026-12-20 rule). End
  preparation adds a 3′ dA, and motor-loaded AMX adapters with a 3′ dT
  join both ends. The AMX DNA strands follow the Dorado LSK109 template.
  The motor and leader are unpublished.
- 🟢/🔴 Published discrepancies, now declared on the page: (1) the Methods
  print ME with a 3′ amine, while Table S1 lists only the 5′ phosphate;
  (2) every Table S1 barcode row prints the same 25-base sequence
  `AATGATACGGCGACCACCGAGATCT`, which conflicts with the distinct 24-base
  author FASTA codes and the 24-N primer window; (3) Table S1 numbers the
  second barcodes Bar49–64, while the author workbook uses Bar1–29 for
  second barcodes.
- The representative molecule now carries cell 20220708_GM12878.sc001's
  Bar19 (first) and Bar9 (second) codes through PCR, end preparation and
  adapter ligation. The correspondence of this cell to SRR27447640 remains
  open.
