# DiMeLo-seq — research notes

## 1. What it is

DiMeLo-seq records antibody-targeted protein–DNA proximity as exogenous m6A directly on
native chromosomal DNA, then reads those marks on unamplified long molecules.

## 2. Sources read

- 🟢 Altemose et al. 2022, DOI
  [10.1038/s41592-022-01475-6](https://doi.org/10.1038/s41592-022-01475-6), full article
  (PMC9189060).
- 🔴 Maslan et al. 2024 detailed protocol, DOI
  `10.1038/s41596-024-01032-9` (PMC11674881): identified but its full text
  has not been read in this audit. The earlier DOI listed here was incorrect.
- 🟢 Author protocols.io "DiMeLo-seq: directed methylation with long-read sequencing",
  printed as Version 2 (dx.doi.org/10.17504/protocols.io.b2u8qezw; cached as
  `protocolsio_dimelo-seq-…-n2bvjxe4wlk5.pdf`): materials list and steps 10–14 read in
  the 2026-10-17 bounded pass.
- 🟢 Oxford Nanopore's legacy SQK-LSK110 guide, revision Y (March 2026), and Chemistry
  Technical Document §§10 and 15 were checked for Adapter Mix F identity and the
  published ligation-adapter comparison. The exact study-era guide and the separate
  LSK109/EXP-NBD104/114 branch remain open.

## 3. Molecular order

🟢 Primary antibody binds the chromatin feature; pA–Hia5 binds the antibody. After washes,
SAM activates Hia5 and nearby adenines acquire m6A. High-molecular-weight DNA is extracted
and sequenced without PCR by a modification-sensitive long-read platform.

🟢 Conditions (Methods, "DiMeLo-seq"): 1–5 M cells are permeabilized in Dig-Wash (0.02%
digitonin, 20 mM HEPES-KOH pH 7.5, 150 mM NaCl, 0.5 mM spermidine, protease inhibitor,
0.1% BSA) for 5 min on ice; primary antibody 1:50 in Tween-Wash (0.1% Tween-20) at 4 °C
for 2 h, two washes; 200 nM pA-Hia5 at room temperature for 1 h, two washes; Activation
Buffer with 800 µM SAM at 37 °C for 30 min. Protocol v2 (LMNB1/CTCF experiments marked in
Supplementary Tables 1 and 3) binds pA-Hia5 at 4 °C for 2 h, activates for 2 h, replenishes
800 µM SAM halfway and lowers spermidine to 0.05 mM. DNA is extracted with NEB Monarch
T3010S or T3050L.

🟢 Library (Methods, "Nanopore library preparation and sequencing"; protocols.io materials
list): 3 µg DNA input; end preparation with the NEBNext End Repair/dA-tailing module
(E7546S) and ligation with the NEBNext Quick Ligation Module (E6056S) inside the ONT kit
workflow. Method (2), SQK-LSK110 (CTCF, H3K9me3 and controls): end prep 1 h plus 30 min
deactivation, SRE-buffer pelleting cleanup, half-volume 1 h ligation, pelleting with two
LFB washes, 500 ng loaded with flow-cell wash and reload every 24 h. Method (1),
SQK-LSK109 with EXP-NBD104/114 (optimization and CENP-A/AlphaHOR-RES): 1 µg end-repaired
DNA per native-barcode ligation, ligations ≥20 min, 3 µg pooled into the final ligation,
LFB cleanup, 1 µg loaded. MinION v9.4 flow cells (FLO-MIN106.1), MinKNOW 21.02.1. The page draws
method (2) and names method (1) and the PacBio branch without drawing them.

## 4. Readout

🟢 Exogenous m6A reports target proximity while endogenous CpG methylation is retained on
the same molecule. The defining paper demonstrates Nanopore readout. A supported regional
LSK110 adapter interval is visible in the ligation and recovery steps.
🟢 The defining paper names different nanopore library reagents by experiment: SQK-LSK109
with EXP-NBD104/114 native barcodes for optimization and CENP-A experiments, and
SQK-LSK110 without that barcode step for the stated CTCF/H3K9me3 experiments. It also
reports a separate PacBio SMRTbell/Sequel IIe experiment with a vendor binding primer.
The figure follows the unbarcoded LSK110 library and reports the inferred
adapter interval described below.

## Selected SQK-LSK110 adapter interval

ONT's legacy SQK-LSK110 guide, Adapter ligation and cleanup, identifies
AMX-F, and its Chemistry Technical Document §10 confirms that AMX-F was
introduced for LSK110. The §15 ligation-adapter sequence is a generic
current-kit entry. Bonenfant et al. (2022), Table 1 and Fig. 2, recover a
start-adapter motif from a separate published SQK-LSK110 fish mitochondrial
DNA library. The displayed 24-base interval is shared by the independent
LSK110 result and the vendor's current entry. The differing start bases
and the rest of the adapter are outside the assignment. The figure
keeps the adapter region and native genomic DNA in separate rows so
it can show the bases without placing a bond at the unassigned junction.
No DiMeLo-seq or comparator read files were sampled.
[ONT legacy LSK110 guide](https://nanoporetech.com/document/genomic-dna-by-ligation-sqk-lsk110/)
[ONT Chemistry Technical Document](https://nanoporetech.com/document/chemistry-technical-document)
[Bonenfant et al., Table 1 and Fig. 2](https://doi.org/10.1093/bioadv/vbac085)

The selected LSK110 substrate now shows the two 5′ phosphates alongside
the opposed 3′ dA tails. The author’s December 2021 protocol names
E7546S, and the same catalogue item’s v4.0 manual describes that end
chemistry. The schematic uses it for the representative repaired duplex
with the study’s own incubation and pelleting conditions. Author protocol
steps 14.2–14.7 place resuspension of the pellet in elution buffer before
ligation. The AMX-F mating end and sealed junction remain open.
[Author’s December 2021 protocol](https://doi.org/10.17504/protocols.io.b2u8qezw)
[NEB E7546S/L v4.0, p. 1, Applications](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7546.pdf?rev=20a490890ea84bd5b3d856ffb237ba8d#page=1)

The published LSK110 Methods and author protocol steps 14.5–14.7 place
a warm incubation and cold hold after the SRE pellet is resuspended in
elution buffer and before AMX-F ligation. The graph now shows this
conditioning of the actual end-prepared duplex as a separate transfer.
The matching ONT workflow identifies AMX-F as the stock, while the
historic adapter mating end and sealed junction remain open.
[Published DiMeLo-seq Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC9189060/)
[Author protocol](https://doi.org/10.17504/protocols.io.b2u8qezw)

### MinION loading handoff

For the selected LSK110 route, the [published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC9189060/) report loading 500 ng on MinION v9.4 and washing and reloading every 24 hours. The schematic shows the initial loading aliquot separately from the remaining stock. The exact loading mix and portions used for subsequent reloads remain unassigned.

## ONT adapter strands from the adapter-disclosure report, 2026-12-20

🟡 The SQK-LSK110 AMX-F adapter is drawn with the `CCTGT` start of ONT's Dorado LSK110 template (class b) and the 27-nt partner printed as the Kit 14 Ligation Adapter bottom strand in CHTD_500 rev AV section 15 (class a), assumed unchanged since LSK110 and marked inferred. The earlier internal read-supported interval lies inside the new top strand.

🔴 Still not published by ONT (class e): the motor protein and its loading, the leader and spacers 5′ of the drawn start, any modifications, and the partner strand's 3′ continuation or tether contact. The WO2018060740 SK007 patent adapter (class c) is not drawn as kit sequence. Evidence and locators: `ref/concepts/ont_adapter_disclosure.md`.
