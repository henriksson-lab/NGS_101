# ReDeeM — research notes

Defining source: Weng *et al.*, [10.1038/s41586-024-07066-z](https://doi.org/10.1038/s41586-024-07066-z).

## Evidence used

- 🟢 ReDeeM modifies droplet-based 10x Multiome using whole cells and conditions that retain mitochondrial DNA while preserving RNA and ATAC libraries.
- 🟢 Tiled mtDNA probes hybrid-capture a third, deeply sequenced library carrying the same cell barcodes.
- 🟢 Cell barcode plus mtDNA fragment endpoints act as endogenous molecular identifiers for consensus error correction.
- 🟢 The article's [Supplementary Data 1](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41586-024-07066-z/MediaObjects/41586_2024_7066_MOESM5_ESM.xlsx) contains a `Primers` sheet and eight mtDNA-probe sheets. It publishes the individual probes and the `Nextera_N701`–`Nextera_N706`, P5, P7 and `Hash-Spikin primer` sequences. The schematic lists the 552 published human probe sequences in worksheet order (138, 136, 142 and 136 rows for pools 1–4). It illustrates one inferred contact using the first probe in the first pool. The four mouse pools remain in the workbook.
- 🟢 The separate supplementary protocol specifies four staggered probe pools for each mtDNA capture, post-capture PCR with P5/P7, and paired-end sequencing of the mtDNA branch (R1 150, i7 8, i5 24, R2 150 cycles). It also prints optional HTO-additive and Hash-primer oligos and a generic `N701`–`N712` primer pattern.
- 🟡 The published supplements disagree: the ReDeeM protocol (extracted lines 64–65) says probe sequences were forthcoming and describes four sets of 137 100-nt probes; Supplementary Methods (lines 456–465) describe 138 biotinylated 120-nt oligos per set. Supplementary Data 1 instead gives the individual probe bases, mostly 120 nt, with varying row counts across all eight human/mouse sheets and a few shorter human v1 rows. The page uses that workbook for sequence identities; its plain base strings do not independently establish synthesis modifications or per-sample pool assignment.
- 🟢 The exact cited [10x CG000338 Rev B guide mirrored as its original PDF](https://raw.githubusercontent.com/Teichlab/scg_lib_structs/master/data/10X-Genomics/CG000338_ChromiumNextGEM_Multiome_ATAC_GEX_User_Guide_RevB.pdf), Appendix “Sequences” (locally extracted lines 5659–5705), prints the fixed RNA and ATAC gel-bead oligo scaffolds and final library shells. Thus the fixed commercial arms are published, even though the ReDeeM supplement names them only by reagent.
- 🟢 The ReDeeM Supplementary Methods (lines 433–440) cite CG000338 **Rev A** for GEM generation and RNA library preparation, while the separate author protocol (lines 144–156 and 416) cites **Rev B** for those steps. Both guides are now available: their Sequences appendices (Rev A lines 5632–5688; Rev B lines 5659–5712) print identical fixed bead arms and final ATAC/GEX layouts. Which revision was followed in each experiment and any procedural differences remain unresolved.
- 🟢 Model correction (bounded pass 2026-10-17): all three final libraries were previously generic shells, and the mtDNA library was drawn as a TruSeq library with a dA junction and a 10-base cell barcode inside the insert. The mtDNA library is captured from the indexed ATAC library, so it now uses the CG000338 Rev A ATAC layout: `5′-AATGATACGGCGACCACCGAGATCTACAC-N16-CGCGTCTG-TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG-insert-CTGTCTCTTATACACATCTCCGAGCCCACGAGAC-N8-ATCTCGTATGCCGTCTTCTGCTTG`. Here the i7 N8 is the ReDeeM Nextera N70X index rather than a 10x sample index. The RNA library uses the Rev A gene-expression layout: P5 arm `AATGATACGGCGACCACCGAGATCT`, N10 i5, TruSeq Read 1, 16-base barcode, 12-base UMI, T30VN, cDNA, TruSeq Read 2, N10 i7, P7.
- 🟢 Supplementary Methods ("Single-cell joint RNA and ATAC library preparation", extracted lines 431–451): the pre-amplified product was eluted in 100 µl. A 35 µl aliquot went to RNA library Steps 6–7. For the ATAC library, 8 × 50 µl PCRs each used 5 µl pre-amp, NEBNext HF master mix, 2.4 µl 10 µM Nextera N70X (Supplementary Data 1), 2.4 µl 10x SI PCR Primer B (PN-2000128) and SYBR Green, for 6–12 cycles, followed by SPRI 0.4×–1.55× (2,000–4,000 ng). The exact SI PCR Primer B species/native first-cycle geometry remain unassigned; actual incoming material is retained.
- 🟢 Supplementary Data 1 `Primers` sheet: N70X = `CAAGCAGAAGACGGCATACGAGAT[8-nt]GTCTCGTGGGCTCGG` with indexes N701 TCGCCTTA, N702 CTAGTACG, N703 TTCTGCCT, N704 GCTCAGGA, N705 AGGAGTCC, N706 CATGCCTA; P5 `AATGATACGGCGACCACCGAGA`; P7 `CAAGCAGAAGACGGCATACGAGAT`; `Hash-Spikin primer` `GTGACTGGAGTTCAGACGTGTGCTCTTCCGAT*C*T`.
- 🟢 Capture (Supplementary Methods lines 453–470): for each probe set, 500 ng ATAC library is combined with Cot DNA and purified by SPRI, then eluted in hybridization buffer, enhancer, probe set and xGen Universal Blockers NXT; 95 °C 30 s, then 65 °C 16 h. Streptavidin Dynabeads capture and xGen washes follow on day 2. The washed beads go straight into 3–5 cycles of KAPA HiFi PCR with P5/P7, and the four reactions are pooled and purified with 1.6× SPRI.
- 🟡 Published discrepancy in read lengths: Supplementary Methods say all three libraries were sequenced on NovaSeq S4 300-cycle kits as Read1 149, i7 8, i5 24, Read2 149. The protocol recommends R1 150, i7 8, i5 24, R2 150 for ATAC/mtDNA and R1 28, i7 10, i5 10, R2 90 for RNA. The page uses 149/8/24/149 for the ATAC and mtDNA libraries and assigns no RNA cycle counts.
- 🟡 Remaining modelling limits: the actual mixed-input pre-amplification PCR and RNA Steps6–7 retain explicit native primer/end-assembly boundaries. The Tn5 transposon adapters are named only by reagent. PCR duplexes are not reconstructed.
- 🟢 Supplementary Methods lines 453–470 specify four **biotinylated** mtDNA-probe pools, hybridization to the ATAC library, streptavidin-bead capture and post-capture PCR. The [current IDT xGen Hybridization and Wash v2 guide](https://sfvideo.blob.core.windows.net/sitefinity/docs/default-source/protocol/xgen-hybridization-capture-of-dna-libraries-protocol.pdf?sfvrsn=9da6e007_29) corroborates the 5′-biotin/streptavidin mechanism; its 2025 revision does not establish which vendor protocol revision the 2024 study used.
- 🟢 Supplementary Methods lines 441–464 identify the **amplified, indexed ATAC library product** as the mtDNA-hybridization input (500 ng for each of four probe pools). The graph therefore splits that library into an ATAC sequencing aliquot and a mtDNA capture aliquot; mtDNA is not a separate product before ATAC indexing.
- 🟢 The defining article's CRISPR lineage-tracing extension (JATS Methods, “CRISPR lineage-tracing experiment with ReDeeM”) prints `oDYT023`–`oDYT038` target-site PCR primer templates with Illumina-compatible arms and variable sample indices. Those primers make an **additional target-site library** for that experiment; they are not the mtDNA capture probes or the standard ReDeeM ATAC/GEX index oligos. Their presence must not be mistaken for a missing core ReDeeM primer inventory.
- 🟢 The defining article cites Lareau *et al.*'s mtscATAC-seq and Mimitou *et al.*'s DOGMA-seq for the whole-cell fixation/permeabilization premise. The DOGMA original reports mtDNA retention after mild permeabilization, while its antibody bridge oligos belong to a different branch and are not part of ReDeeM. The full Lareau predecessor and its linked methods remain a source-review blocker in the current bundle.

## Protocol boundary

ReDeeM captures mtDNA from Multiome material; MAESTER instead enriches mitochondrial transcripts from scRNA-seq cDNA.

## Native graph migration — 2026-10-18 batch04

Three originals were inspected: published Supplementary Methods, Supplementary Data1 and the explicitly cited CG000338RevA guide. The original printed RevA identity and Sequences appendix were checked; no newer export or RevB procedure supplies an unknown native state. Whole-cell nuclear DNA, mtDNA and RNA are independent populations. GEM-derived ss cDNA precedes actual mixed-input preamp PCR. The source100µl eluate yields40µl across eight ATAC reactions and35µl RNA input; both aliquots retain mixed populations and the remaining25µl has unassigned handling. Capture denatures already indexed ATAC DNA; bead-selected DNA strands, independent probes and carried background form the actual post-capture PCR substrate. The mature endpoint is not its own input. Source N70X and P5/P7 primers, RevA physical structures and ATAC/mtDNA149/8/24/149 remain. The existing probe-count/length, RevA/RevB and RNA-run discrepancies remain public. RNA cycle acquisition is not assigned by a generic all-primers default. Physical10nt GEX indices remain distinct from conflicting acquired masks. Endogenous UMI is a computational barcode/start/end combination, not a physically added sequence.

The local curator-written review target tuple is independent of graph contents. This capped pass does not complete the missing-information audit and accepts no source-absence claim.

### RNA finishing implementation correction

The RNA branch now exposes the already source-named sequence of cDNA PCR, fragmentation, end repair, dA-tailing, adapter ligation and sample-index PCR. Each reaction receives the actual preceding mixed population or fragment state. Unknown historical primer species and complete native first-cycle/adapter geometry remain unassigned; they do not collapse the known order into one kit step. Known cell-barcode and UMI lineage stays on barcode-retaining fragment classes, with other fragment classes carried separately. Opposed3′dA overhangs use derived complementary strands without assigning5′phosphorylation. No additional cleanup, kit condition, source reading or physical modality purification is introduced. The molecular panels follow chemical phases of the source preparation, rather than asserting additional tube transfers.

A GEM-boundary annotation distinguishes copied cDNA from the native RNA template: the latter's persistence, degradation and physical partition through GEM/post-GEM cleanup remain unassigned. Published run/revision/probe discrepancies are unchanged. This implementation-only correction references the three-original migration scope above; zero originals were re-read.

## Bounded RNA-adapter review — 2026-12-03

The ReDeeM Supplementary Methods refer the RNA branch to CG000338 Rev A
Steps 6–7. Rev A and Rev B Steps 7.1–7.3 both identify the cDNA end
repair and dA-tailing steps followed by ligation with Adaptor Oligos
PN 2000094. This supports an inferred compatible 3′ dT at the donor end.
The graph now displays that end against the two source dA-tailed cDNA
ends and marks the local junctions before index PCR, while preserving
barcode and UMI lineage on the tracked fragment class. Exact adaptor
strands, end modifications, and study-specific amplification geometry
remain unresolved. Agreement about this operation does not settle the
revision or sequencing-mask discrepancies.
[10x CG000338 Rev B original guide](https://raw.githubusercontent.com/Teichlab/scg_lib_structs/master/data/10X-Genomics/CG000338_ChromiumNextGEM_Multiome_ATAC_GEX_User_Guide_RevB.pdf)

No public reads were sampled.


## Post-GEM recovery before pre-amplification

The published Supplementary Methods delegate the post-GEM cleanup to
CG000338 Rev A Step 3. The graph now follows the Recovery Agent phase
separation, MyOne SILANE cleanup, and SPRIselect cleanup before
pre-amplification. It preserves the matched cDNA and ATAC DNA population
through the retained fractions. Native RNA partition and exact recovery
remain open. The separate ReDeeM protocol cites Rev B for this step, so
the schematic attributes this workup specifically to the Rev A route.

The published Supplementary Methods refer GEM generation to CG000338
Rev A, while the supplementary ReDeeM protocol step 18 cites Rev B.
Rev A §2.4 places recovery of intact GEMs from the chip wells into a
chilled tube strip before incubation. The diagram shows partitioning
and this reference transfer separately. Native barcoding geometry and
the experiment-specific guide revision remain unresolved.

### Four capture reactions feed the mitochondrial library pool

Supplementary protocol steps 28–33 divide a sample’s indexed ATAC library
into four aliquots for mitoV1–V4 capture. Each bead-retained route goes to its
own monitored PCR. The four outputs are then pooled for SPRI purification.
Probe-specific captured molecules and their relative recovery remain open.
[Published article and supplementary protocol](https://doi.org/10.1038/s41586-024-07066-z)

## Primer and adaptor identities (2026-12-20)

🟡 CG000338 Rev A names, but does not print, 10x Adaptor Oligos PN 2000094, cDNA Primers
PN 2000089 and SI PCR Primer B PN 2000128. The same part numbers are printed in other
10x guides read on this date: CG000315 Rev E Appendix p. 62 (PN 2000094: long strand
`GATCGGAAGAGCACACGTCTGAACTCCAGTCAC` with 3′-`TCTAGCCTTCTCG`-5′), CG000331 Rev E
Appendix Step 2.2 (PN 2000089: forward `CTACACGACGCTCTTCCGATCT`, reverse
`AAGCAGTGGTATCAACGCAGAG`) and CG000168 Rev A Step 4.1 (PN 2000128:
`AATGATACGGCGACCACCGAGA`). The page draws them as catalogue-linked, inferred strands; the
adaptor appears as a Y-shaped end on both sides of the dA-tailed RNA-derived fragment.
10x does not print the 5′ phosphate or other terminal modifications. Dual Index TT Set A
primers are drawn as inferred P5/P7 + 10-nt index + TruSeq-type arms from the Rev A
appendix library. 🔴 Pre-Amp Primers PN 2000271 are printed in none of the documents read.
Primer contacts on the mixed pre-amplification pool are not drawn.
