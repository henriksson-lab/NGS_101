# 10x Chromium Single Cell Multiome ATAC + Gene Expression — research notes

## 1. What it is

The commercial Multiome assay jointly measures open chromatin and polyadenylated RNA from the same nucleus. Bulk nuclear tagmentation precedes GEM partitioning; the GEM barcode is then incorporated into both the ATAC and gene-expression products.

## 2. Sources read

- 🟢 10x Genomics, *Chromium Next GEM Single Cell Multiome ATAC + Gene Expression User Guide*, CG000338 Rev G (2024): [current support page](https://www.10xgenomics.com/support/instruments/chromium-x-series/chromium-next-gem-single-cell-multiome-atac-plus-gene-expression-reagent-kits-user-guide).
- 🟢 The guide's workflow, library diagrams and sequencing section establish bulk tagmentation, GEM barcoding, the two library branches, and their read roles.

## 3. Construct-changing steps

🟢 CG000338 Rev G Introduction (txt lines 1330–1400) and Steps 1–7 (lines 2100–4910):

1. Transposition in bulk nuclei: ATAC Buffer B + ATAC Enzyme B PN-2000265, 37 °C 60 min.
2. GEM generation on Chip J; Master Mix = Barcoding Reagent Mix, Template Switch Oligo
   PN-3000228, Reducing Agent B, Barcoding Enzyme Mix (reagent list lines 321–357, 2360–2390).
3. GEM incubation 37 °C 45 min, 25 °C 30 min, then Quenching Agent PN-2000269. One
   incubation produces barcoded cDNA (oligo-dT bead oligo + TSO) and 10x barcoded DNA from
   the transposed fragments (P5/barcode/spacer bead oligo). 🔴 The guide does not describe
   how the ATAC bead oligo is joined to the s5 end; the page draws a warned unresolved step.
4. Dynabeads MyOne SILANE then SPRIselect cleanup.
5. One pooled Pre-Amplification PCR (Pre-Amp Mix + Pre-Amp Primers PN-2000271; 72 °C 5 min,
   98 °C 3 min, 7 × [98 °C 20 s, 63 °C 30 s, 72 °C 1 min]) "to fill gaps" and amplify both
   modalities. 🔴 primer bases not printed.
6. Split: 40 µl to ATAC Sample Index PCR (SI-PCR Primer B + Single Index N Set A; 98/67/72 °C),
   35 µl to cDNA amplification (cDNA Primers PN-2000089; 63 °C anneal). Store the remaining
   preamplified product at −20 °C for potential additional libraries.
7. GEX starts with 10 µl from the 40 µl amplified cDNA eluate recovered by SPRIselect.
   A separate 1 µl sample provides the Bioanalyzer yield estimate for choosing the sample-index
   PCR cycle count. The production aliquot undergoes fragmentation + end repair + A-tailing, Adaptor Oligos PN-2000094 ligation, Dual Index
   TT Set A PCR (54 °C anneal). 🔴 Rev G does not print the adaptor strands; 🟡 the same
   catalogue part is printed in CG000315 Rev E (see §4).

Sequencing (lines 5145–5285): ATAC Read 1N 50, i7 8, i5 24 (8-nt spacer + 16-nt barcode; NextSeq
500/550 need a custom recipe with 8 dark cycles), Read 2N 49; GEX 28/10/10/90. 🟢

## 4. Evidence boundary

🟢 CG000338 Rev G Appendix pp. 80–81 prints the complete constant structure of both gel
bead oligos and both final libraries. The page now transcribes the GEX Read-1 arm,
16-base barcode, 12-base UMI, T30VN, dual 10-base sample indices, and the ATAC P5/barcode/
`CGCGTCTG`/s5/ME and s7/8-base-index/P7 shell exactly. Variable barcode, UMI and index
windows are structured placeholders, not inferred sequence. 🔴 The ATAC joining reagent
(if any splint) and the kit reaction-mixture oligos (transposon, TSO, Pre-Amp, cDNA,
adaptor and index primers) are not printed in Rev G.

### Guide-revision discrepancy

🟢 CG000338 Rev B Appendix p. 80 prints the gene-expression final library's 5′ P5 arm
as `AATGATACGGCGACCACCGAGATCT` before the `N10` i5 index. The ATAC gel-bead and
library lines on that same page include the following `ACAC`; Rev F and Rev G Appendix
pp. 80–81 also print the full `AATGATACGGCGACCACCGAGATCTACAC` in the
gene-expression library. 🟡 The model uses the full Rev G P5 arm, supported by the
other lines and canonical Illumina P5. 🔴 10x does not state whether Rev B's shorter
gene-expression line was a diagram error or represented a reagent variant.

## 5. Bounded source pass 2026-10-17 (round breadth-first-06)

Read CG000338 Rev G (reagent lists, Steps 1–7, Sequencing, Appendix pp. 80–81) and
CG000168 Rev A Appendix Step 4.1 for the SI-PCR Primer B part number. Model corrections:

- Graph order now follows Rev G: both GEM reactions, quench/cleanup and one pooled
  Pre-Amplification PCR precede the ATAC/cDNA split (the model had split before RT and
  had no pre-amplification, cDNA amplification, fragmentation or adaptor ligation).
- Template Switch Oligo, Pre-Amp Primers, cDNA Primers and Adaptor Oligos are declared by
  part number with unavailable bases/geometry; the ATAC bead join is a warned unresolved
  step rather than an extension by an undocumented "bridge oligo".
- The ATAC PCR geometry no longer claims that CG000338 prints the P5-side primer; SI-PCR
  Primer B is catalog-linked to its CG000168 Rev A sequence (same PN-2000128). 🟡
- Acquired cycles added: ATAC 50/8/24/49 (i5 reads spacer then barcode) and GEX 28/10/10/90. 🟢
- Same-adaptor tagmentation products and empty/multiplet GEMs now have unresolved fates
  instead of physical discard.

Still open: transposon and kit oligo bases; ATAC bead joining chemistry; identity of
Pre-Amp primer ends; CG000338 Rev B/F step differences beyond the Appendix comparison.

## Source-owned validation migration, 2026-10-18

Removed shared PCR-finishing recipe and its final-product primer-site assumptions. All four PCR geometries now refer to their actual preceding recovered/split/adapted inputs; the ATAC/GEX index PCRs remain explicitly unavailable because complete physical primers/precursors are unassigned, instead of claiming exact sites from the completed final library. The two local sequencing terminals retain source ATAC50/8/24/49 and GEX28/10/10/90 plans; the ATAC NextSeq500/5508dark+16reported cycle caveat is explicit. SI-PCRPrimerB is a source-qualified catalog-linked input with a direct predecessor-original transcription check. Same-end/GEM candidate classes have molecular unresolved fates, and the existing four-P5-base source-discrepancy notice remains. Known T30 is now a concrete segment separate from the two-base VN anchor, preserving sequence and exact lengths rather than treating all32positions as placeholders.

Source scope: 10x CG000338 RevG original: §5.1 SI-PCRPrimerB PN-2000128, §7.5 TT sample-index PCR, sequencing tables around lines5150–5178 and Appendix pp80–81 around lines5890–5950; catalog-linked CG000168 RevA Appendix SI-PCRPrimerB line3411. Existing RevB/RevG discrepancy source checks rerun without replacing their prior located reviews.

Deferred: Physical Pre-AmpPrimers PN-2000271 and cDNA/index primer mixtures, full transposome/adaptor states and ATAC barcode-joining mechanism remain unassigned; Complete intermediate PCR products and input-output molecular relations remain unresolved; RevB/RevF guide differences beyond the existing scoped P5 discrepancy were not re-reviewed; later revisions are not substitutes for cited RevG. This bounded check establishes neither complete chemistry validation nor confirmed source absence.

## Joint gap fill and preamplification

CG000338 Rev G Step 4 describes filling gaps and amplifying both
modalities. Step 4.2 gives an initial 72 °C hold followed by seven
cycles. The graph shows the local inferred ATAC gap changing across the
hold and preserves barcoded cDNA in the same preparation. Cycling consumes
that mixed product with the same reagent inventory. The gap diagram is
symbolic. PN-2000271 is one named stock, and individual primer sequences
and template landings remain unassigned.

CG000338 Rev G separates quenching at the end of Step 2 from Recovery
Agent phase separation, Dynabeads MyOne SILANE purification (Step 3.1),
and SPRIselect cleanup (Step 3.2). The schematic follows the aqueous
mixture through both bead cleanups into preamplification. The removed
oil phase and the two cleanup rejects are accounted for separately.
Relative recovery of ATAC and cDNA products remains unassigned.

🟢 CG000338 Rev G §§5.3 and 7.7 specify separate Bioanalyzer sizing allocations: 1 µL ATAC library and 1 µL of 1:3 diluted gene-expression library. Appendix quantification starts with 2 µL of each library stock for KAPA qPCR. Page 71 permits combining the Multiome ATAC library with other ATAC libraries in forward-strand Illumina workflows and describes gene-expression pooling based on cell numbers and required read depth. Samples sharing an index must remain in separate lanes.

### Recovery-well transfer before GEM incubation

CG000338 Rev G §2.4 transfers intact GEMs from the recovery wells into the chilled incubation tube strip. The graph now separates chip partitioning from that transfer and uses the transferred mixed ATAC/RNA emulsion for incubation. The DNA barcode joining reagent and contact remain unassigned. [10x Multiome guide](https://www.10xgenomics.com/support/epi-multiome/documentation/steps/library-prep/chromium-next-gem-single-cell-multiome-atac-gene-expression-reagent-kits-user-guide)

## Index PCR primer families

CG000338 Rev G names the TT Set A plate PN-3000431 for GEX and the Single
Index N Set A plate PN-3000427 for ATAC. The same catalogue plates have
primer families printed in the
[CG000399 Rev B appendix](https://cdn.10xgenomics.com/image/upload/v1660261286/support-documents/CG000399_ChromiumNextGEMSingleCell3-_LT_v3.1_RevB.pdf#page=63)
and the [CG000496 Rev B appendix](https://assets.ctfassets.net/an68im79xiti/1ODkFaTHtzqZSdpDIj6634/1e9e1a9a6b4e4f341ee9d514560cb2d1/CG000496_Chromium_NextGEM_SingleCell_ATAC_ReagentKits_v2_UserGuide_RevB.pdf#page=52),
respectively. The GEX pair has two ten-base index windows. The ATAC reverse
family has an eight-base window and the Nextera S7 landing arm. Rev G
specifies four i7 sequences in an ATAC well. The model leaves well choice,
native precursor occupancy and the earlier preamplification primer
assignments open.
## 2026-12-13 direct preview

CG000338 Rev G, Introduction pp. 17–19 and Appendix p. 81, establish the
two GEM outputs, the shared preamplification, the two ordered bead
oligos and the final library sequences. The open workflow now follows
those bead-derived intervals into the GEM and preamplified products.
The ATAC view uses a representative S5/S7 product inferred from the
final architecture and a standard Tn5 stagger. The tests compare the
retained interval before indexing with the guide's final ATAC layout.
The native join between the ATAC bead spacer and the transposed
fragment remains unproved.

CG000331 Rev E, Appendix, Step 2.2 (lines 6814–6825), prints the same
PN-2000089 cDNA primer pair. Its partial Read 1 arm matches the Multiome
GEX bead oligo. The model uses the reverse primer to bound a candidate
cDNA footprint. The barcode-bearing fragment retains the partial
Read 1, barcode, UMI and poly(dT) intervals through fragmentation.
GEX adaptor (2026-12-20): 🟡 CG000315 Rev E, Appendix p. 62 (Protocol
Step 3.3) prints the same catalogue part, Adaptor Oligos PN-2000094:
`5′-GATCGGAAGAGCACACGTCTGAACTCCAGTCAC-3′` (Partial Read 2) paired with
`3′-TCTAGCCTTCTCG-5′`, a 3′-dT overhang that ligates to the dA-tailed
cDNA end. The page draws this same-part adaptor, the cohesive dA/dT
junction and the sealed product, marked inferred by catalogue number.
The Read 2 arm matches the Rev G final library. With both ends of the
ligated precursor known, the Dual Index TT Set A primers have exact
inward footprints: the 13-base i5 3′ overlap with the bead partial Read 1
and the 22-base i7 arm complementary to the adaptor long strand.

Pre-Amp Primers PN-2000271 (🔴): CG000338 Rev B, F and G name the stock
only by part number and print no oligo sequences; it is specific to the
Multiome kit, so no same-part print exists in the other 10x guides
inspected. Its contacts on the two branches are therefore not drawn.

The final panels are independent guide references. The page is a direct
preview pending evidence for the transitions above.


### 2026-12-21 source triage

The source review no longer lists the internal bridge/barcoding reagent
as an unavailable source. No 10x document discloses that formulation,
so it is recorded as an open question about an undisclosed vendor
component, not as a missing paper. The ATAC barcode join stays undrawn
and the page states that 10x does not describe it. The Pre-Amp Primers
(PN-2000271) are likewise unprinted; the pre-amplification PCR keeps its
documented primer exception. No outstanding source document blocks the
page.
