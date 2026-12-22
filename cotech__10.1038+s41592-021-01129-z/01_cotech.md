# CoTECH

**Defining paper:** Xiong et al., *Nature Methods* (2021), doi:10.1038/s41592-021-01129-z.

## Sources read

- 🟢 Version-of-record Extended Data Fig. 1a–b, original labelled image. The figure gives the selected productive DNA and RNA library structures and both outer primer sequences. [Published figure](https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fs41592-021-01129-z/MediaObjects/41592_2021_1129_Fig7_ESM.jpg)
- 🟢 Luo et al., *CoTECH for single-cell joint detection of transcriptome and chromatin occupancy*, Protocol Exchange v1, DOI 10.21203/rs.3.pex-1300/v1. The original 14-page attachment confirms the shared and branch-specific preparation steps, including post-tagmentation detergent quenching in the transcript branch and the retained gel size window. [Original protocol attachment](https://assets-eu.researchsquare.com/files/pex-1300/v1/5051bf69-aad1-4bd6-9d02-456fbabe5e22.pdf)
- 🟢 Full publisher article, *Nature Methods* 18, 652–660. The Methods identify the shared release and preamplification, the connector-primer addition, two 5 µl branches and first-round chromatin primer digestion. The selected route follows the final Methods where the v1 procedure gives a different cell count, release schedule or PCR enzyme. [Publisher PDF](https://link.springer.com/content/pdf/10.1038/s41592-021-01129-z.pdf)
- 🟢 Published Supplementary Table 1 (Springer `MOESM3` XLSX): sheets `Custom_primers`
  (text lines 1–11), `PA-Tn5_barcodes` (12–63), `barcoded_oligo_dT` (64–162),
  `Nextera_index` (163–188), `Truseq_index` (189–).
- Historical only: bioRxiv preprint 10.1101/2020.10.15.339226v1, once used provisionally for step order. The recovered published Methods establish the current preparation scope.

## Historical provisional molecular interpretation (superseded by batch09 below)

🟢 (Table S1) Each PA-T5 and PA-T7 barcode primer is "annealed with TnExtMErev_primer, then
assembled with PA-Tn5"; the common annealing oligo is printed `5Phos/CTGTCTCTTATACACATCT`.
🟡 (preprint lines 159–161) each first-round well receives a unique T5/T7 combination, so
the chromatin first-round identity is the pair of T5 and T7 barcodes.

🟢 (Table S1) RT uses well-barcoded oligo dT (`RT-barcode_01`–`96`) with a `D` UMI window,
and a template-switch oligo `AAGCAGTGGTATCAACGCAGAGTACATrGrG+G`. 🟢 The printed example directly contains an8base RTbarcode and D8 UMI; this molecular width does not establish acquired sequencing cycles.

🟡 (preprint lines 164–172, 349–358) Cells are pooled and redistributed into secondary
96-/384-well plates, both branches are preamplified, purified with AMPure XP and split in
halves. The RNA half is tagmented by Tn5 and its 3′ end is amplified "introducing a second
round of RNA index"; the DNA half is amplified with "a pair of common adaptor primers in
the first round and a pair of well-specific indexing primers in the second round of PCR".

**Model correction (this round):** the previous page attached the second-round index at
redistribution and labelled the library index a sample index. The second combinatorial
coordinate is the secondary well's library-PCR index; it is now a cell-barcode feature
added in `dna_pcr2` and `rna_pcr`. Barcode collisions were previously modelled as a
physically discarded waste product; they are a computational exclusion and were removed
from the physical graph.

## Oligos (verbatim from published Table S1)

🟢 `Mosaic-A_primer (MEA)` `TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG`; common annealing primer
`5Phos/CTGTCTCTTATACACATCT`; TSO `AAGCAGTGGTATCAACGCAGAGTACATrGrG+G`; IS primer
`AAGCAGTGGTATCAACGCAGAGT`; P2 primer `GTGACTGGAGTTCAGACGTGTGCTCTTCCGATC`; connector A
`TCGTCGGCAGCGTCTCCACGC`; connector B `GTCTCGTGGGCTCGGCTGTCC`; TruSeq 1st-round forward
`ACACTCTTTCCCTACACGACGCTCTTCCGATCTTCGTCGGCAGCGTCTCCACGC` and reverse
`GACTGGAGTTCAGACGTGTGCTCTTCCGATCTGTCTCGTGGGCTCGGCTGTCCC`.

🟢 T5-1 `TCGTCGGCAGCGTCTCCACGCTATAGCCTGCGATCGAGGACGGCAGATGTGTATAAGAGACAG` (24 T5 entries),
T7-1 `GTCTCGTGGGCTCGGCTGTCCCTGTCCCGAGTAATCACCGTCTCCGCCTCAGATGTGTATAAGAGACAG` (25 T7 entries),
`RT-barcode_01` `TCAGACGTGTGCTCTTCCGATCTAACGTGATDDDDDDDDttttttttttttttttttttttttt`
(96 entries). Index families: Nextera i5 N501–N526, TruSeq i5 501–516, TruSeq i7 701–708.
The self-test checks the displayed oligos against the workbook text when present.

## Published library molecules and read roles

- **Chromatin.** Gap-completed chromatin carries T5 at one end and T7 at the other. The first PCR uses the Table S1 connector-recognizing primers to add TruSeq arms. The second PCR adds indexed P5 and P7. The example uses printed TruSeq-502 and TruSeq-702. Read 1 enters through the T5-side connector and barcode. Read 2 enters through the T7-side connector and barcode.
- **Transcript.** The printed oligo(dT) contributes the separate first-well RT barcode, D8 UMI and poly(dT). Template switching adds the IS landing site to the other end. The first IS copy provides the P2 footprint. MEA tagmentation gives the selected fragment a Nextera end while preserving its RT-derived end. The final example uses printed Nextera i5-N502 and TruSeq-702. Read 1 enters the MEA-side insert, and Read 2 sees the RT barcode and UMI toward the transcript's copied 3′ end.
- Both preparations carry eight-base i5 and i7 windows installed in the finishing PCR. The paper's figure legend explicitly specifies 150 bases per mate. The examples select members from the source table. The actual run's index assignments, exact index-cycle settings, and direction of i5 processing remain open.
- In Fig. 1a the pictured first-round DNA reverse oligo ends in `…CTGTCCCTGT`. The table's order ends in `…CTGTCCC`. The extra three bases in the figure extend the same T7 footprint and do not change the represented PCR product. The model uses the workbook order and preserves both readings here.

The published Methods place the IS/P2 preamplification before addition of connector A and B. The recovered 10.5 µl common eluate supplies 5 µl to each branch. The chromatin library uses Exonuclease I after its first enrichment PCR and before sample indexing. In the transcript branch, SDS/BSA after tagmentation is followed by Triton X-100 before library PCR. Both finishes retain the 400–1000 bp gel fraction and use post-gel beads. The published analysis uses Cutadapt for both preparations and aligns transcript Read 1 alone. The opened workflow distinguishes those computational decisions from the two paired-end acquisitions shown in Extended Data Fig. 1. The native occupied contacts in the mixed preparation and relative recovery of alternative molecular products remain open. [Publisher PDF](https://link.springer.com/content/pdf/10.1038/s41592-021-01129-z.pdf)

## Bounded native migration — 2026-10-18 batch09

Inspected 2 originals: Published SpringerMOESM3 SupplementaryTable1 Custom_primers1–11, PA-Tn5barcode/exampleT5/T7rows12–63, RTbarcode01/D8/polyTexample64onward and indexfamilyheadings; publishedMOESM1 SupplementaryNotes opening/entire shortNotes text comparing assay modalities/countingintronicRNA. Manifest originalidentities checked. OfficialNature definingarticle attempted once; nonretryableidpredirect, not read or counted. Mandatory bundle scraper/hits/modifications reviewed.

Removed multimodal_protocols Definition/ident, chain/role_library and active supersededpreprint order. SourceTable1 exact duplex transfer/common strands, RTprimer withD8 and sourceTSOrGrG+G are local structuredinputs. Conditional nativefirstwell/commonprocessing/precursor boundaries explicitly state publishedMethods/order unread; no preprint enzyme/primer assignment promoted. Mixed DNA/RNA class Scenes, actual incoming source-bounded ss/referencePCRsubstrates and residualoriginal lineage replace false DNA/RNA chains and expected-endpoint templates. Both endpoints preserve knownT5/T7orRT/UMI features; secondarywell width/run unknown. This is a sourcecomponent migration with unverified complete execution sequence, not full published chemistry validation.

Deferred: Published definingMethods including actual operationorder/reagent assignments, preamp/pooling/redistribution/recovery and RNA/DNA precursor formation; Cited CoBATCH/predecessor and native exact first-cycle strand geometry; Native secondarywell indexassignment/member/width and actual read/indexacquisition; sourceavailability unresolved, no accepted absence. This capped pass does not accept source-wide absence or establish complete experimental validation. Earlier dated/provisional interpretations above are historical; this entry describes the current source scope.


## Published first-well order

The [authors’ CoTECH protocol v1](https://www.protocols.io/view/cotech-for-single-cell-joint-detection-of-transcri-14egn9krzl5d/v1)
lists antibody and pA–Tn5 binding, targeted tagmentation, then
reverse transcription before cell redistribution. Published
Extended Data Fig. 1 describes the DNA tagmentation and modified
Smart-seq2 RNA capture routes. Supplementary Table 1 supplies the
first-well transfer oligos, barcoded oligo(dT), and template-switch
oligo. The model now shows tagged chromatin and still-native RNA
before the RNA is copied. The inferred cDNA panel retains the
printed RT barcode and D8 UMI.

The readable v1 text establishes this local order. Its linked
archival PDF and the full defining Methods remain unresolved in
this audit. The model leaves loading combinations, exact reaction
conditions, shared preamplification, and conditional branch inputs
open.

Published Extended Data Fig. 1 supports two DNA enrichment PCR rounds and MEA tagmentation of preamplified cDNA in the RNA route. The model now represents these operations before the branch-specific final amplification. Extended Data Fig. 3a identifies IS and P2 for cDNA preamplification in the K562 comparison. The graph adds that reported PCR while leaving first-copy geometry and branch allocation open. The figure also describes a separate comparison with additional DNA preamplification. [Xiong et al., Extended Data Fig. 1](https://www.nature.com/articles/s41592-021-01129-z)
