# ZipSeq — source notes

Defining paper: Hu et al., Nature Methods (2020), [doi:10.1038/s41592-020-0880-2](https://doi.org/10.1038/s41592-020-0880-2).

## Active capped migration, 2026-10-18

Three originals were inspected; this is a bounded implementation pass, not a complete review or accepted absence finding. The superseded preprint is historical evidence only. Its NPOM positions and the former conditional RPI endpoint are not active chemistry assignments.

- 🟢 Published PMC7891292 JATS oligonucleotide list lines118–166, tumor Methods272, Library Construction276 and read processing280; same original typeset PDF p12 oligo table inspected. The tumor anti-CD45 anchor is `Amine-C6–ATCCAG\iCy5\TTTTTTTTTTTTGATGTTGACGG`; antibody linkage, internal Cy5, RNA and zipcode are independent molecular entities. O1 caged strand is `CGATCTGTGGTTGCTACCCGTCAACATCAAAAAAAAAAAA`; blocker is `CGATCTGTGGTTGCTAC`. Zipcode1 is `GTAGCAACCACAGATCGCACCCGAGAATTCCATGATGC` plus28A. The8-base spatial identifier `CATGATGC` is distinct from the GEM cell barcode and UMI.
- 🟡 The published typeset table describes red NPOM-modified T marks, but the marks were not resolved in the inspected rendering. Positions remain unassigned; old preprint positions4/8/11/15 are not substituted. Illumination removes cages, retaining DNA sequence; blocking hybridizes carried zipcode and does not chemically destroy it.
- 🟢 Source tumor workflow: ssDNA/BSA block, anti-CD45 internal-Cy5 anchor stain1h4°C, washes, patterned365nm1000ms pulses, zipcode hybridization/blocking and repeated labeling; collagenaseI/IV plus mechanical dissociation, straining, live Cy5+ sort and PBS0.04%BSA wash; v3 GEM8k target. Empty/multiple GEM products have unresolved molecular fates; later RNA-cell whitelisting of zipcode counts is computational.
- 🟢 RNA and poly(A)-tailed zipcode DNA are copied in the same GEM with cell identifiers, amplified with partial SmallRNA Read2 additive, and physically split afterward: bead-bound transcript cDNA, decanted<200bp zipcode supernatant. Two successive3×SPRI zipcode recoveries precede CITE-class PCR. Templates, RNA, anchors/blockers and prior copies remain possible co-carried residual populations with unassigned partition/integrity.
- 🟢 Original 10x CG000183 RevA v3 guide: process steps2.2–3.6, sequencing section text4298ff and oligo appendix4880ff inspected. Transcript branch has fragmentation/endrepair/A-tailing, double-sided SPRI, adapter ligation, cleanup, sample-index PCR and final double-sided SPRI. The represented acquisition is28R1/8I1/91R2, cell16/UMI12. Other Hu experiments used v2; the exact experiment's guide revision remains unpinned. Appendix p. 54 shows the PN-2000094 adapter duplex with its single 3′ T overhang and the local dA-to-adapter junction. The full PCR primer identities remain open.
- 🟢 Original CITE-seq supplemental protocol2017-07-03, pp5–6/primer list, extracted225–285 and417–419 inspected: 10x PE1.0P5 plus TruSeqSmallRNA RPIx with KAPAHiFi. RPI1 transcription remains a source-reference check. Hu's exact CITE revision, additive strand and indexed member are deferred; the old6-position RPI shell is not imposed on the native library. Eight acquired I1 cycles do not establish the actual RPI molecular index width or zipcode Read2 entry.
- 🟢 The paper pools zipcode:associatedRNA libraries1:10molar, Bioanalyzer/qPCR, tumor NovaSeqSP. The graph represents one physical pool containing independent library populations, with positive source-guide acquisition and bounded native primer positions.

## Model and deferred scope

All PCRGeometry inputs are actual recovered copied/amplified or adapter-ligated precursors, never completed final duplex shells. The native post-GEM recovery before amplification is an explicit bounded boundary: detailed operations and molecular partition were not inspected within this frozen pass. Source-known recoveries are explicit; physical waste is limited to wash/selection fractions and the FACS-excluded gate. Native sample-index features remain unassigned-width roles. Exact NPOM positions, ordered additive/primer/adapter strands, CITE revision/RPI member and loaded zipcode sequencing oligo/entry remain open questions, not confirmed missing information. No extra source hunting occurred after the three-original cap.

Mandatory bundle scraper:1084hits in13files; large35MB2019 predecessor workbook skipped. Hits were pointers only; active bases were verified in the published oligo list. Historical source passes remain in catalogue/source_reviews.

## Tumor v3 post-GEM recovery

The published Library Construction paragraph (PMC7891292 JATS line 276)
delegates GEM-derived cDNA preparation to the applicable 10x protocol.
For the represented v3 branch, CG000183 Rev A §2.1 separates Recovery
Agent and partitioning oil from the aqueous material, then binds,
washes and elutes nucleic acids with SILANE beads. The graph now shows
those two cleanup phases before cDNA amplification. The recovered
transcript- and zipcode-derived copies share the same PCR input, with
molecular-class recovery and historical primer landings unassigned.

## Zipcode finishing primer reference

The published CITE-seq supplement (2017-07-11, pp. 5–6 and
oligonucleotides) lists RPIx and, for the 10x route, PE1.0 P5.
The RPI1 order also appears in the 2017-07-03 copy. Its terminal tract
matches a complementary interval in the published Zipcode 1 order and
includes the first two spatial-code bases. The page shows this local
reference conditional on retention of the interval through amplification
and recovery. The actual RPI member and physical PCR contacts still
depend on the study-specific primer and recovered product.
[CITE-seq published supplemental protocol](https://static-content.springer-cdn.net/esm/art%3A10.1038%2Fnmeth.4380/MediaObjects/41592_2017_BFnmeth4380_MOESM3_ESM.pdf)

The selected tumor protocol uses Chromium v3. CG000183 Rev A Appendix p. 54 prints PN-2000094 as a 32-base top strand ending `CAGTCA`, then shows `CAGTCAC` in its resulting construct. The later Chromium v3.1 Dual Index guide CG000315 Rev F Appendix, Step 3.3, prints the same part number with a 33-base top strand ending `CAGTCAC`. The schematic uses the v3 oligo list, and both guide figures support the same local cohesive end. The precise historical distal base remains open.

### Sequencing pool inputs

The sequencing pool carries the RNA and Zipcode library strands from their
respective production stocks after analytical aliquots have been allocated.
Any possible molecular companions follow those same stock views. The
pooling operation does not determine which companions are present.
[Published Methods, Library construction and sequencing](https://pmc.ncbi.nlm.nih.gov/articles/PMC7891292/)
