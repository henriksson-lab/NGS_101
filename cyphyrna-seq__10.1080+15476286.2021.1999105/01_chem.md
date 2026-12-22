# cyPhyRNA-seq

Olzog et al.2021, DOI https://doi.org/10.1080/15476286.2021.1999105 . Private capped source-qualified notes; no completed publication status or accepted absence conclusion.

🟢 Published VOR PMC8782182 Fig1/overview87–119 and Methods175–247 inspected, plus actual published supplementary DOCX TableS5 oligo rows directly checked in original XML table cells. The active library uses CEW316 preadenylated DNA with an8N UMI and Amino-C7 block, SSIVRT and a separate5′phosphate/Amino-C6 cDNA adapter. cP capture uses AtRNL AA and leaves a2′phosphate until Tpt1; the5′OH branch enriches RNA then ligates its3′OH with T4RNL2TKQ. Capture chemistry does not prove a cleavage product originated from a ribozyme.

The default local scope is the D.vulgaris two-adapter library. The spike-in circularization route, with actual hexaethylene-glycol spacers, is a separately documented branch whose complete geometry is deferred; its spacers are not erased to make an ordinary DNA circle. No source-family recipe imported.

Sources read were the published VOR Fig1/overview87–119 and Methods185–247, plus the published SupplementaryData DOCX TableS5. Original WordXML table cells were inspected for complete oligos and modifications. The full-cache scraper found24 candidates in three text files; uninspected data files are not represented as chemistry-reviewed.

The cP branch retains the PEG/NaCl supernatant before ethanol recovery. The5′OH branch uses RppH/Xrn1 enrichment and cleanup. Both retain the source tRNA-blocking hairpin CEW369 with5′P and3′P. CEW316 is a preadenylated DNA adapter with8N UMI and3′Amino-C7. AtRNLAA-mediated cP ligation leaves a junction2′phosphate, removed with Tpt1/NAD; the alternative5′OH-enriched branch ligates the same adapter onto RNA3′OH with T4RNL2TKQ. It does not directly ligate the adapter to the enriched5′OH end. Reactive background ends do not establish ribozyme origin.

RT uses CEW422, with a5′G outside its RA3-complementary binding core. Original RNA and DNA adapter templates remain before source NaOH hydrolysis and cDNA purification. The linear route retains CEW432's5′P and3′Amino-C6, followed by second-adapter ligation, explicit5µl PCR allocation and unresolved remainder,16cycle PhusionPCR, separate analytical gel aliquot, cleanup and HiSeqPE150 acquisition. The optional circular spike-in route retains both actual hexaethylene-glycol spacers in ordered CEW2 nodes and the covalently closed extended primer. It never flattens those linkers into ordinary DNA; polymerase traversal and complete circle/PCR geometry remain unassembled.

🟢 TableS5's reversePCR primer is written with a bare `Index`; the adjacent cell explicitly specifies six bases. Its whole fixed sequence is P7 + Index + GTGACTGGAGTTCCTTGGCACCCGAGAATTCCA. 🟡 The model represents that family as P7 + N6 + GTGACTGGAGTT + reverse-complement(RA3), with a structured sample-index feature; no actual member is assigned. The generic source parser does not expand bare Index. A single `pcr_reverse` family exemption was independently approved by the coordinator on2026-10-29 against original DOCX globalrow73/table5row46, all three cells, and independently confirmed by the DNA reviewer. A Source/have check reads the whole original row and adjacent width. The exemption does not cover any other oligo or imply an absence audit.

Nineteen local checks pass. Two-original capped reading leaves historical linked predecessors/vendor details and remaining data/validation sources deferred; no accepted absence, full source review or public promotion is claimed.

Independent review corrected circular-spike-in provenance: the source Methods explicitly add1ng self-cleaved/PAGE-purified HHR5′cP or twister3′5′OH fragment to1µg E.coli totalRNA before preparation. The graph now supplies that independent molecular RNA input and an actual pool before either enrichment. The D.vulgaris linear route has no invented spike input. Three focused provenance checks cover both enrichment branches and the endogenous route.

## PCR substrates and local contacts

In the linear route, CEW116 pairs within the ligated CEW432 region. The reverse primer matches a copy of the CEW422 RT-primer interval. The diagram shows those contacts on successive templates and preserves the UMI. In the separate circular spike-in route, PCR takes the intact spacer-bearing circle. Traversal of the two HEG spacers and the full amplicons remain open.

## Linear cDNA ligation junction

The published Methods sections “Reverse transcription and second
adapter-ligation by T4 RNL1” and “Library preparation for cyPhyRNA-seq”
(PMC8782182, JATS text lines 203–207 and 235–241) and Supplementary
Table S5 name the cDNA input and CEW432's 5′ phosphate and 3′ Amino-C6.
The linear model now displays the recovered single-stranded cDNA 3′ OH,
the adapter donor end, and the sealed junction on the representative
PCR-bound product. The cDNA terminal base and insert length are unassigned.
The endogenous sample in that path is *D. vulgaris* DSM 644.
[Published article and supplements](https://pmc.ncbi.nlm.nih.gov/articles/PMC8782182/)

The cited predecessor’s “Reverse transcription of tRNAs” section and Fig. 1
establish the two-ligation order and second ligation at the cDNA 3′ end.
Its preadenylated dideoxy-blocked linker and downstream indexing
preparation are specific to that study. The cyPhyRNA-seq model uses its
locally published phosphorylated CEW432. The upstream hairpin-blocking
delegate and any details needed to complete the sequencing-layout review
remain open. No reads were sampled.
[Pang et al., 2014](https://doi.org/10.1093/nar/gku945)

## CEW369 tRNA blocking contact

The main Results prints a 3′-NTGG overhang. Supplementary Figure S4
shows 3′-NGGT in the opposite drawing orientation to the Table S5
oligo, whose written 5′→3′ sequence ends in TGGN. The model uses the
ordered Table S5 sequence. Its TGG interval pairs with a mature tRNA
CCA terminus. The degenerate base aligns with the upstream discriminator
position and has no assigned identity. Cited LOTTE-seq Figure 1A shows
how the hairpin presents the tRNA 3′ OH beside the adapter 5′ phosphate.
The selected blocked product retains the adapter 3′ phosphate, and the
workup carries it as one class in the recovered mixture. The distinct
cyPhyRNA-seq conditions control the reaction shown.
[cyPhyRNA-seq article and supplement](https://doi.org/10.1080/15476286.2021.1999105) ·
[LOTTE-seq Figure 1A and Methods](https://doi.org/10.1080/15476286.2019.1664250)

## Circular spike-in PCR

Published Methods lines 211–215 and 239 supply the spacer-bearing circle and
the partial-adapter PCR for Amplicon-EZ. The original Table S5 orders
identify CEW317 and CEW318, with a six-base barcode in CEW318. The selected
circle and its CEW317 contact are explicit in both spike-in graphs. The
19-base CEW317 3′ arm is complementary to the end of the CEW432-derived DNA
node. Both hexaethylene glycol spacers stay in the template. The actual
CEW318 occupancy, polymerase traversal of the spacers, and amplified
product and service finishing remain open.

The original supplementary archive contains only the separately listed DOCX
and Supplementary File 1 XLSX. The workbook's eleven tabs summarize filtered
reads, peak counts and widths, coverage, scores and annotated peaks for the
two capture preparations. These are analysis outputs; their headers and
representative rows establish the scope of the workbook check.

### CEW422 annealing after adapter ligation

Supplementary Table S5 assigns CEW422 to the ligated 3′ adapter. On the
linear route, the primer pairs to the RA3 core with its leading G
unpaired. The model carries the selected primer-bearing cDNA with its
copied UMI and adapter prefix through RNA hydrolysis and gel recovery.
The extent of the native RNA copy remains open.
[Published article and Supplementary Table S5](https://pmc.ncbi.nlm.nih.gov/articles/PMC8782182/)

## Cited enzyme originals and finishing (2026-12-20)

The defining Methods cite Lama and Ryan 2016 (ref. 67) for adapter
adenylylation with TS2126 RNA ligase 1. Its Results, Fig. 1 and Materials
and Methods were read (PMC4691829). 🟢 A 5′-phosphorylated DNA adapter with a
3′ amino blocking group is converted to 5′-AppDNA with ATP. The 3′ block
prevents circularization, and conversion is about 95%, not complete. The
model therefore keeps residual 5′-phosphorylated adapter in the adenylylation
mixture. The local CEW316 has the same 5′ P / 3′ Amino-C7 design.

Viollet et al. 2011 (ref. 63, PMC3149579) identifies T4 RNL2 truncated KQ
(R55K/K227Q) and its reduced donor re-adenylation. That enzyme belongs to the
5′-OH branch, not to the cP linear route on the page. Steiger et al. 2001
(ref. 38) is cited only as the source of the pET-24b-TPT1 expression plasmid.
The Tpt1/NAD reaction is fully specified in the defining Methods, so this
citation is outside the procedural scope.

🟡 TruSeq Small RNA finishing and HiSeq sequencing are standard Illumina
chemistry, so no exact historical guide is required. The page shows the RA5
Read 1 contact as a candidate. The paper reports 150 bp paired-end reads but
not the Read 2 primer or an index read. Read 2 is listed as acquired with its
priming site unrepresented.

Published discrepancy: the Results describe the CEW369 hairpin as having a
"3′-NTGG overhang". Table S5 orders 5′-…TGGN-3′, and Supplementary Figure S4
draws 3′-NGGT, which is the same order. The model uses Table S5. The conflict
is shown on the page and declared as a `SourceDiscrepancy`.

The circular spike-in branch stays held. Circularization originals refs. 64
and 69 and the Amplicon-EZ finishing are unread, and HEG traversal is
unassembled.
