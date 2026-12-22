# Highly multiplexed single-cell RNA-seq by DNA oligonucleotide tagging of cellular proteins

Defining DOI: https://doi.org/10.1038/s41587-019-0372-z

## Sources, versions and actual model boundary

🟢 Gehring etal., Nature Biotechnology38:35–38(2020), published online23December2019, DOI10.1038/s41587-019-0372-z. Published supporting-information identity/title/DOI checked. Read SupplementaryFigure1a–c and caption in MOESM1 (original renderedPDFp2), sample-tag interpretation captionsFig2–3, and MOESM4 modified oligo inventory. Publisher calls MOESM4 “SupplementaryTable4”; the workbook's own header says “SupplementaryTable2”. These are document labels, not a sequence-version substitution. Mandatory scraper was run; BC21/fullmodification verified in the workbook. MOESM3 is marker-gene results, not the primer table.

The published main PDF request returned a subscription-preview HTML page; full main Methods were not read. CaltechAUTHORS recordm07dw-3jq86 labels its315333.full.pdf “Submitted”. That superseded preprint is excluded rather than used as if it were a final original. No later live-cell ClickTags implementation is substituted.

## What the published supplement actually supports

🟢 SupplementaryFig1a/b labels yeast in a one-pot two-step reaction with NHS-TCO and MTZ-Cy5. SupplementaryFig1c is a DIFFERENT activity assay: MTZ-activated DNA ClickTags react with TCO-Cy5 and products are separated by PAGE. Lanes1–12 are3′amine-modified,13–14 are5′amine-modified. The local graph models only the latter selected IEDDA coupling class. It does not merge fluorescent yeast-labeling and DNA-activity assays into an invented full fixed-cell tagging recipe.

The chemical state retains DNA while coupling a Cy5 payload. No base deletion, RNA conversion, specific buffer/time/yield or copper catalyst is supplied. Unreacted dye/DNA remain in reaction; final PAGE separation is source-reported but its physical product partition is not assembled here. The assayed DNA sequence and sequence-to-lane mapping remain unassigned.

## Independent source oligo inventory

🟢 BC21 is printed as `/5AmMC6/TCGTCGGCAGCGTCAGATGTGTAAGCAGTTACAGBAAAAAAAAAAAAAAAAAAAAAAAAA`. The5′amine-C6 modification is preserved. The constrainedB is retained; it is not silently converted to an unrestricted N or a UMI. Other table entries use3′AmMO; these placements are not interchangeable.

🟡 The8base variable region `AGCAGTTA` is interpreted as the sample-tag window by comparison of the published oligo family and sample-specific tag captions. This field interpretation is inferred in the constructor and marked on the private preview. The BC21 inventory is not asserted to be an actual lane in Fig1c. No full capture/read geometry or sequencer index is inferred from a matching canonical motif.

## Deferred originals and lineage

Full published main Methods, exact conjugation/activation and wash conditions, oligo-to-experiment mapping, fixed-cell capture/RT/library preparation, and complete run/primer geometry remain unresolved. Relevant published documents have not all been read; no missing-information claim is made. The primary abstract establishes fixed-cell protein-directed DNA sample labeling, distinct from MULTI-seq's noncovalent membrane lipid anchor. Exact preparation ancestry requires the unavailable main Methods; no CITE/REAP or membrane recipe is imported.


## Public-page hold adjudication, 2026-10-30

**Required source/producer hold.** The actual graph still reports no sequencing
terminal and `authoritative source item 'unassembled_source' is not accounted
for`. Its producer is a fluorescent DNA activity assay, not the complete
cell-labeling/capture/RNA-to-NGS preparation. No module, source requirement or
coverage assertion changed in this documentation-only adjudication.

Three published originals were inspected within this capped pass: MOESM1
SupplementaryFigure1, actualPDFp2/caption and the Figure2kITEcaption; MOESM4
modified-oligo workbook originalZIP/XML BC21/3′amine-variant entries; and
MOESM2actualPDFp1, identified as the **Reporting Summary**, not bench Methods.
All are in the external source bundle with exact publisher URLs/hashes in
MANIFEST.tsv. The main article body for
[DOI10.1038/s41587-019-0372-z](https://doi.org/10.1038/s41587-019-0372-z)
is unavailable locally: that actual manual entry identifies the published
article, not a guessed failed PDFattachment. The earlier Caltech file labeled
Submitted and downloaded superseded preprint are not active chemistry
evidence.

SupplementaryFigure1a/b uses NHS-TCO-treated yeast with MTZ-Cy5; Figure1c
uses MTZ-DNA with TCO-Cy5. These assays are not merged into a fabricated full
fixed-cell DNA-tagging recipe. Figure1c lanes1–12 are3′amine-derived,13–14
are5′amine-derived; the exact DNA-sequence/lane assignment remains unreviewed.
BC21's `/5AmMC6/` source body and `/3AmMO/` inventory variants are positive
modified-oligo evidence, but BC21 is not silently assigned to an assay lane.
Its variable8-base sample-tag interpretation is derived from the source
family. The constrained `CAGB` window is not a UMI; a ClickTag sample label
is distinct from the downstream10x cellbarcode and UMI. The local IEDDA
model consumes a reactive handle and appends the dye while retaining DNA,
without a nucleotide conversion or invented copper catalyst. It does not
construct an NGS library.

Main-method source identity/applicability, fixed-cell activation/workups,
capture/library producer stages, actual physical arrays and run geometry
remain obligations. An oligo inventory, kITEanalysis or instrument name in
the Reporting Summary cannot replace them or authorize a generic10xrecipe.

Mandatory scraper `/tmp/unlinked-click11-scraper.log` and original checks
preceded this adjudication. Six preflight checks passed; chemistry1unresolved/
0contradictory. Code is unchanged, so tests/builds were not repeated. No source
was fetched; there is no accepted absence or complete molecular/source audit.

## Transcriptome cDNA handoff

The private graph also shows the downstream analytical route for prepared, methanol-fixed human and mouse samples. The source authors' patent publication describes SPRI separation after joint amplification of cDNA and ClickTags. The size-selected long cDNA goes to transcriptome library preparation, while the short ClickTag-containing supernatant is retained for separate recovery. Its species-mixing section explicitly reuses that library preparation. Published Supplementary Figure 19 independently shows fragmented cDNA libraries and ClickTag amplicon libraries from methanol-fixed ClickTag samples. The graph exposes the split and routes only the long cDNA to fragmentation. Exact fragmentation conditions, subsequent library geometry and the applicable Chromium v2 manual revision remain open. [Published Supplementary Figure 19](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41587-019-0372-z/MediaObjects/41587_2019_372_MOESM1_ESM.pdf) · [Source-author patent publication, Example 5](https://patents.google.com/patent/US20190276818A1/en)

## Short ClickTag recovery and candidate primer contact

🟢 Published Supplementary Figure 19 identifies a separate short ClickTag
amplicon library from the methanol-fixed species-mixing experiment. The
source-author patent's preparation retains the first SPRI supernatant,
recovers its short DNA in a second bead cleanup, and amplifies it with
R1-P5 and a staggered reverse primer. The example's species-mixing table
assigns 3′-modified BC41 to the mouse-only sample. The published oligo
workbook independently gives the BC41 order and the full R1-P5 and
P7+A1.2 orders. [Patent application, Table 2 and species-mixing methods](https://patents.google.com/patent/US20190276818A1/en)

🟡 The private workflow now carries the short fraction through recovery and
checks the 11-base 3′ contact of candidate P7+A1.2 on the copied ClickTag
handle. The source does not assign that reverse primer member to BC41.
The Chromium-side site and complete library/read geometry remain
unassembled. The source-author patent describes collecting the
200–250 bp ClickTag library fraction by PippinPrep after PCR, and its
species-mixing section explicitly reuses that library preparation.
The private graph distinguishes the recovered library fraction from
selection rejects. The species-mixing section gives NovaSeq paired
150-base reads, whereas the MiSeq 26 × 98-base run applies to the
proof-of-concept experiment. Exact substrate and primer occupancy stay
unassigned. [Source-author patent application, species-mixing methods](https://patents.google.com/patent/US20190276818A1/en)

The separately named P7+A1.3 order has a
different internal arm in the published workbook and patent Table 2.
Neither order is used by this local contact view. The version-of-record
Methods was still inaccessible through the publisher route. No public reads
were sampled.

## Transcriptome library end preparation

The source-author patent's Example 5 names Chromium Single Cell 3′ v2 and
states that the retained full-length cDNA proceeds according to the
manufacturer's procedure. The original CG00052 Rev D guide separates
enzymatic fragmentation from end repair and A-tailing in the same reaction,
then specifies double-sided SPRI selection. The private long-cDNA branch
now shows that order and inferred opposed 3′ dA tails. Its size selection
is downstream of the earlier cDNA/ClickTag separation. The short tag
fraction continues on its separate amplification route. The precise
study revision, fragment distribution, adapters and library read geometry
remain open. No public sequencing reads were sampled.
[Chromium v2 guide CG00052 Rev D, §§3.1–3.2](https://assets.ctfassets.net/an68im79xiti/UhAMGmlaEMmYMaA4A4Uwa/274a813b81e42cba81345d49380432d7/CG00052_SingleCell3_ReagentKitv2UserGuide_RevD.pdf) ·
[Source-author patent, Example 5](https://patents.google.com/patent/US20190276818A1/en)

## Version of record read — 2026-12-21

The published Nature Biotechnology PDF was obtained by institutional access and read
(main text, Methods, references). 🟢 Methods: ClickTags carry poly(dA) tails that are
captured and copied at reverse transcription in the 10x v2 Single Cell 3′ workflow; after
co-amplification the 0.6× SPRI supernatant is brought to 1.5× SPRI to recover the tags,
which are amplified with R1-P5 and indexed reverse primers (Supplementary Table 4),
KAPA HiFi, 16 cycles, and size-selected by PippinPrep (200–250 bp). The proof-of-concept
tag library was read 26 × 98 on MiSeq v3; the species-mixing pool was NovaSeq 2 × 150.

The Methods say library preparation "was adapted from the REAP-Seq protocol6", but
reference 6 is Kang et al. (demuxlet); REAP-Seq is reference 22, and the overview cites
references 5 and 22. This citation-number conflict is in the central discrepancy register.
REAP-Seq (on disk) and Cell Hashing (open access, not yet fetched) are delegated
procedural sources and remain to be reviewed. The graph rebuild (fixed-cell tagging,
poly(dA) capture, tag PCR and readout) has not been done; the protocol stays disabled.
