# PRIM-seq — published linker component scope

[Genome-wide mapping of RNA-protein associations through sequencing](https://doi.org/10.1038/s41587-025-02780-z), published9September2025, NatureBiotechnology44:1202–1212/July2026. Published identity and source version prevail over supersededpreprintPMC11398515/10.1101/2024.09.04.611288, which was not read or adopted.

Two published originals inspected: primarypublisher indexed preview (identity/abstract/ExtendedData1–2 captions/supplementmap; fullmainMethods unread) and actualpublishedSupplementaryInformationMOESM1 contents andFig9, actualPDFp13/printed12. SourceData/ReportingSummary PDFs were automatically acquired but not opened. Main officialPDF source attempt returnedHTML instead ofPDF; no rejected response was read as chemistry. Mandatorybundle scraper returned10sequences/1readablechemistryfile; apparent hit availability does not establish complete disclosure review.

🟢 The published abstract describes chimeric DNA reporters made through proximity ligation between RNA and protein-linked DNA labels, with SMART-display and REILIS named in the ExtendedData1 overview. Full source-specific protein labeling, actual samples, reaction inventories, stock allocations, pools and NGS finishing remain unread in this pass. No transcriptome-derived protein identity, arbitrary template sequence, reagent doses or whole assay graph is supplied from these names.

🟢 SupplementaryFig9 provides a narrow RNA-linker component: bottom DNA is shown left-to-right **3′→5′**, with an internal biotin mark. Its whole printed ordering is

```
3′-GGTTACCGCGGCCCGGAAAGAAATACAAAAACCGCAGAACCAGT-5′
```

The source explicitly adds activation at its **5′ end** (`/App/` at the right side of this3′→5′printing), then ligates that end to RNA. This is not a3′-adenylated DNA and the activationAMP is not an extra DNA-backbone base or retained wholeRT template. The exact internal covalent biotin attachment is not atom-mapped here. The top DNA is subsequently annealed:

```
5′-/Phos/TGACCAATGGCGCCGGGCCTTTCTTTATGTTTTTGGCGTCTTGG-3′
```

🟡 Both DNA bodies are44nt. Reverse the printed bottom ordering to obtain its5′→3′sequence; do not reverse-complement it as a transcription step. Computed antiparallel pairing gives41bp with3nt5′overhangs. The source RNA-linked template is a partial mixedRNA/DNA molecule; complete native RNA/ligated product occupancy, actual end-processing and upstream protein-DNA junctions are unassembled. The private component model distinguishes free5′App donor from postligation RNA-linked DNA, and does not keep donor activationAMP in that joined product. Exact releasedAMP fate is unassigned in the same reaction mixture, not a physically separated waste fraction.

This is component curation, **not a collected full PRIM-seq preparation**. The published main body/Methods are the actual needed source. GEOGSE270010 is directly linked by the published page; individual deposition applicability and any recipe/sourceversion equivalence remain unreviewed. The saved preprint and unrelated RIP-seq/RNA-PLA controls do not fill these boundaries. No source-absence or complete source/chemical audit is claimed.


## Bounded publication adjudication — 2026-10-30, batch 14

🟢 Whole44nt source bottom written3to5 is reversed into5to3, not reverse-complemented; source App is at its5prime end despite extraction orientation. Whole44nt top has5P; source41bp overlap/three-base5overhangs can be computed locally. RNA recipient/junction context remains inferred and activation AMP is not a DNA backbone base or physically removed without a workup.

🟡 Only a three-step RNA-linker component graph is source-supported locally; no actual complete SMART-display/REILIS producer or final DNA-library preparation is modeled. Defining published full body/Methods is not present among valid cached originals. A linker-RNA annealing product cannot be labeled a sequencing library, and source_orientation/remaining inventory obligations remain uncovered. Published preview metadata and other automatically cached supplements do not establish the uninspected full preparation.

No component module or page-publication wiring changed. The directly inspected Fig9 RNA-linker component does not include SMART-display/REILIS sample preparation or final DNA-library finishing. It remains an unresolved component terminal, not a completed sequencing protocol.

Inspected scopes: Published MOESM1 PDF: Actual original Fig9PDFp13/printed12 and text958–1009: bottom printed3to5, explicit5prime DNAadenylation, source5Ptop/internalbiotin and RNA-linker annealing; Historical published main preview/manifest pointers: Existing source-review published identity/abstract/supplement-map scope and actual manifest row for final PDF returningHTML; no current main-body read or new request.

Remaining obligations: Documentation-only source hold recommended. Preserve private component, not raw notes as a finished NGS page. Defining actual published Methods needed for real preparative inputs/stocks/SMART-display/REILIS/NGS finishing; no source chase in current capped pass. Existing component source_orientation item and literal source inventory remain required; their bookkeeping alone cannot manufacture a whole protocol producer. Do not merge superseded preprintPMC11398515, comparison RIP/RNA-PLA experiments, or unrelated SMART-display/REILIS recipes. Unopened ReportingSummary/SourceData remain pointers only.

The actual broad source item remains uncovered and private source/terminal gates remain false. No obligation is excluded or renamed, no unavailable full preparation is supplied by a component/primer inventory, and no source information is claimed confirmed absent. No new originals or architecture work were introduced.

## Bounded HEK-1 library handoff review — 2026-12-04

The publisher links GEO series GSE270010. Its official family SOFT export associates the series with PubMed 40925998 and identifies GSM8332737 as HEK-1. The deposited preparation says kit-adapted DNA is captured on streptavidin T1 beads after adapter ligation. The selected bead fraction is washed and then receives the universal and index PCR reagents directly. The private handoff follows those fractions through indexing PCR and cleanup. [Defining study sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8332737)

The source-specific Fig. S9 linker component and the late HEK-1 preparation have an unresolved intervening producer. The local sample extraction paragraph names **NovaSeq 6000**, while its instrument record names **HiSeq 4000**. The private model leaves the platform unresolved and leaves primer sites and read placement unresolved. The article’s full Methods and exact NEBNext adapter/primer geometry remain open.

The GSM8332737 extraction record (GSE270010 family SOFT lines 83–84)
specifies a single premix with PCR Master Mix, Universal Primer and E7335S
Primer Mix–Index 1 added directly to the washed bead preparation. The
15-cycle indexing PCR feeds the 0.75× AMPure XP cleanup and elution.
The record specifies 150 cycles on each end in paired-end sequencing.
The graph records both acquired read lengths. The original published
Methods and applicable vendor specification still need review for exact
oligo identity and placement on the captured precursor.

## HEK-1 indexing primer reference

The HEK-1 sample record names NEB E7335S Universal PCR Primer and Index 1.
The Set 1 primer table in NEB manual v8.0 (June 2024), p. 5, prints both
orders and a terminal C–T phosphorothioate bond on each. Its Index 1
primer contains CGTGAT, with ATCACG listed as the expected index read.
The display uses those sequences as a vendor reference. The study kit lot,
actual bead-bound primer contacts and index acquisition remain open.
[NEB E7335 manual](https://www.neb.com/-/media/nebus/files/manuals/manuale7335.pdf?rev=45002200f625434a9217d46599a1cbe2#page=5)
[HEK-1 sample record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8332737)

## HEK-1 platform and read-length discrepancy

The GSE270010 SOFT record for
[GSM8332737](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8332737)
links SRX24945765. Official RunInfo for
[SRR29432925](https://www.ncbi.nlm.nih.gov/sra/SRR29432925)
identifies the exact sample and lists the HiSeq 4000, as does the GEO instrument
field. Run XML reports two 101-base archived reads with zero length standard
deviation. The HEK-1 extraction prose names NovaSeq 6000 and 150 cycles per mate.
The schematic records both observations. It uses archive lengths for the linked
sequencing endpoint and leaves the original acquisition mask and reason for the
disagreement open. No reads were sampled.

## First pass of the recovered published article — 2026-12-20

Sources read: the published Nature Biotechnology article PDF (recovered by interactive browser download, Methods "PRIM-seq", PDF text lines 7405-7559, plus Fig. 2 and Extended Data Fig. 1 captions) and, again, Supplementary Fig. 9. The statements above that the full Methods were unread are superseded by this section. Article reference 48 (SMART-display) is delegated and **not yet read**.

Oligos, verbatim from the Methods (🟢):

```
top    5′-/Phos/TGACCAATGGCGCCGGGCCTTTCTTTATGTTTTTGGCGTCTTGG-3′
bottom 5′-/Phos/TGACCAAGACGCCAAAAACA/iBiodT/AAAGAAAGGCCCGGCGCCATTGG-3′
App    5′-/App/TGACCAAGACGCCAAAAACA/iBiodT/AAAGAAAGGCCCGGCGCCATTGG-3′   (NEB E2610S, Zymo clean-up)
TSO    5′-/dSp/AGT AAA GGA GAC CTC AGC TTC ACT GGA rGrGrG-3′            (End Capture TSO, contains BbvCI CCTCAGC)
```

The bottom strand is identical to the Supplementary Fig. 9 order after reversing its 3′→5′ printing; the biotin is the internal biotin-dT at nucleotide 21 and the 5′ phosphate exists before adenylation. The model now draws the unactivated bottom strand with 5′ phosphate and checks the Methods text in the self-test.

Steps (🟢 unless marked): (1) SMART-display protein library (puromycin-linked mRNA, ref 48) on streptavidin T1 beads, biotin block; first-strand cDNA with SuperScript II and the End Capture TSO; second strand with DNA polymerase I. (2) Input-cell RNA, Mg-fragmented, snap-cooled, end-repaired with Quick CIP, ligated overnight to the App linker bottom strand with T4 RNA ligase 2 truncated KQ (15 % PEG 8000), then annealed to the top strand. (3) Incubation with the bead-bound proteins, formaldehyde crosslink, urea/low-salt washes. (4) BbvCI digestion of the TSO site on the cDNA, then T4 DNA ligase proximity ligation of cDNA1 to the linker sticky end. (5) Proteinase K reverse crosslinking, cDNA2 synthesis by SuperScript II and second strand with DNA polymerase I plus RNase H. (6) NEBNext Ultra II FS fragmentation (also releases from beads), NEBNext Ultra II ligation kit adaptors, streptavidin T1 capture of biotin-linker DNA, 15-cycle PCR with NEBNext E7335S Universal and Index 1 primers on the beads, 0.75× AMPure. Paired-end 150 cycles on a NovaSeq 6000.

🟡 Derived: BbvCI cuts CC^TCAGC / GGAGT^CG and leaves a 5′ TCA overhang on the protein-side end; that is the reverse complement of the 5′ TGA overhang at the cDNA-facing end of the linker top strand. The Quick CIP treatment supports a 3′-OH RNA acceptor for the App donor; the RNA itself stays a placeholder.

Read layout: library = cDNA1 – linker – cDNA2 chimera with NEBNext adaptors; reads are the two mates; sample index from Index 1 primer (vendor reference CGTGAT). Adaptor identity and junctions are vendor-defined and drawn inferred.

Published conflict (declared as a SourceDiscrepancy on the page and in the register): Methods say NovaSeq 6000 with 150 cycles per read; GSM8332737 and SRR29432925 record HiSeq 4000 with two 101-base reads. Unresolved; no reads sampled.

Open questions: the SMART-display oligos (ref 48); drawing the BbvCI-cut cDNA1 end and its ligation to the linker top strand as an `AdapterLigationGeometry` step; the exact NEBNext adaptor form (standard vendor chemistry, may be inferred); a second independent reader for the missing-information gate.
