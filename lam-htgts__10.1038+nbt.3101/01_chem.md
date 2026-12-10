# LAM-HTGTS: linear amplification and bridge capture

Frock et al. (2015 issue; online2014), **Genome-wide detection of DNA double-stranded breaks induced by engineered nucleases**. DOI[10.1038/nbt.3101](https://doi.org/10.1038/nbt.3101).

This private partial graph explicitly separates two source revisions/scopes: associated author-manuscript PMC4320661 supplies selected LAM operational Methods107, while publishedMOESM10 Table8 independently supplies modified bridge oligo inventory. Full published-main equivalence is unresolved. The older end-repair/A-tail emulsionHTGTS recipe in the adjacent paragraph is not merged into the LAM branch; the source says LAM/bridge bypasses those operations. The later2016 detailed LAM protocol is one follow-up, not a new entry and not an automatically inherited recipe.

## Inspected original sections and oligos

🟢 Associated manuscript selected LAM paragraph107 and adjacent older-route paragraph105 only for boundary comparison. 🟢 Published SI Table8 bridge rows, originalPDFp30 rendered `/tmp/lam19-bridge.png`, plus primer-name context. Mandatory scraper418 candidates; selected whole modified strings were verified against the original and have direct transcription checks.

- ssA-upper-TN: `GCGACTATAGGGCACGCGTGGTNNNNN-/3AmMO/`
- ssA-lower: `/5Phos/CCACGCGTGCCCTATAGTCGC-/3AmMO/`
- ssA-lower-A: `/5Phos/ACCACGCGTGCCCTATAGTCGC/3AmMO/`

The source common core is21nt; upper carriesTNNNNN after it and a3′amino blocker. Both lower alternatives retain5′phosphate and3′amino blocks. Published Table8 assigns lower to A-tailed DNA and lower-A to G/C/T-tailed or blunt DNA. These are end-conditioned inventory alternatives, not both strands ligated onto every substrate. Actual substrate-end distribution, adapter allocation and complete junctions remain explicitly unassembled. The partially random splint is not a molecular barcode/UMI.

## Source operational graph

1. Entry is isolated sonicated genomic DNA containing cellular bait/prey rearrangement junctions. Those junctions already arose in cells; the graph does not claim a new in-vitro chromosomal joining reaction. Genomic geometry and LAM-specific size allocation are unassembled.
2. A single5′biotin primer and Taq perform50linear-amplification cycles. Additional Taq is added for another50cycles. These are newly copied biotin-bearing DNA strands, distinct from original genomic DNA and unused primer; no one-cycle PEM-seq extension recipe is substituted.
3. Source MyOneC1 streptavidin binding precedes overnight on-bead bridge-adapter ligation. Exact wash/denaturation/strand recovery details remain unreviewed, so the retained population is coarse rather than assumed pure ssDNA. End-conditioned adapter allocation has an explicit unknown boundary and unassigned stock remainder.
4. Source selected ligation conditions are15%PEG8000/1mMhexamminecobaltchloride,25°C60min,22°C120min,16°C8–12h. Beads and other reaction components remain until a real source separation; no invented elution is inserted.
5. Nested-locus15cyclePCR adds sourceI5/I7-related sequence tails. EcoNI blocking digestion follows; only recognition-site-containing molecular classes are selected as cut, site-free classes remain intact and digestion fragments are **not physically discarded**. The source's intended suppression of germline amplification is not a perfect-removal claim.
6. P5/P7 step-outPCR10–15cycles reconstructs the MiSeq sequence tags. New daughter DNA does not inherit the manufacturing biotin/amino-blocker chemistry. Production cleanup/QC/loading remain an explicit unassembled handoff after the last known PCR.

The LAM Methods describe reconstructing MiSeq tags. The adjacent emulsion-PCR paragraph explicitly calls out paired-end sequencing. The selected LAM library’s run assignment, read lengths and full primer landings remain open. Mapping and duplicate filtering are computational steps.

## Pending sources and ancestry

Defining published full Methods/version applicability, directly cited LAM-PCR and bridge-ligation predecessors, complete bait/template geometry and actual adapter allocation remain pending. Main Methods explicitly attributes these two molecular components, supporting component-level ancestry once exact parent identity/version is verified; it does not establish complete recipe identity with any existing PEM-seq, GUIDE-seq or nrLAM entry. No accepted absence or public completion claim follows this capped pass.


## Bounded publication adjudication — 2026-10-30, batch 14

🟢 Existing rearrangement junctions are genomic templates; sonication does not create a new cellular translocation. Actual100cycle single-primer LAM is linear amplification, not exponentialPCR or a one-cycle PEM extension. Both bridge lower variants are real stock inventory with distinct intended DNA-end classes; they are not jointly assigned to one DNA molecule. Source15percentPEG/1mMhexamminecobalt and staged25C60min/22C120min/16C8–12h ligation are real physical reaction supplies/conditions. EcoNI cuts only site-containing classes and does not physically discard them.

🟡 Original required unassembled remains uncovered: Unassembled source inputs, molecular geometry and directly linked targets. Its source LIMIT explicitly retains associated-manuscript version scope, end-conditioned bridge allocation and predecessor/kit instructions. The11step graph also has8generic construct-changing steps and a non-library loading output; endpoint typing or generic-to-opaque relabeling cannot fulfill those source/producer obligations. Associated Methods107 supports LAM order but does not supply a locally reviewed complete finishing/QC/cleanup/loading recipe.

The whole Table8p30 P5 and P7 PCRIII primer bodies are now declared as source oligo constructs: P5 AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCT; P7 CAAGCAGAAGACGGCATACGAGATCGGTCTCGGCATTCCTGCTGAACC. Canonical P5/P7 prefixes are imported only because these exact prefixes occur in the inspected local table, not to inherit library chemistry. These constant primer bodies contain no newly assigned sample index and do not establish occupied primer landing, a complete finished library, full final-publication equivalence or predecessor source coverage.

Inspected scopes: Associated accepted manuscript PMC4320661 XML/PDF: Methods105 older emulsion route for boundary only; full LAM-specific107: single biotin primer50+50Taqcycles, bead/on-bead overnight bridge,15cycle nestedPCR/EcoNI/final10–15cycle stepoutPCR; Published MOESM10 PDF: Actual original Table8PDFp30 whole three bridge orders/5P/3AmMO and P5/P7/AP2I7/nestedmultiplex row roles.

Remaining obligations: Documentation-only source/model hold recommended under current cap; retain exact original required item. A later molecular pass must expose Taq/nucleotide/primer inputs and bridge ligase/supplies, with actual end-conditioned stock allocation, typed linear extension/ligation/PCR and correct physical workups. PEG/hexamminecobalt cannot disappear into a generic operation label. Source Table8 provides actual whole P5/P7/PCR-tail orders and selected bait primer families. Those known constant bodies should not remain only K.OLIGO placeholders when revisited; study-specific bait/member/index assignment remains separate. FinalPCR reaction mixture cannot become a completed sequencing library by label alone. Actual post-PCR cleanup/QC/selected loading stock/remainders and full source scope need source-backed treatment. Older Methods105700bp–1.5kb sonication/end-repair/A-tail/emulsion recipe is a separate protocol; do not import it into LAM107, which explicitly bypasses end-repair/A-tail. Associated107 references Table6 for final sequence-tag PCR while published Table8 shows actual P5/P7PCRIII; record actual inspected pointers without silently declaring all source tables or final main equivalent. Cited LAM28/bridge44 originals and historical kits remain genuine unreviewed targets.

The actual broad source item remains uncovered and private source/terminal gates remain false. No obligation is excluded or renamed, no unavailable full preparation is supplied by a component/primer inventory, and no source information is claimed confirmed absent. No new originals or architecture work were introduced.

### Same-tube linear copying and the blocking digest

The LAM-specific paragraph in the associated manuscript Methods uses
one biotinylated primer and Taq for the first extension block. Fresh
Taq is added to that same mixture for the second block. Both are now
typed as primer extension. The second block consumes the first
reaction mixture and does not receive a newly added primer. The
specific genomic contact remains open. The later EcoNI stage now
uses the enzyme as a distinct catalyst and retains the intact and
cut classes together as the input to final tagging PCR.
[Associated manuscript Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4320661/)

## Alignment readout and method boundary

The associated author manuscript’s Sequence Analysis and Hotspot
Identification section describes demultiplexing, adapter trimming, and
alignments spanning the known and partner human genomic intervals.
Those alignments locate and orient the observed junction. MiSeq is the
reported instrument. The preceding emulsion-PCR subsection describes
paired-end sequencing for that method. The selected linear-amplification
library’s exact mate and index acquisition remain open, as does a
matched original accession. [Associated author manuscript, Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4320661/)
