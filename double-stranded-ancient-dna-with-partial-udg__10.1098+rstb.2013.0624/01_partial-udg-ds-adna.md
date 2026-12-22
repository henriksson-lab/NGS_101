# Double-stranded ancient DNA with partial UDG

## 1. What it is

This double-stranded ancient-DNA workflow removes most internal deamination damage while deliberately retaining terminal damage, then installs short molecular barcodes before target capture or sequencing.

## 2. Authoritative source

🟢 Rohland et al., *Partial uracil–DNA–glycosylase treatment for screening of ancient DNA*, Philosophical Transactions B (2015), DOI `10.1098/rstb.2013.0624`.

## 3. Construct-changing operations

🟢 Limited UDG and Endonuclease VIII treatment cleaves internal uracil sites while terminal uracils survive. End repair and ligation attach a unique pair of short barcoded adapters; later PCR completes the platform arms.

## 4. Adapter and read layout

🟢 USER acts for 3 hours before T4 polymerase and T4 polynucleotide kinase are added. This ordering removes internal uracils while inefficient removal at the termini preserves a reduced damage signal.

🟢 Two partially double-stranded adapters carry independent 7-nt molecular barcodes. Table 2 prints `ATCGATT` / `GACTTAT` as one representative P5/P7 pair; the barcodes are the first seven bases of Read 1 and Read 2 and are trimmed before alignment.

🟡 The representative drawing interprets the Table 2 sequences in read
orientation, in the order described in Results §3(a). The top strand
therefore carries the reverse complement of the Read 2 barcode, and the
construction checks the sequence read at each end. Supplementary Table
S1 remains inaccessible for checking the ordered adapter strands.

🟢 PreHyb PCR leaves short adapter arms for capture; a later indexing PCR completes i5 and i7 arms for sequencing.

🔴 The authors place the exact adapter, PreHyb and index-primer oligos in Supplementary
Table S1. The PMC article, PMC Cloud bundle and Europe PMC record do not contain that
supplement, and the Royal Society supplementary-file endpoint currently returns an anti-bot
page rather than the PDF. Later papers reproduce parts of this chemistry, but those secondary
transcriptions are not promoted to exact constants here. The unresolved bases therefore mean
"original source file presently unavailable", not "the paper omitted the sequences".

## Bounded primary-source check (2026-10-16)

Inspected: Original PMC4275898 article HTML text1147–1184,1219.

Retyped paired inline barcodes as extract/sample identifiers rather than UMIs. Removed false covalent rejoining across an excised internal uracil; cleavage products unresolved. Added UGI inhibition before end repair, named Bst fill-in polymerase and 30-cycle Pfu Turbo Cx PreHyb PCR. Replaced unverified supplement-absence assertions with deferred scope.

Deferred: Original electronic supplementary working protocol/TableS1 and cited predecessor methods; exact adapter-facing ends/index choices and terminal-damage probabilities. This is a capped check, not a full source audit or confirmation of missing information.

## Short-adapter intermediates

Rohland et al. Methods §2 (PMC4275898 text lines 1174–1181) describes
partially duplex barcode adapters ligated to blunted DNA, followed by Bst
fill-in and a PCR that leaves the adapters short. The representative
intermediates retain both barcode landmarks and keep the short adapter
windows symbolic. Both PCR steps use the corresponding short-adapter
input. Exact oligo sequences and primer landings remain open.

## Standard adapter arms and indexing primers (2026-12-20)

🔴 Electronic supplementary table S1 (`rstb20130624supp1.pdf`) prints the
barcoded adapters, PreHyb-F/R and index primers. It is not in PMC (the PMC
Cloud bucket has no PMC4275898 entry), the publisher download remains a
manual row in the source manifest, and the Reich-lab PDF copy of the article
contains the main text only (checked 2026-12-20). 🟡 Under the 2026-12-20
standard-chemistry rule the adapters are now drawn with inferred
TruSeq-compatible arms: the Methods describe long oligos "with truncated
Illumina-specific universal adapter sites" hybridized to a short oligo, both
ending in the 7-mer barcode, prepared as in Meyer & Kircher (ref. 29). The
P5-side arm is the TruSeq Read 1 adapter site and the P7-side arm the TruSeq
Read 2 adapter site; the short oligo pairs with the barcode and the last ten
arm bases (blunt ligating end). Indexing PCR uses inferred TruSeq-compatible
primers (P5/P7, 7-nt index, then the first 20/21 arm bases), giving an exact
inferred PCR geometry. PreHyb-F and PreHyb-R stay named but undrawn: their
only printed source is table S1, recorded in `PCR_PRIMER_EXCEPTIONS`.
