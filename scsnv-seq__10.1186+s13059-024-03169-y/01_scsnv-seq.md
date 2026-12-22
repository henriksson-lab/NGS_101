# scSNV-seq — source notes

Defining paper: Cooper et al., *Genome Biology* (2024), DOI
[10.1186/s13059-024-03169-y](https://doi.org/10.1186/s13059-024-03169-y).

🟢 The vector carries a 12-nt transcribed PuroR barcode and a 6-nt iBAR in the guide.
The workflow combines targeted single-cell DNA genotyping with 10x 5′ transcriptomes;
guide/iBAR and PuroR libraries use spiked-in RT primers and separate nested enrichments.

## Historical oligo audit (earlier scope, not a fresh batch06 source pass)

🟢 Sources checked: the defining PMC article and JATS, associated bioRxiv manuscript,
all five supplementary files, and especially Supplementary Table S2. That table publishes
the vector-construction oligos, the complete JAK1 Tapestri amplicon panel, both custom 10x
RT spike-ins, and the shared indexed nested primer.

🟢 The guide spike-in is oJR160,
`AAGCAGTGGTATCAACGCAGAGTACCAAGTTGATAACGGACTAGCC`; the PuroR spike-in is
`AAGCAGTGGTATCAACGCAGAGTACggcttgtactcggtcatggt`. Their 5′ SMART handle is
followed by a scaffold- or PuroR-specific binding region.

🟢 `Kosuke_Guide_i5longFwd` and `Puro_i5longFwd` are the same published primer:
`AATGATACGGCGACCACCGAGATCTACACNNNNNNNNNNACACTCTTTCCCTACACGACGCTCTTCCGATCT`,
where the ten `N` bases are the library index.

🟡 The paper does not print the paired commercial 10x 5′ primer/bead construct or the
complete Mission Bio Tapestri sequencing shell. The exact custom oligos and target-panel
primers are shown separately. Historical vendor guides and the authors' linked code
still need a second source check before those commercial endpoints can be called absent.

## 2026-10-17 bounded source check

🟢 Read: published PMC10789043 JATS Methods "gRNA library cloning…" (line 115) and
"Base editing screens" (line 119), and Additional file 3: Table S2 (MOESM3 sheet
`Table_S2`). The chemistry paragraph is line 119: 10x 5′HT kit on Chromium X, a
scaffold-specific RT primer spiked in before loading, a nested PCR from the small SPRI
fraction after cDNA amplification for the guide + iBAR library, the analogous PuroR
spike-in and nested PCR, Tapestri (Mission Bio) single-cell genotyping with a custom
amplicon panel spanning JAK1 exons and promoter plus the gRNA + iBAR and PuroR
barcode amplicons, and sequencing on a NovaSeq 6000. Read lengths are not published.

🟢 Table S2 also publishes the integrated pKLV2 region, which fixes the transcribed
layout: a vector G, a 19-nt guide spacer, the scaffold loop `GTTTAAGAGCTATGCTGGA`, the
6-nt iBAR, and the scaffold continuing to the oJR160 priming site; and, in the PuroR
transcript, the NeoUTR3 5′ UTR, the 12-nt PuroR barcode and the PuroR start. The
gene-specific arms of both spike-in RT primers are now checked to be the reverse
complements of those vector stretches, and Table S2's amplicon rows name the two
barcode amplicons (`sanger_AMP40` iBAR, `sanger_AMP41` PuroR) beside 39 JAK1 amplicons.

🟡 Model corrections: the guide library no longer carries a single 26-nt "guide"
placeholder but the source-ordered spacer/scaffold/iBAR layout; the PuroR library
carries the published UTR, barcode and CDS start; both nested libraries are built with
the amplicon constructor (no dA ligation junction) and a **10-base** i5 index, because
the printed nested forward primer is exactly P5 + 10N + TruSeq Read 1; the genotype
library formerly used an inferred16-base barcode. Batch06 removes that borrowed physical width entirely; MissionBio identity remains distinct from Chromium identity. These were repository modelling assumptions, not source
errors.

🔴 Still not obtained within the cap: the 10x 5′ HT kit user guide (revision not named
in the Methods), the Mission Bio Tapestri library-preparation manual, and the authors'
code at MarioniLab/scSNV-seq. The i7-side nested primer and the complete bead construct
remain undisclosed in the inspected sources; that is a deferral, not a confirmed absence.


## Native graph migration, 2026-10-18 batch06

Fresh source scope: published PMC10789043 Methods, “gRNA library cloning…” and
“Base editing screens” (text113–121), plus Additionalfile3/TableS2 MOESM3,
Table_S2 customRT/nested primers, JAK1/vector target panel and integratedpKLV2
sequence. Two originals; full bundle scraper run and relevant hits verified.
Superseded preprint chemistry is not current authority. No absence conclusion.

🟢 The source samples separately expanded edited cells for Chromium5′HT and
Tapestri. Genotyping is not DNA split from the same Chromium droplet. The graph
now separates those physical populations before their assay-specific workflows.
MissionBio and Chromium cell identifiers are distinct; linkage through iBAR/PuroR
identifies clonal descendants computationally, not molecular identity of one cell.

Native customRT copies are ss and built from the printed primer plus the copied
upstream vector region; the priming site is not copied twice. Independent guide,
PuroR, otherRNA, gDNA and bead populations are separate Scene strands. After
source cDNA amplification the smallSPRI fraction is retained for both analogous
nested enrichments, with mixed aliquots. The graph exposes first enrichment and
printed-forward nested PCR stages; first-round primer identities/cycles and the
complete native reverse assembly remain unassigned. Actual incoming native
mixtures provide PCR geometry rather than final library references.

The printed P5–N10–TruSeqRead1 nested primer is retained, together with source
19N guide/6N iBAR/12N PuroR target features. Previously borrowed16/10 Chromium
and16base MissionBio widths, fixed i7 widths and complete TruSeq shells are
removed. Tapestri internal preparation remains an unread-source boundary. NovaSeq6000 is positive; native run cycles,
cell/UMI widths and index acquisition remain unassigned. Off-target/RNA/DNA
recovery is not inferred from nested-PCR specificity or computational cell calling.

## Independent implementation correction (2026-10-18)

Confirmed separate expanded-cell sampling for Chromium and Tapestri, correct distinct cell identities/computational clone linkage, exact source RT-target computation and actual mixed precursors for native first/nested PCR. Found/fixed premature Chromium bead row in expanded cells and separately sampled Tapestri states: beads now appear only after GEM partitioning and in downstream copied/amplified mixtures. Native manufacturer and reverse-primer/index-run boundaries remain explicit.

## Local indexing-primer footprint

The published Methods (PMC10789043, JATS line 119) place the analogous
nested enrichments after cDNA amplification and small-fraction recovery.
The published Additional file 3, Table S2, rows 13 and 15, lists the same
indexed forward primer for both libraries. Each first-enrichment mixture
now has a conditional view of the forward primer against the complement
of its 3′ arm, with P5 and the ten-base index on the unpaired 5′ tail.
The view derives the local matching sequence from the printed primer.
The site's position on a native first-enrichment strand and the reverse
primer site remain unassigned.
(Superseded 2026-12-20: the separate first-enrichment stage and its
conditional view were removed. The nested PCR now has both contacts; see
"Primer and adapter sequences filled in" below.)

### Endogenous transcriptome library preparation

Cooper et al., Methods, sends the 10x 5′ HT transcriptome library to the manufacturer's workflow after the amplified cDNA size split. 🟢 [10x Genomics CG000513 Rev C, Step 5, 5′ Gene Expression Library Construction](https://cdn.10xgenomics.com/image/upload/v1673041249/support-documents/CG000513_ChromiumNextGEMSingleCell5__HT_v2_CSP_CRISPR_UserGuide_RevC.pdf#page=26) shows enzymatic fragmentation, end repair and A-tailing of amplified mRNA-derived cDNA before size selection, adapter ligation and sample-index PCR. 🟡 The schematic applies this kit-family evidence to the retained long fraction and draws a representative duplex with opposed 3′ dA overhangs. The same guide's Step 5.3 GEX appendix diagram (p. 133) prints the PN-220026 Read 2 adapter duplex with its short-strand 3′ dT and the corresponding ligation product. The schematic carries the selected fragment through that representative contact. The historical guide revision used by the study, sample-specific contacts and primer orders, and acquired read and index cycles remain unassigned.

### Endogenous gene-expression index PCR

The rendered gene-expression diagram in CG000513 Rev C, p. 134, prints
24-base and 21-base terminal arms for the forward and reverse Dual Index TT
Set A primers, respectively. Their 10-base index members come from one
PN-3000431 well. The schematic shows these guide-qualified primer
contributions on the endogenous cDNA product. The exact study well,
ligation-ready adapter order, and occupied precursor contacts remain open.
[10x Genomics CG000513 Rev C, p. 134](https://cdn.10xgenomics.com/image/upload/v1673041249/support-documents/CG000513_ChromiumNextGEMSingleCell5__HT_v2_CSP_CRISPR_UserGuide_RevC.pdf#page=134)

## Primer and adapter sequences filled in (2026-12-20)

🟡 10x kit oligos. The Methods say the 5′ HT kit was used "according to the
manufacturer's instructions". The named guide, 10x CG000513 Rev C, prints the
kit oligos in its Appendix. Pages 130–131 are image-only and were read from
the rendered pages; page 133 is also in the OCR text. The model now draws them,
marked inferred:

- Gel Bead primer `CTACACGACGCTCTTCCGATCT-N16-N10-TTTCTTATArGrGrG`. Cell-barcode
  and UMI widths are now 16 and 10 nt.
- cDNA Primers PN-2000089: forward `CTACACGACGCTCTTCCGATCT` and reverse
  `AAGCAGTGGTATCAACGCAGAG`. The reverse primer is the non-poly(dT) handle, which
  both Table S2 spike-in RT primers carry. The cDNA PCR is now exact.
- Adaptor PN-220026 and the TT Set A i5/i7 primer families
  (`AATGATACGGCGACCACCGAGATCTACAC-N10-ACACTCTTTCCCTACACGACGCTC`,
  `CAAGCAGAAGACGGCATACGAGAT-N10-GTGACTGGAGTTCAGACGTGT`). The transcriptome
  index PCR is now exact on the drawn library.

CG000513 p. 130 also prints the 10x CRISPR Poly-dT RT Primer Mix (PN-2000593)
member `AAGCAGTGGTATCAACGCAGAGTACCAAGTTGATAACGGACTAGCC`. This is identical to
the study's oJR160 spike-in.

🟡 Nested PCR reverse primers. Table S2 does not print them. A bounded read
check used the first 20,000 read pairs of ENA ERP133355 runs ERR11449257
(Guide_Dox_1) and ERR11449264 (Puro_P05_A_CF), sampled from the ENA FASTQ
files. The reads are kept under
`$CHEM_DATA/reads/scsnv-seq__10.1186+s13059-024-03169-y/`.

- Read layout: Read 1 is 28 nt and Read 2 is 90 nt.
- Guide library: Read 2 begins `CGGACTAGCCTTATTTAAACTTGCTATGC` in 6,208 of
  about 6,950 signal-bearing reads. The other ~13,000 are poly-G no-signal
  reads. 248 reads diverge immediately after these 29 nt, which bounds the
  primer's 3′ end. 5,931 reads continue through the iBAR, the spacer and the
  10x TSO complement `CCCATATAAGAAA`. This confirms the TSO junction at the
  guide's transcription-start G.
- PuroR library: Read 2 begins `GGTCATGGTAAGCTTCAGCTG` in 19,385 of 20,000
  reads. 69 reads diverge after 21 nt.

Both contacts start 11 nt inside the respective spike-in RT primer site, as
expected for a primer nested inside the cDNA-amplification product. The same
lane carried the 10x GEX libraries, which require the TruSeq Read 2 primer. The
model therefore draws each reverse primer as an unprinted P7/i7 tail, then
TruSeq Read 2, then the read-derived gene-specific part, all inferred.

The model's earlier "first enrichment PCR" stage had no printed primers. It was
removed, because the Methods describe a single nested PCR from the small SPRI
fraction after cDNA amplification.

Still open:
- the reverse primers' 5′ tails (P7 and whether an i7 index is present);
- the TT Set A wells used;
- the index-read cycles;
- the Tapestri native assembly.
