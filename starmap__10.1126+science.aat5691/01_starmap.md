# STARmap — source notes

**Defining source:** Wang et al., *Science* (2018),
[doi:10.1126/science.aat5691](https://doi.org/10.1126/science.aat5691).

## Evidence used

- 🟢 The defining paper's supplementary methods describe each SNAIL pair as a
  19–25-nt primer probe and 19–25-nt padlock probe binding adjacent RNA regions,
  with 6-nt complementary probe ends and one ligation site.
- 🟢 The primer probe carries the 12-nt template that receives both 6-nt padlock
  ends. It therefore splints the padlock's single closure junction and remains as
  the primer for rolling-circle amplification; it is not incorporated into the circle.
- 🟢 The same methods specify four SNAIL pairs per gene, a 5-base gene code,
  T4 DNA ligase, phi29 rolling-circle amplification with aminoallyl-dUTP,
  polyacrylamide embedding, proteinase-K clearing, and six SEDAL cycles.
- 🟢 In SEDAL an 11-nt partly degenerate reading probe and an 8-nt fluorescent
  decoding probe form a 19-bp ligated duplex only at a correct interrogation base.
- The selected mouse visual-cortex view carries the original *Actb* code CACCG
  through the padlock and into the rolony. Fig. S3H,L specify the full optical register
  G–CACCG–G. The original Tables S1 and S2 were recovered on 2026-12-20 (section below). Later STARmap-family panel revisions remain separate.
- 🟢 A later STARmap-family protocol, doi:10.1038/s41596-025-01248-3, is retained as
  supporting evidence for the named SEDAL reagents, but its oligos are not presented
  as if they were the original 2018 panel.

## Bounded pass 2026-10-17 (round breadth-first-19)

Read the NSF public manuscript bundle (par.nsf.gov 10063217, `10063217.html.txt`):
main text lines 104–150, "STARmap probe design" 1113–1127, thin-section procedure
1128–1180, thick-tissue procedure 1240–1270, Fig. S1 legend 1386–1391 and Fig. S3
legend 1437–1449. The scraper finds no sequences in the defining article or the NSF
bundle; its hits are the 2025 successor panel only.

- 🟢 Thin-section route (lines 1147–1168): probes 100 nM each in 2X SSC/10% formamide
  hybridization buffer, 40 °C overnight, PBSTR and 4X SSC washes; T4 DNA ligase
  (Thermo EL0011) 1:50 RT 2 h; Phi29 (Thermo EP0094) 1:50 with 250 µM dNTP and 20 µM
  aminoallyl-dUTP, 30 °C 2 h; 20 mM acrylic acid NHS ester 2 h; 4% acrylamide/0.2%
  bis with APS/TEMED 1 h; Proteinase K 0.2 mg/ml 37 °C 1 h. The graph now separates
  hybridization (with unbound-probe waste), ligation, RCA, AA-NHS acrylation and
  embedding, and names these reagents.
- 🟢 Thick-tissue route (lines 1245–1264) embeds and digests (overnight) before
  ligation (12 h) and RCA (12–24 h), uses 5′-amino/AA-NHS primer probes and
  BSPEG9 crosslinking, and reads with OR1–OR7 plus four 1-base decoders. Not drawn.
- 🟢 SEDAL (Fig. S3A legend; main text 139–148): reading probe 11 nt, 5′-phosphate and
  3′ inverted dT; 8-nt fluorescent decoding probe with 3′-OH; T4 ligase joins them
  only on a perfect match, leaving a 19-nt product; 60% formamide strips; each cycle
  adds one degenerate base to shift the frame. Main 160/1020-gene runs use R1–R6 and
  sixteen 2-base decoders. Model corrections: reading probe now carries 3′ InvT,
  decoders are described as 2-base (not "one of four"), the rolony is drawn as
  primer-initiated circle complements (it was labelled as circle repeats), the
  input RNA no longer shows probes, and the 5-base gene code carries a
  `feature_barcode` feature.
- 🟢/discrepancy: probe design (line 1118) gives 20–25-nt halves; Fig. S1A gives
  19–25 nt per probe arm. Shown on the page; arms remain symbolic.
- Open: original Tables S1/S2 (bases, gene codes, 2-base decoder assignments); the
  1-nt flanking base of the 17-nt SEDAL unit (Fig. S16 text line 1625) is not drawn;
  which dinucleotide each of the six cycles reads is not modelled.

## Boundary

STARmap produces spatially anchored DNA rolonies read by microscopy and iterative
ligation chemistry. It does not produce an Illumina R1/I1/I2/R2 library.

## Original SEDAL windows in mouse visual cortex

Supplementary Fig. S3H defines a seven-base optical window with a fixed G
before the five-base gene code and a G that checks the reconstructed sequence
after the code. Fig. S3L reports the original mouse visual-cortex Actb code
CACCG. In the 5′→3′ template sense shown in Fig. S3A/H, the resulting internal
rolony register is `GCACCGG`. Each image measures one color class shared by
four dinucleotides. Starting with the known first G, the shared base between
successive cycles determines the decoded pairs `GC`, `CA`, `AC`, `CC`, `CG`,
and `GG`. These pairs follow from the published Actb code and decoding rule.
The final G checks the reconstruction. Fig. S15E defines the underlying 17-base
sequence unit as an 11-base docking region plus five code bases and one flank.
The first invariant G is the overlapping docking-edge base. The last G follows
the code. The underlying padlock carries the reverse complement of the reported
rolony interval because the primer is extended around the closed padlock.

Fig. S3A prints the separate cycle-four worked example on a rolony window
5′-GGTTA-3′, part of the `GGTTATG` example in Fig. S3H. In 5′→3′ order the
matched reader and decoder junction intervals are `ACC` and `TA`; ligation
makes the `TAACC` window. Their roles place the corresponding Actb cycle-four
decoder against `CC`. The diagram models the Actb register using the source
geometry, with explicit unspecified intervals for the remaining bases of the
11-base reader and 8-base decoder. It marks the fluorescent 5′ end and the
reader's 3′ inverted dT of the 19-base optical reporter. These are transient
oligos. Formamide strips each fluorescent reporter before the next image.

The optical readout spans seven internal positions of each drawn repeat.
The original full circular padlock and the transient reader/decoder ends
remain unassigned.
The breadth of individual probe sequences, fluorescent modifications and
ordered target oligos should be checked in the original Tables S1/S2. The
author code's color-decoding routine starts from an input fixed base and
then walks each overlapping pair. The repository has an analysis codebook
loader and no original panel-orders file in the inspected tree.
[Published supplementary methods and figures](https://par.nsf.gov/servlets/purl/10063217#page=31) · [Original analysis release](https://github.com/weallen/STARmap/tree/0b1cddf459a69b73f935aca7f7e0008c349453c0)

The original article links an AAAS supplement landing page. Ordinary access
returns browser-verification HTML. NIHMS JATS and BioStudies list the companion
PDF, and the NSF public PDF includes the supplementary methods and figures
but ends at Fig. S18. The two tables remain requested via the exact AAAS
landing location, with individual workbook URLs unassigned.
[AAAS supplement landing page](https://science.sciencemag.org/content/suppl/2018/06/20/science.aat5691.DC1) · [BioStudies file inventory](https://www.ebi.ac.uk/biostudies/studies/S-EPMC6339868)

## (2026-12-20) recovered source: Science Supplementary Materials and Tables S1–S2

Read from `$CHEM_DATA/sources/starmap__10.1126+science.aat5691/`:
`aat5691_wang_sm_table-s1.xlsx` (sheets "160 genes_Fig.2-4", "1020 genes_Fig.5",
"28 genes_Fig.6", "4 abundant genes_Fig.S3", "Others"; read through the `.txt` twin
and parsed row by row) and `aat5691_wang_sm_table-s2.xlsx` (sheets "SEDAL_Fig.1-5",
"Seq_Fig.6", "Detection oligo_Fig.S15", read in full). `aat5691-wang-sm.pdf` is the
publisher's copy of the supplementary methods already read in the NSF bundle; it was
not re-read in this pass. The scraper collapses each gene's four padlocks into one
family; the parse below covers every row.

- 🟢 Every padlock in the 160-gene (640), 1020-gene (4,078), Fig. S3 (16) and
  "Others" (YFP, Gapdh) rows has the layout
  `/5Phos/ACATTA`–target arm–`AATTATTAC`–5-nt code–`CATACACTAAAGATA`
  (YFP rows: spacer `AATTATTA` then code `ATGAA`), and every primer is target arm–
  `TAATGTTATCTT` (the YFP primers carry `/5Acryd/`). Target arms are 19–25 nt on both
  probes, agreeing with Fig. S1A; the methods text says 20–25 nt (discrepancy shown).
- 🟢 Fig. S3 sheet, *Actb*:
  `Actb_01 /5Phos/ACATTAGCAGCGATATCGTCATCCATAATTATTACCGGTGCATACACTAAAGATA` and
  `Actb_11 AGCCGTTGTCGACGACCAGTAATGTTATCTT` (Actb_02–04, Actb_12–14 also printed).
  The padlock code `CGGTG` is the reverse complement of the Fig. S3L rolony code
  `CACCG` — the existing model agrees.
- 🟡 Computed with the model: the primer tail halves `TAATGT`/`TATCTT` pair with the
  padlock ends `ACATTA`/`AAGATA` (checked by `PrimerTemplatedPadlockTopology`). The
  padlock 5′ end lies next to its target arm, so the padlock RNA site must be 5′ of the
  primer site for the two tails to meet; the linear scene now draws that order.
  Pairing Actb_01 with Actb_11 follows the table numbering (_0n with _1n; the Gapdh
  rows use _0n/_n1) and is not stated. The RNA is drawn as the complement of the arms.
- 🟢 Table S2 "SEDAL_Fig.1-5": `R1 /5Phos/ATACACTAAAG`, `R2 /5Phos/CATACACTAAA`,
  `R3 /5Phos/NCATACACTAA/3InvdT/`, `R4 /5Phos/NNCATACACTA/3InvdT/`,
  `R5 /5Phos/NNNCATACACT/3InvdT/`, `R6 /5Phos/NNNNCATACAC/3InvdT/`; sixteen decoders
  `2base_F1–F16 /5AlexXXXN/NNNNNN<pair>`, Alexa 488 (AA CC GG TT), 546 (AC CA GT TG),
  594 (AG GA CT TC), 647 (AT TA GC CG).
- 🟡 Each reader shifts one base along the padlock docking sequence `CATACACTAAAG`, so
  cycles 1–6 interrogate the padlock pairs GC, TG, GT, GG, CG, CC immediately 5′ of the
  reader — the rolony pairs GC, CA, AC, CC, CG, GG that the model already derived from
  Fig. S3H/L. Cycle 4 uses R4 with decoder 2base_F3 (`/5Alex488N/NNNNNNGG`). The page
  now draws R4's fixed bases and lists reader, decoder and dye per cycle. The bases at
  the degenerate N positions are drawn as the matched pool member (inferred); the four
  distal decoder positions stay as placeholders.
- 🟢/discrepancy: Table S2 prints R1 and R2 without `/3InvdT/`, whereas the Fig. S3A
  legend gives every reading probe a 3′ inverted dT. Shown on the page; the model uses R4.
- 🟢 Not drawn: "Seq_Fig.6" (thick-tissue) OR1–OR7 `/5Phos/…/3InvdT/` and one-base
  decoders `1base_F1–F4 /5AlexXXXN/ACTAGAAN`; 28-gene Fig. 6 padlocks use another
  docking sequence (e.g. `…TAGAATTCTCGTAAGAAGATA`); "Detection oligo_Fig.S15"
  `Detect1 /647N/CATACACTAAAGATAACAT`, `Detect2 /546N/TCGTAGACTAAGATAACAT`.
- Model changes: Actb_01/Actb_11 bases replace the placeholder arms, splint, spacer and
  docking; the rolony now starts with the incorporated primer and its first copy omits
  the 3′-arm complement that the primer already pairs with.
- Open: the 0–2-nt RNA gap and the RNA itself are not printed; pairing of _01/_11 is
  inferred; whether R1/R2 were ordered without the 3′ block; the full supplementary PDF
  (`aat5691-wang-sm.pdf`) was not re-read against the NSF copy.
