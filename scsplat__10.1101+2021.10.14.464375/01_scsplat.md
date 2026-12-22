# scSPLAT — research notes

Defining source (published version, used as authority): Raine *et al.*, "scSPLAT, a scalable
plate-based protocol for single cell WGBS library preparation", *Scientific Reports* (2022),
[10.1038/s41598-022-09798-2](https://doi.org/10.1038/s41598-022-09798-2) (PMC8986790), Methods
"scWGBS library preparation and sequencing" and Supplementary Table S1 (MOESM1). The directory is
named for the superseded bioRxiv preprint
[10.1101/2021.10.14.464375](https://doi.org/10.1101/2021.10.14.464375); it is not used for active claims.

## Sources read

- Published JATS (PMC Cloud `PMC8986790.1.xml`, text twin lines 59, 63, 131–135): Results first
  section, Fig. 1 legend, Methods library preparation, adapter preparation and demultiplexing.
- Published Supplementary Table S1 (MOESM1 text twin lines 1–150): SSO_H_1–32, ss1a, ss1b.
- Original SPLAT 2017, Methods “Adapter annealing” and “Library construction”.
  The paper reports the same ss1 sequence pair with a different library construction route.
- NEB E7780 manual revision 3 (June 2024), pp. 11–12, primer-family arm compatibility.
- Deferred originals include the snmC-seq2 low-volume conversion instructions and
  the historical Zymo EZ Methylation Direct and study-specific NEBNext versions.

## Oligos (verbatim, published Table S1 / Methods)

- 🟢 `SSO_H_1`: `5AmMC6/TTCCCTACACGACGCTCTTCCGATCTTAGCTTHHHHHHHH`. SSO_H_2–32 differ only in the
  six-base barcode (positions 27–32), e.g. SSO_H_2 `…ACTTGA…`, SSO_H_3 `…GCCAAT…`.
- 🟢 `ss1a`: `5'AmMC6/GACGTGTGCTCTTCCGATCTNNNNNN/3'AmMo`.
- 🟢 `ss1b`: `5'Phos/AGATCGGAAGAGCACACGTC/3'AmMo`.
- 🟢 PCR: "NEBNext dual index primers" (sequences not printed) with KAPA HiFi 2× mastermix.

## How they interlock (computed by the model)

- 🟡 The 26-nt SSO_H tail is the 3′ end of TruSeq Read 1, and ss1b is the 5′ start of the
  TruSeq Read 2 / Index 1 arm; both are asserted when `tools/chem.py` is imported.
- 🟡 ss1a's 20-nt arm pairs with ss1b over its full length (checked by `Scene`), leaving the
  3′ N6 as the splint that captures the single-stranded 3′ end beside the ss1b 5′ phosphate.
- The compatible NEB E7780 family gives a concrete example for both full primer orders (standard vendor chemistry, inferred; 2026-12-20 rule, no exact kit revision needed). The paper names only "NEBNext dual index primers": it prints no catalogue number, no index members and no index-read cycles, so the eight-base indexes stay family placeholders.

## Step by step (Methods, JATS line 131)

1. FACS into 2 µl Zymo M-digestion buffer with proteinase K; 15 µl EZ Methylation Direct reagent.
2. Reduced-volume 384 spin-plate binding, M-wash, M-desulphonation (15 min RT) and two washes;
   elution in 7 µl buffer containing 500 nM SSO_H_X.
3. 95 °C 2 min, ice; Klenow exo− (2.5 U, 2× Blue buffer, 1 mM dNTP) 4 °C 5 min, 25 °C 5 min,
   37 °C 60 min.
4. Exonuclease I (0.5 µl), 37 °C 30 min, digests excess oligos.
5. Pool up to 32 wells; 1.2× AMPure XP; elute 10 µl Tris pH 8.5.
6. 95 °C 2 min with 50 ng ET-SSB, ice — separates the second strand from the original strand.
7. SPLAT: adapter 5 µM, T4 ligase buffer, PEG4000, 15 U T4 DNA ligase HC, 10 U T4 PNK, 15 µl,
   20 °C 1 h; 1:1 SPRI.
8. 2.5 µl NEBNext dual index primers + 12.5 µl KAPA HiFi, 12–16 cycles; two 0.8× SPRI.
9. PE150 on HiSeqX (liver batch 1) or NovaSeq 6000.

The released original converted strand lacks the SSO_H tail; the model leaves its fate in the
bulk ligation unresolved rather than claiming physical removal.

## Final library and reads

Native outer-primer boundary–SSO tail–cell barcode (6)–H8 random-primer copy–copied insert–ss1b–opposite native boundary. 🟢 Read 1 begins with the six-base cell barcode (demultiplexed with je). 🟢 Analysis
clips 15 bases from the 5′ and 10 from the 3′ end of reads (computational, not a separation).
🟡 Index-read cycles are not stated; native acquisition remains unassigned, separately from physical pool indexing.

## Published discrepancy

🟡 The Methods say the SPLAT adapter was prepared "from oligo ss1a and ss2b (Supplementary
Table S1)", but the same paragraph and Table S1 print only `ss1b`. The model uses the printed
ss1b sequence (it pairs with ss1a); the 2017 SPLAT Methods report the same ss1 sequence pair. The 2022 ss2b label remains unexplained. The discrepancy is shown on the schematic page.

## Protocol boundary

The page retains the cell-first barcode/pool/splint order that distinguishes scSPLAT from PBAT and snmC-seq2.


## Native graph migration (2026-10-18, batch06)

Two originals were reread: defining published JATS Methods131–135 and published
MOESM1 TableS1 opening rows11–65 and closing rows120–149; middle family rows were not separately reread. The mandatory scraper returned five representative
hits, including the32-member SSO family and blocked ss1a/ss1b. Preprint material
was excluded; no absence follows from extraction counts.

The graph and endpoint declarations are protocol-owned. Actual SPLAT-ligated ssDNA
enters index PCR, retaining the source5′AmMC6 and ss1b3′AmMo chemistry in intermediate
states. The ss1a3′random splint also retains its source3′AmMo block; a splint is not
a ligating hydroxyl. Physical bisulfite U originals remain distinct from Klenow
copies. Exonuclease hydrolysis is not physical discard; original converted-strand
ligation/recovery and off-target amplification remain unresolved. Native NEBNext
outer ends, selected members/index widths, complete PCR geometry and sequencing
primer sites are explicit roles. Source PE150 and six-base inline Read1 barcode
remain positive facts; computational clipping is not a physical selection.

Deferred originals include the linked low-volume conversion protocol and
historical Zymo and study-specific NEBNext documents. Historical missing-information status unchanged.

The two source post-PCR0.8×SPRI recoveries are separate successive graph steps. Native blocked ss-template/off-target classes are unresolved PCR outputs; copying does not erase them or prove their later removal.

The [NEB E7780 manual](https://www.neb.com/en-us/-/media/nebus/files/manuals/manuale7780.pdf) provides a conditional vendor-family comparison.
The compatible i7 arm has a 20-base footprint on the ligated ss1b arm.
The representative extension within the source PCR pairs a new DNA strand
to the blocked original. Its copied SSO_H tail supports the 26-base i5
footprint. The model computes both local sites, while keeping the study's
exact kit revision, primer members, index widths and complete outer arms open.
The 2017 SPLAT PCR primers belong to a different two-ligation embodiment.


## Indexed library and read entry

The published Methods specify NEBNext dual-index primers after splinted
ligation and bead recovery of the cell-barcoded copy.
[NEB E7780 v3.0_6/24](https://www.neb.com/en-us/-/media/nebus/files/manuals/manuale7780.pdf#page=11)
prints compatible P5/i5/Read 1 and P7/i7/Read 2 orders with eight-base
index windows. The example uses those orders as a family reference.
The 2022 study’s exact NEBNext kit, sample indexes and acquired index
cycles remain open.

The i7 primer’s terminal 20 bases contact the ligated ss1b segment.
Reciprocal copying then allows the i5 primer’s terminal 26 bases to
contact the copied SSO_H tail. The model derives the displayed strand
from these two extensions, preserving the six-base barcode and
random-primer tract. The two SPRI recoveries and the final library pool
carry the full example duplex forward. Read 1 enters at the cell
barcode and Read 2 enters from the opposite copied-DNA end. The
selected NovaSeq K562 batch 1 lane also carries independently produced
snmC-seq2 libraries.

## 2026-12-20 unresolved-primer pass

Re-read Methods (PMC8986790 JATS line 131). The PCR primers were already modelled as the E7780 NEBNext family (inferred, standard vendor chemistry) with exact contacts on the ss1b arm and the copied SSO_H tail; the page text now states precisely what the paper omits (catalogue number, index members, index-read cycles). PCR cycle number and final elution buffer moved from visible input/step names into CONDITION inputs.
