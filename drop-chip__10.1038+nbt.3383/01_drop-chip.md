# Drop-ChIP — single-cell ChIP-seq by barcoding nucleosomes in droplets

> **Evidence marking.** 🟢 from the original source · 🟡 derived or inferred · 🔴 open. Relationships marked 🟡 *(computed)* were worked out with `lib/` while
> writing this note; the current protocol model and self-test live in `tools/`.

**Drop-ChIP** — Rotem A, Ram O, Shoresh N, Sperling RA, Goren A, Weitz DA, Bernstein BE.
"Single-cell ChIP-seq reveals cell subpopulations defined by chromatin state."
*Nature Biotechnology* 33, 1165–1172 (2015). doi:[10.1038/nbt.3383](https://doi.org/10.1038/nbt.3383)
(PMID 26458175, PMC4636926). The paper also points to the authors’ Broad Institute
portal. Its molecular biology protocol was read from the 1 January 2020 archive capture.
[Archived original protocol](https://web.archive.org/web/20200101223118id_/https://pubs.broadinstitute.org/drop-chip/molbio.php)

Sources read (fetched by `tools/get_sources.py`, into
`/husky/henriksson/NGS101_papers/sources/drop-chip__10.1038+nbt.3383/`, never committed):

| File | What | Used for |
|---|---|---|
| `nbt.3383_PMC4636926.xml.txt` and `.html.txt` | original PMC article with Online Methods | **all reaction steps**, SC-PCR primers, read layout |
| `nbt.3383_41587_2015_BFnbt3383_MOESM11_ESM.pdf(.txt)` | Supplementary Information (figures, Suppl. Tables 1, 3, Notes) | buffer recipes (Suppl. Table 1), SC-PCR program, visually inspected Supplementary Fig. 2A/B |
| `nbt.3383_41587_2015_BFnbt3383_MOESM12_ESM.xlsx(.txt)` | Supplementary Table 2 | **all 1,152 barcode adaptors** (sheet `IDT_COA_07_26_12_RAM_convert`) |
| `nbt.3383_41587_2015_BFnbt3383_MOESM10_ESM.xlsx`, `MOESM13_ESM.xlsx` | Suppl. Tables 4, 5 (signatures, clustering) | not chemistry |
| `nbt.3383_41587_2015_BFnbt3383_MOESM14_ESM.zip` | Suppl. File 1, three chip-design `.dwg` files | member inventory checked; device designs, not chemistry |
| `MOESM15/16_ESM.avi` | Suppl. Movies 1, 2 | frames checked; droplet devices, not chemistry |
| `upstream_Drop-ChIP.html(.txt)` | Teichmann-lab scg_lib_structs page | orientation only; never primary evidence |

The JATS XML and PMC Cloud NIHMS supplements are now cached; the latter duplicate or
overlap the publisher supplements above. 🟢 **Supplementary Fig. 2A/B was inspected
visually in the original PDF, page 2.** The extracted text contains only its legend;
the bases in the image required separate transcription, recorded below.
🔴 **The exact final Illumina adaptor and library-primer identities remain unresolved:**
Online Methods names diluted Illumina adapters and Illumina primers but no product or
revision that identifies a matching vendor sequence source.

---

## 1. What it is

Single cells are encapsulated in ~50 µm drops together with detergent and **MNase**,
which cuts chromatin into mainly mono-nucleosomes inside each drop. A second emulsion
holds one double-stranded **barcode adaptor** per drop (1,152 different ones). A
three-inlet merger fuses one cell drop, one barcode drop and a squirt of labeling buffer
(end repair + **blunt ligation**), so every nucleosomal DNA end in the drop gets the same
barcode. Labeled chromatin from ~100 cells is pooled with **unlabeled carrier chromatin
from another species** (human K562) and only then immunoprecipitated, so the IP works at
bulk scale. 🟢 (main text, Online Methods)

| | New thing here | Where else it turns up |
|---|---|---|
| 1 | **Barcode before IP**: label chromatin per cell, pool, then do one ChIP with carrier chromatin | later single-cell ChIP / CUT&Tag schemes that index first and pull down in bulk |
| 2 | A **symmetric** adaptor ligated blunt to *both* ends, with the barcode on both sides, so a read pair checks itself | — |
| 3 | **PacI to destroy adaptor concatemers** (two adaptors ligated back to back recreate TTAATTAA) and **BciVI** (Type IIS) to cut the adaptor down to a 1-nt A overhang for TA-style Illumina ligation | — |

Fragmentation is by MNase, not by Tn5 (contrast [Tn5 tagmentation](../ref/concepts/tn5-tagmentation.md),
where fragmentation and adaptor addition are one step). The Discussion lists replacing
MNase, better ligation and barcoded beads as the improvements needed. 🟢

## 2. Oligos

### Barcode adaptors (BA) — 🟢 Supplementary Table 2

1,152 rows, column "forward sequence", each 60 nt. First and last as written:

```
1      TTAAGGGCTTTCGTATCCGGGGGACCTTAATTAAGGTGGGGGGGATACCTTTCGGGTTAA
1152   TTAAACTTATAGGTATCCGGGGGACCTTAATTAAGGTGGGGGGGATACGATATTCATTAA
```

Ordered from IDT (sheet name "IDT_COA…"), suspended in Quick Ligase buffer at 500 µM in
384-well plates. 🟢 Only the forward strand is listed; how the double-stranded adaptor
was made (separate complementary oligo, annealed) is not stated. 🔴

### SC-PCR primers — 🟢 Online Methods ("Barcode and primer design")

```
SC-PCR1   TAAGGTGGGGGGGATAC    Tm 59.6
SC-PCR2   TAAGGTCCCCCGGATAC    Tm 59.6
```

(The paper gives the two sequences without names; SC-PCR1 and SC-PCR2 are labels in
this note. No modifications are given, so unmodified DNA is inferred. 🟡)

### Illumina adaptor and library primers — 🔴 unresolved from checked sources

Illumina’s 2017 methods collection lists HiSeq 2500 as the technology used in Rotem et al. and TruSeq ChIP as an associated kit. The original October 2013 TruSeq ChIP guide, part 15023092 Rev. B, lists only six-base stock indexes for Sets A and B. It reports a seventh called base outside the index. This differs from the eight-base `GGTCCAGA` technical-read interval and label of the selected Drop-ChIP deposit. A 2011 Broad rabbit RNA deposit also records `GGTCCAGA` as a forward barcode. The matching label provides evidence for the selected Drop-ChIP sample. It cannot identify the adapter or primer stock across library preparations. [Illumina DNA Sequencing Methods Collection, p. 66](https://www.illumina.com.cn/content/dam/illumina-marketing/documents/products/research_reviews/dna-sequencing-methods-review-web.pdf#page=66) · [TruSeq ChIP Sample Preparation Guide Rev. B, printed p. 39](https://support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_truseq/truseqchip/truseq-chip-sample-prep-guide-15023092-b.pdf#page=39) · [2011 Broad rabbit sample metadata](https://www.ncbi.nlm.nih.gov/sra/SRX110715)

The Online Methods and archived Broad protocol agree on generic Illumina adapter and
primer names. The checked historical Illumina families remain possible. The selected
product identity, complete outer oligos and primer contacts remain open. The late PCR
uses the displayed inner fragment and its retained ligation junctions.
[Archived original protocol](https://web.archive.org/web/20200101223118id_/https://pubs.broadinstitute.org/drop-chip/molbio.php)

### How the adaptor is built — 🟡 (computed over all 1,152 rows)

Every row matches one pattern:

```
TTAA · <bc 8> · GTATCCGGGGGACCTTAATTAAGGTGGGGGGGATAC · <reverse of bc> · TTAA
```

- The 36-nt core is identical in all 1,152; only the 8-nt barcodes differ, and the
  1,152 left barcodes are all distinct (minimum Hamming distance 2).
- The **right barcode is the left one reversed** (not reverse-complemented) in all
  1,152. So the complementary strand reads, 5'→3', `TTAA · complement(bc) · … ·
  revcomp(bc) · TTAA`. The adaptor is "symmetric" in the sense that either end, on
  either strand, carries the same 8-nt identity — read as reverse(bc) or revcomp(bc)
  depending on which strand is read (see §5).
- **PacI** (`TTAATTAA`) sits in the middle of the core: `…GACC TTAATTAA GGTG…`. A
  second PacI site arises whenever two adaptors ligate end to end (`…TTAA`+`TTAA…`),
  which is how concatemers are destroyed. An adaptor ligated to genomic DNA does not
  make a site unless the genomic end happens to start with TTAA.
- **BciVI** (`GTATCC`, cutting downstream) sits once on each strand: `GTATCC` at
  position 13 of the forward strand and its reverse complement `GGATAC` at position 43.
  Each cuts on the side away from its own barcode, toward the central PacI site
  (`GTATCC` at 13 cuts after position 24 on the top strand). On a labeled fragment,
  where the adaptor half faces the insert, that means the cut removes the outer
  PacI/primer stub and leaves `GGGGGGGATAC · bc · TTAA` (or its counterpart) on each
  end of the insert.
- Supplementary Fig. 2A draws a five-G run on each strand at both
  priming blocks. The Online Methods explain that these two noncomplementary
  regions inhibit secondary structures during priming.
- In the represented orientation, the native PacI-cut top strand carries the
  full SC-PCR2 complement. The inferred first copy creates an exact SC-PCR1
  annealing site. Copying that intermediate gives the fully complementary
  PCR interval. The published figures allow other ligation orientations.

Barcode-set quirks 🟡 (computed):

- **13 barcodes** (rows 35, 76, 84, 104, 192, 245, 386, 470, 519, 614, 760, 847, 1048)
  create an extra PacI site right at the barcode–insert boundary: in 7 the left barcode
  starts with TTAA (`TTAA·TTAA…`), in 6 it starts with AATT, so the reversed right
  barcode ends with TTAA (`…TTAA·TTAA`). PacI digestion (done twice, see §3) would cut off the barcode
  and these labels should be lost. Whether these 13 are under-represented in the data is
  not reported. 🔴
- **6 barcodes** (rows 101, 237, 249, 529, 1017, 1100) contain an extra BciVI site.
- Read forms: across all 1,152, the 2,304 possible read forms (reverse(bc) and
  revcomp(bc)) are all distinct, minimum Hamming distance 2 — enough to detect, not to
  correct, a single error.
- Size: the paper's Fig. 3A legend calls them "64 bp" adaptors; every listed sequence
  is 60 nt. 🟡 disagreement, unexplained.

## 3. Step by step

Volumes and conditions 🟢 from the Online Methods and Supplementary Table 1 unless marked.

**In drops**

1. **Barcode emulsion**: 96-nozzle parallel drop-maker in a pressure chamber; each nozzle
   draws from one well of a 384-well plate, ~35 µm drops, ~10⁹ copies of one adaptor per
   drop. All 1,152 emulsions are pooled and mixed by rolling.
2. **Cell drops**: cells at 5 M/mL in PBS co-flowed 1:1 with 2× digestion buffer
   (Triton X-100, sodium deoxycholate, CaCl₂, sodium butyrate, MNase) into ~50 µm drops,
   loading tuned so ~1 in 6 drops has a cell. 4 °C 10 min (lysis), 37 °C 15 min (MNase).
3. **Fusion and labeling**: three-inlet merger; electrodes (100 V AC, 25 kHz) fuse one
   cell drop, one barcode drop and 2× labeling buffer (PEG 400, Quick Ligase buffer, ATP,
   End-It end-repair enzyme, a fast ligase, dNTPs, EGTA to stop MNase, sodium butyrate).
   End repair and blunt ligation in one mix; room temperature 2 h. Barcode adaptors go on
   both ends of each nucleosomal fragment, but adaptor concatemers also form (adaptor
   excess ~10⁹ vs ~10⁷ fragments). Fused drops are collected into a bed of carrier drops.

**Off chip**

4. **Split and stop**: 20 µL aliquots (~100 labeled cells) into wells, + 50 µL stopping
   buffer (EGTA, EDTA, Triton, deoxycholate) + 25 µL unlabeled K562 chromatin (~1 M cells,
   prepared by MNase in bulk) as carrier. Demulsifier (perfluoro-octanol), spin, take the
   aqueous phase.
5. **ChIP**: antibody (H3K4me3, H3K4me2 or H3.3) overnight 4 °C, protein-A magnetic beads;
   washes low-salt ×2, high-salt ×2, LiCl ×1, TE ×2; beads left in 21.5 µL TE.
6. **PacI #1, on the beads**: 37 °C 2 h, 65 °C 20 min. Cuts concatemers between adaptors
   and in the middle of every adaptor, leaving ~30-bp pieces that are removed by size
   selection. 🟢 What remains on a labeled fragment is half an adaptor at each end:
   `TAAGG · TGGGGGGG · ATAC · bc · TTAA · insert …` 🟡 (computed from the PacI site)
7. **Elute and clean**: 2× elution buffer (NaCl, SDS, EDTA), RNase 37 °C 20 min,
   proteinase K 37 °C 2 h, 65 °C 30 min; 1.5× AMPure XP.
8. **SC-PCR, 14 cycles** with both SC-PCR primers (Hercules Taq, 4 % DMSO, 3 µM each
   primer): 95 °C 3 min; 14 × (95 °C 30 s, 55 °C 10 s, 72 °C 1 min); 72 °C 10 min.
   1.1× AMPure. 🟡 The two exact 17-nt contacts are shown on the copied duplex
   (`TAAGG` from the PacI half-site + core + `ATAC`). 🟡
9. **Dephosphorylate** (Antarctic Phosphatase, 37 °C 30 min) so that nothing but the
   BciVI-cut ends can take an Illumina adaptor ("to reduce unspecific adapter
   ligation"). 1.1× AMPure.
10. **BciVI**, NEB Buffer 4, 37 °C 1 h. Leaves "an A overhang" on every adaptor-labeled
    end (the paper says "at the 5′ end"). 🟢 The cut removes the primer-derived `TAAGGT`
    stub; the insert is now flanked by `GGGGGGGATAC · bc · TTAA` (or `CCCCCGGATAC · …`
    for the other strand) with a single unpaired A that is a 3' overhang, not 5'. 🟡
    (BciVI cuts GTATCC(N)6/5, giving a 1-nt 3' overhang; the paper's "5′ end" wording
    does not fit the enzyme)
11. **Illumina adaptor ligation**: 1.1× AMPure, evaporate to 4 µL, Quick Ligase + 1.5 µL
    adaptor (1:150), room temperature 15 min. Adaptor sequence 🔴.
12. **PacI #2** (same conditions) to cut concatemers formed in step 11; 0.7× AMPure.
13. **Library PCR, 14 cycles**: PfuUltra II, Illumina primers 0.5 µL of 25 µM; 95 °C
    3 min; 14 × (95 °C 30 s, 55 °C 30 s, 72 °C 1 min); 72 °C 10 min. 0.7× AMPure. 🟢
    The paper says a "sample" index is read to tell the ~100-cell pools apart 🟢; that it
    enters at outer-adapter ligation or through a later primer remains open. Primer sequences 🔴.

## 4. Final library — 🟡

The barcode-adaptor sequences in Supplementary Table 2 and the BciVI step support
the inner constant/barcode/TTAA region on both sides of the nucleosomal insert.
Supplementary Fig. 2B illustrates four orientations. The exact sequence outside
those inner regions depends on the unselected Illumina adapter and primer reagents;
the model leaves both outer arms unresolved rather than assigning P5, P7 or a
particular index sequence.

🟢 The original Supplementary Fig. 2A (PDF page 2) prints this illustrative top
strand in orientation 1, grouped by its colour-coded blocks:

```
5′-TTAA TTTCAATG GTATCC GGGGGACC TTAATTAA GGTGGGGG GGATAC GTAACTTT TTAA-3′  printed top
3′-AATT AAAGTTAC CATAGG GGGGGTGG AATTAATT CCAGGGGG CCTATG CATTGAAA AATT-5′  printed bottom
```

Orientation 2 swaps the two 8-nt barcode blocks between strands. Fig. 2B shows the
derived post-BciVI constants `GGGGGGGATAC` on the left and `GTATCCGGGGGA` on the
right, the two 8-nt barcode alternatives in each of four ligation orientations,
and `TTAA` at both insert junctions. It labels the outer regions only **“Illumina
adapter”**, without their bases. The pictured `TTTCAATG`/`GTAACTTT` pair is an
illustrative figure example and was not found among the 1,152 listed forward
oligos; the model continues to use listed row 1 rather than substituting the
figure barcode for a published production oligo. 🟢 for image text, 🟡 for its
relation to the production list.

🟢 Both printed green blocks account for the five-G loops described in the
Methods. At the left block only the first five G residues face five G residues.
At the right block only the last five have that arrangement. The figure's
flanking bases pair. The model uses those positional rules for the representative
Table 2 forward order and depicts the two G-rich regions unpaired in the native
substrate. SC-PCR copies can then replace that local geometry with complementary
DNA. The exact ordered lower strand for every Table 2 member remains open.

## 5. Sequencing

After the final AMPure cleanup, the Methods report measuring DNA content and
then sequencing. The graph shows an inferred analytical aliquot and carries
the retained duplex to the HiSeq 2500. The assay, aliquot volume, acceptance
criteria and pooling or loading quantities remain open for GSM1721793.
[Published Library preparation and Sequencing Methods](https://sites.duke.edu/deep/files/2015/12/5F8AB851-C99B-4726-BB56-B56E242C86C8.pdf#page=10)

The reported sample barcode enters during the Illumina library preparation
after BciVI. The paper does not distinguish an indexed ligation adapter from
index addition by the finishing primers. The two submitted filenames retain
the sample label `10_GGTCCAGA`.
[Published Results, “Chromatin immunoprecipitation and sequencing”](https://projects.iq.harvard.edu/files/weitzlab/files/2015_natbiotech_rotem.pdf#page=3)

🟢 HiSeq 2500, **2 × 60** paired end, ~320 M reads per lane. "The first 11 sequencing
cycles are dark" to avoid low-complexity failure on the constant adaptor bases.
Barcodes are expected at bases 1–8 of read 1 and 12–19 of read 2, followed by the TTAA
half of the PacI site, then genome. The mm9 alignment excludes the first 23 called
bases of each mate. Both submitted mates still have 60 bases. Only pairs whose two
barcodes match are kept, with a rule merging two barcodes that co-label ≥10 % of each
other's reads to account for drops that fused with two barcode drops.
[Archived Broad alignment protocol](https://web.archive.org/web/20200101223110id_/https://pubs.broadinstitute.org/drop-chip/computational_analysis.php)

🟢 Fig. 2B places the blue Read 1 interval at the barcode after the 11-nt outer
constant, while the blue Read 2 interval includes its 11-nt outer constant before
the barcode. This matches the Methods coordinates and the 23-nt Read 2 prefix
(11 constant + 8 barcode + `TTAA`) trimmed during alignment. At the reported Read 1
register, the same trim also removes the first 11 genomic bases. After this trim
each mate contributes at most 37 called bases to alignment. 🟡 The figure does not
label the instrument's dark-cycle instruction or sequencing primer, so allocating
the stated 11 initial dark cycles specifically to Read 1 remains an inference.

## 6. Source discrepancies and boundaries

The main-paper Fig. 3A legend calls the barcode adapters **64 bp** (JATS line 547),
whereas all 1,152 Supplementary Table 2 forward sequences are **60 nt**. The model
uses the actual listed 60-nt strands; an unlisted four-base extension cannot be
inferred. The Methods describes an A overhang at the **5′ end** (JATS line 185),
while the BciVI cut geometry from the printed recognition motif yields a **3′-A**
overhang in the model. The published orientation wording remains unresolved.
The intentional Fig. 2A G-rich loops are described in §4.

## 7. Open questions

- 🔴 Exact Illumina adaptor, library primers and sample-index set.
- 🔴 Complete experimental lower-strand order sheet for all 1,152 entries.
- 🔴 Dark cycles on read 1 only or on both reads (§5).
- 🔴 Whether the 13 barcodes with a built-in PacI site at the insert boundary (and the 6
  with an extra BciVI site) were usable.
- 🔴 Sequencing-primer bases and the exact instrument configuration for the 11 dark
  cycles; Fig. 2 resolves the molecular read boundaries, not those run settings.

## Bounded curation round 2 (2026-10-16)

Inspected: Original PMC4636926 JATS155–190.

Added deproteinization before SC-PCR, Antarctic Phosphatase before BciVI, repeat PacI after Illumina ligation,14-cycle final PCR and2×60 read specification. Removed unverified index-read acquisition. Existing public BciVI polarity discrepancy retained.

Deferred: Full supplementary original oligo tables/figures; precise dark-cycle per-read setup; exact outer adapters; graph currently summarizes RNase, extraction and bead recovery. This capped pass does not establish a complete source review or publication-wide absence.

The published BciVI-A ends now feed an inferred complementary dT donor
model. Both local covalent joins are drawn before the repeat PacI treatment
and the representative retained class feeds PCR. Exact Illumina adapter
arms and primer sites remain unresolved.

## Bounded read check for GSM1721793

The archived Broad molecular biology page directly links Agencourt AMPure XP protocol
000387v001. The mirrored original describes bead binding, wash, magnetic separation and
eluate recovery. The source protocol supplies the specific Drop-ChIP bead ratios.
[Original Agencourt protocol 000387v001](https://www.zoology.ubc.ca/~rieseberg/RiesebergResources/wp-content/uploads/2012/03/AMPureXPProtocol.pdf)

GEO GSM1721793 identifies the mouse H3K4me3 preparation, describes size selection from
200 to 1,000 bp and gives `10_GGTCCAGA` as its sample description. ENA maps the experiment
SRX1073795 to the paired HiSeq 2500 run SRR2078957. Both mates in the first 50,000 spots
were 60 bases. A listed barcode in reverse or reverse-complement orientation followed by
`TTAA` occurred at the stated start in 43,302 Read 1 records and 39,370 Read 2 records.
The archive comparison therefore supports the different called prefixes on the mates.
The exact instrument cycle mask remains open.
[GEO sample GSM1721793](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1721793) ·
[Run SRR2078957](https://www.ebi.ac.uk/ena/browser/view/SRR2078957)

A motif check required the expected starting barcode and `TTAA`, then the opposite
`TTAA` and a listed barcode, the orientation-appropriate 11-base constant plus terminal
A, and an exact candidate Illumina stem immediately afterward. Neither mate had a read
meeting those criteria in the fixed subset. Two Read 1 records contained the stem at
other positions, and 115 Read 2 records contained it at the very start. Those matches
leave the insert-to-adapter junction and entire ordered oligos open.

## Native ChIP and adapter evidence follow-up, 2026-12-19

This representation follows the selected mouse H3K4me3 preparation.
The barcoded chromatin is recovered into the aqueous phase alongside
unlabeled K562 carrier and enriched with H3K4me3 antibody on Protein A
beads. The first PacI digestion acts on the washed, bead-associated
chromatin and leaves two-base 3′ cohesive ends. Elution, RNase and
proteinase treatment, and 1.5× AMPure cleanup precede SC-PCR. The
first-copy model follows a known orientation through one primer
then the other within the published 14-cycle amplification.
[Rotem et al., Online Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4636926/)
· [NEB PacI](https://www.neb.com/products/r0547-paci)

In the same 50,000 matched read pairs from SRR2078957, 35,026 pairs had
a published barcode form followed by `TTAA` at both stated offsets.
29,834 of those pairs decode to a common barcode identity. The two
most frequent exact Read 2 prefixes among double-anchored pairs were
`GGGGGGGATAC` (17,255) and `CCCCCGGATAC` (17,179).
The open readout lists these as observed inner intervals. Reading the lower
strand in the direction of the Read 2 arrow in Supplementary Fig. 2B gives
`CCCCCGGATAC` before the cell barcode. The model preserves that
barcode-derived interval through BciVI, ligation and library PCR. The two
observations leave the occupied sequencing contacts, outer adapter order
and productive barcode-to-adapter join open.
[ENA SRR2078957](https://www.ebi.ac.uk/ena/browser/view/SRR2078957)

Of the 115 pairs with the candidate TruSeq stem at the start of Read 2,
114 paired to a Read 1 starting exactly with the corresponding distal
adapter window after an 11-base offset. All 114 carried `GGTCCAGA` in
the expected adjacent interval and 113 carried a complete exact P7
complement. The opposite mate supports a low-quality P5-side consensus.
One read carried the exact terminal P5 complement, while no pair had
both complete arms at exact sequence. None of the 115 pairs had a
Table 2 barcode and `TTAA` anchor at the called positions on either
mate. This identifies a TruSeq-class technical molecule in the matched
sample. The matching GEO sample label strengthens the index association.
The exact outer sequences on the nucleosomal molecules and their
stock orders remain open.
[GEO GSM1721793](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1721793)

## Published restriction wording and archive custody

The publisher-format reprint keeps the 64-bp description in Fig. 3A,
the 5′ A wording for the BciVI product, and the generic descriptions of
the Illumina adapter and PCR reagents in Library Preparation. Supplementary
Table 2 supplies the 60-position ordered barcode adapters shown here.
The co-inventors’ historical EPO filing independently prints the exact
representative Table 2 forward order and SC-PCR1 in paragraphs [0043]–[0044],
SEQ ID 1 and 2. Its earlier assay example in [0090] and [0093] explicitly
reports a BciVI-generated 3′ A overhang. That matches the cut geometry
modeled for the published motif. Antarctic Phosphatase removes existing
5′ phosphates. BciVI generates fresh 5′ phosphates and exposes opposed
3′ dA ends, which can pair with a compatible 3′ dT donor. The example uses its own universal
primers and immunoprecipitation reagents. The study-specific Illumina
adapter and PCR primer orders remain open.
[Publisher-format Rotem et al. reprint](https://sites.duke.edu/deep/files/2015/12/5F8AB851-C99B-4726-BB56-B56E242C86C8.pdf) ·
[Co-inventor EP3495503A1](https://patentimages.storage.googleapis.com/28/e9/db/d9df68ab1aa321/EP3495503A1.pdf)

The official NCBI experiment package for SRX1073795 lists the original
submitted files `20130306_H3K4me3_10_GGTCCAGA_L001_R1_001.fastq.gz` and
`20130306_H3K4me3_10_GGTCCAGA_L001_R2_001.fastq.gz`. Across 13,797,831
spots, both stored fields are exactly 60 bases. The files listed are
the two mates. An index FASTQ and executed index cycle schedule remain
open even though the publication reports using sample indexing. GEO
records a 200–1,000 bp size-selected library for GSM1721793 without
specifying a separate workup or its order relative to the final AMPure
cleanup. The archived files preserve both called mates and their sample
label. They do not extend the candidate technical-arm matches into
barcode-anchored nucleosomal molecules. The follow-up used archive
metadata and the already recorded paired-read observations.
[Official SRA experiment package](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=1559252&retmode=xml) ·
[GEO sample GSM1721793](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1721793)
· [ENA SRR2078957](https://www.ebi.ac.uk/ena/browser/view/SRR2078957)

## Vendor method associations and reported sample indexing

Two official Illumina Method Explorer pages cite Rotem et al. The
Drop-ChIP entry links TruSeq RNA Library Prep v2, while the
Drop-ChIP/scChIP-Seq entry links TruSeq ChIP. These are associations in
the manufacturer’s method directory. They leave the ordered historical
stocks unassigned.
[Illumina Drop-ChIP](https://emea.illumina.com/science/sequencing-method-explorer/kits-and-arrays/drop-chip.html)
· [Illumina Drop-ChIP/scChIP-Seq](https://emea.illumina.com/science/sequencing-method-explorer/kits-and-arrays/drop-chip-scchip-seq.html)

The paper reports that the sample barcode was read along with the cell
barcodes and genomic DNA. Its purpose appears separately in the readout
from the two deposited mates, with its position and executed cycles
open. The earlier technical read-through checks do not establish the
barcode-to-outer-adapter junction on nucleosomal molecules.
[Published article](https://doi.org/10.1038/nbt.3383)

### Matched sample index and recovery before BciVI

The original NCBI records for neighboring mouse H3K4me3 libraries SRR2078958,
SRR2078959 and SRR2078960 encode the tags `11_GTATAACA`, `12_TTCGCTGA` and
`17_GCACACGA` in both submitted mate filenames. Each stores only two 60-base
reads, consistent with the separate selected run SRR2078957. Together with
the previously observed technical index, the series supports `GGTCCAGA` as
the selected sample barcode. The position on the productive molecule and
the number of index cycles remain open. [Original neighboring NCBI records](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=1559255,1559254,1559253&retmode=xml)

The library preparation recovers the dephosphorylated SC-PCR DNA with
1.1× AMPure before the BciVI reaction. The graph follows the retained
dephosphorylated duplex through that recovery. [Online Methods, Library preparation](https://sites.duke.edu/deep/files/2015/12/5F8AB851-C99B-4726-BB56-B56E242C86C8.pdf)

### Supported bond at each Illumina junction

BciVI supplies a fresh insert 5′ phosphate opposite each exposed
3′ dA. In the inferred dT-adapter contact, the adapter’s 3′ hydroxyl
can join that phosphate. The reciprocal bond would use the adapter
partner’s 5′ phosphate and the insert dA’s 3′ hydroxyl. The original
Drop-ChIP recipe names the ligase and generic Illumina adapters but
leaves the partner-arm chemistry open. The ligation view shows the
supported local bond on one strand per end and leaves the reciprocal
seal unassigned. [NEB Quick Ligation Kit substrate key](https://www.neb.com/en-us/products/m2200-quick-ligation-kit)

The contemporaneous Satija et al. zebrafish RNA library uses a
distinct Nextera XT design with custom PCR primers. Its published
i7 list puts GGTCCAGA, GTATAACA and TTCGCTGA at positions 10–12,
the same number–sequence associations as the endogenous Drop-ChIP
sample labels. GGTCCAGA also appears in the zebrafish i5 list.
This corroborates reuse of the index strings across workflows while
leaving the native Drop-ChIP oligo order, physical index position and
occupied sequencing contacts open. [Satija et al., Online Methods](https://www.nygenome.org/wp-content/uploads/nbt.3192.pdf#page=11)

## Outer caps (ends gate, 2026-12-20)

- 🟡 Superseded the same day by the full inferred adapter below.

## Inferred TruSeq-class adapter and PCR primers (2026-12-20)

- 🟡 Rotem et al. and the archived Broad protocol name only “Illumina adapters” and
  “Illumina primers”; neither prints an order. The matched-run technical pairs above
  (SRR2078957) carry the TruSeq stem and Read 2 arm, `GGTCCAGA` in the adjacent i7
  interval and a complete P7 complement, with Read 1 starting at the distal adapter
  window after the same 11-base offset as the dark cycles. The graph therefore uses a
  standard TruSeq-class Y adapter (Illumina Adapter Sequences, TruSeq Single Indexes
  arms; 2026-12-20 standard-chemistry rule) with the read-backed eight-base `GGTCCAGA`
  label in the i7 position. Its universal 3′ dT pairs with each BciVI 3′ dA and its
  5′-phosphorylated indexed strand seals the reciprocal nick.
- 🟡 Library PCR uses the outer P5 20-mer `AATGATACGGCGACCACCGA` and P7 21-mer
  `CAAGCAGAAGACGGCATACGA` (the printed KAPA library primer-mix sequences) as an
  inference, with exact geometry on the adapter-ligated strand. TruSeq Read 1, Index 1
  and Read 2 primers are drawn on the final library; the index read stays unassigned
  because only two 60-base mates are deposited.
- 🟡 With these arms, TruSeq Read 1 begins at the left 11-nt constant (the 11 dark
  cycles) and TruSeq Read 2 begins with `CCCCCGGATAC`, matching the observed Read 2
  prefix. The exact Broad adapter and primer stock orders remain unprinted; no
  barcode-anchored nucleosomal read spanning into an adapter arm was found in the
  50,000-pair subset.
- SC-PCR cycle count and bead ratio moved out of step labels into CONDITION/SELECTION inputs.
