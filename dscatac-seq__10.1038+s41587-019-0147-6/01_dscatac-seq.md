# dscATAC-seq / dsciATAC-seq — droplet scATAC-seq with super-loaded beads, optionally on barcoded Tn5

> **Evidence marking.** 🟢 verbatim from the source · 🟡 derived or inferred · 🔴 not
> published. Relationships marked 🟡 *(computed)* were worked out with `lib/`; the
> schematic's construct identities are encoded in its protocol module and checked by its
> self-test. Claims that rest only on the upstream scg_lib_structs page
> (or its Bio-Rad spreadsheet) are 🟡 *(upstream)*: a secondary source, not the paper.

**dscATAC-seq / dsciATAC-seq** — Lareau CA\*, Duarte FM\*, Chew JG\*, Kartha VK, Burkett ZD,
Kohlway AS, Pokholok D, Aryee MJ, Steemers FJ, Lebofsky R, Buenrostro JD. "Droplet-based
combinatorial indexing for massive-scale single-cell chromatin accessibility."
*Nature Biotechnology* 37, 916–924 (2019). doi:[10.1038/s41587-019-0147-6](https://doi.org/10.1038/s41587-019-0147-6)
· PMID 31235917 · PMC10299900 (author manuscript). Data: GEO GSE123581.
Commercialised as the Bio-Rad **SureCell ATAC-Seq Library Prep Kit** (17004620; later
renamed ddSEQ Single-Cell ATAC) on the **ddSEQ Single-Cell Isolator**.

Other paper listed for this protocol in `catalogue/scg_lib_structs.tsv`: Plessy et al.,
"Linking promoters to functional transcripts in small samples with nanoCAGE and CAGEscan",
*Nat Methods* 2010, doi:10.1038/nmeth.1470 — cited by upstream only for the term
*semi-suppressive PCR*; not chemistry of this method, not read.

Sources read (fetched by `tools/get_sources.py` into this protocol's slug bundle
`/husky/henriksson/NGS101_papers/sources/dscatac-seq__10.1038+s41587-019-0147-6/`, never committed;
the dsciATAC-seq page reads the same originals, by md5, from `dsciatac-seq__10.1038+s41587-019-0147-6/`.
An older combined directory `dscatac-seq-dsciatac-seq__…` holds duplicate copies and is not cited):

| File | What | Used for |
|---|---|---|
| `s41587-019-0147-6_PMC10299900.xml.txt` | full text (PMC author manuscript, JATS XML from PMC Cloud) | **all methods**: tagmentation, droplet PCR programme, Tn5 assembly, sequencing |
| `s41587-019-0147-6_41587_2019_147_MOESM1_ESM.pdf.txt` | Supplementary Information (figures, Supplementary Note) | bead oligo cleaved off and primes at the fragment's 5' end; BAP logic |
| `s41587-019-0147-6_41587_2019_147_MOESM8_ESM.xlsx.txt` | **Supplementary Table 6** (the paper calls it Table 6) | **every published oligo**: bead structure, 96 Tn5 oligos, ME complement, N7 primers, spike-in oligo |
| `s41587-019-0147-6_41587_2019_147_MOESM7_ESM.xlsx.txt` | Supplementary Table 5 | donor / catalogue numbers only |
| `..._MOESM3..6_ESM.xlsx.txt`, `..._MOESM2_ESM.pdf.txt` | Tables 1–4 (marker genes, peaks), Reporting Summary | not chemistry |
| `upstream_dscATAC.html.txt` | scg_lib_structs schematic | orientation only |
| `scg_dscATAC_dsciATAC_bead_structures_Bio-Rad_Update.xlsx.txt` | workbook linked from the upstream schematic | the cache identifies this as a repository file. The primary-source identity of the upstream update remains unverified. |
| [Bio-Rad 10000106678 Ver A, Sig 0119](https://web.archive.org/web/20200618221914id_/https://www.bio-rad.com/webroot/web/pdf/lsr/literature/10000106678.pdf) | recovered publication-era guide | Tables 16 and 18–21 cover amplification and workup. Tables 23–25 identify the custom Read 1 stock and run layout. |

Not obtained / not needed:

| What | URL | Why it matters |
|---|---|---|
| PMC copies of the supplements (`..._supp_NIHMS1615475-*`) | `https://pmc.ncbi.nlm.nih.gov/articles/instance/10299900/bin/NIHMS1615475-supplement-TableS4.xlsx` (and `-TableS5.tsv`, `-TableS6.tsv`; S1–S3, `-8.pdf`, `-Supplement_integrated.pdf` were saved but are reCAPTCHA pages) | redundant — the Springer `MOESM*` files are the same tables |

---

## 1. What it is

A **two-step, "tagment in bulk then barcode in droplets"** scATAC method 🟢: cells or
nuclei are tagmented in bulk with Tn5, kept intact, then co-encapsulated on the Bio-Rad
ddSEQ device with PCR mix and **barcoded beads**. In each droplet the bead oligos are
cleaved off the bead and act as PCR primers on the Nextera s5 end of the tagmented
fragments, putting the bead barcode at the fragment's 5' end (Supplementary Note). The
other end gets a plate-level N7xx sample index. There is **no UMI**. See
[Tn5 tagmentation](../ref/concepts/tn5-tagmentation.md) for the adaptor chemistry.

| | New thing here | Where else it turns up |
|---|---|---|
| 1 | **Super-loading beads**: beads loaded so densely that many droplets get ≥2; bead barcodes that share exact Tn5 insertion sites are merged afterwards (the **BAP** algorithm) 🟢 | 10x scATAC / inDrop avoid it with close-packed hydrogel beads instead |
| 2 | Bead oligo is a **primer** with a 3' s5 end, released into the droplet (by USER on a uracil linker — 🟡 *upstream*), not a capture probe | SureCell WTA (same bead platform, RNA) |
| 3 | **dsciATAC-seq**: bulk tagmentation in 24–96 wells with **barcoded Tn5** (6-nt barcode between s5 and ME), pool, then super-load *cells* too; cell = bead barcode × Tn5 barcode 🟢 | sci-ATAC-seq barcodes Tn5 the same way; SNARE/SHARE use other split-pool layers |
| 4 | Custom **Read 1 primer** so Read 1 starts directly in the bead barcode 🟢 (primer sequence 🟡 *upstream*) | Drop-seq / SureCell use a custom Read 1 too |

## 2. Oligos

### 2a. Published in the paper (Supplementary Table 6 = `MOESM8_ESM.xlsx`) — 🟢

Bead structure, as the table gives it (sheet "Bead structure"; the **"Linker sequence" cell
is empty** in the published file — checked in the raw xlsx, not a conversion loss):

```
Bead | Linker sequence | BC1 HHHHHHH | Phase Block none/A/CG/GCC/NVGC | Constant1 TATGCATGAC | BC2 HHHHHHH | Constant2 AGTCACTGAG | BC3 HHHHHHH | Nextera Read 1 TCGTCGGCAGCGTC
```

dsciATAC-seq Tn5 adaptors (sheet "dsciATAC-seq"):

```
ME complement:            /5Phos/CTGTCTCTTATACA/3ddC/
Nextera Read 2 Adapter:   GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG
Nextera Read 1 Adapter (modified to contain barcode):  TCGTCGGCAGCGTC HHHHHH AGATGTGTATAAGAGACAG
  1   AAAGAA   TCGTCGGCAGCGTCAAAGAAAGATGTGTATAAGAGACAG
  2   AACAGC   TCGTCGGCAGCGTCAACAGCAGATGTGTATAAGAGACAG
  ...                                   (96 oligos, numbered 1–96, barcodes in alphabetical order)
  96  TTTGGG   TCGTCGGCAGCGTCTTTGGGAGATGTGTATAAGAGACAG
```

Sample-index primers (sheet "N70X index primer sequences"), 24 of them, N701–N707,
N710–N712, N714–N716, N718–N724, N726–N729, e.g.:

```
N701  CAAGCAGAAGACGGCATACGAGATTCGCCTTAGTCTCGTGGGCTCGG
N729  CAAGCAGAAGACGGCATACGAGATGACGTCGAGTCTCGTGGGCTCGG
```

Spike-in for validating bead merging (sheet "Validation of multiple beads"), one
single-stranded 197-nt oligo, given in parts and as a full sequence:

```
Nextera Read 2                       GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG
Constant region                      CCTAGTCGCGTAGAC
Random region                        NNNNNNNNNNNNNN
Constant region                      TACGCTAGCCCGTGGCGCGTAGCGGACTTAATCCGACCTAGCGTAGCCCGACTTAGCGTATAAGTCCGCTACGCGTCGGTCTACCCGTAGAGCGCGCTAGTCCGTGTACGGTCCGACTAG
Nextera Read 1 (reverse complement)  GACGCTGCCGACGA
```

### 2b. Only on the upstream page (Bio-Rad information to scg_lib_structs) — 🟡 *(upstream)*

```
Bead oligo   |--5'- TTTTTTTUUUTTTTTAATGATACGGCGACCACCGAGATCTACACGCCTGTCCGCGGAAGCAGTGGTATCAACGCAGAGTAC <BC1:7> <phase:0-4> TATGCATGAC <BC2:7> AGTCACTGAG <BC3:7> TCGTCGGCAGCGTC -3'
ATAC Primer Mix   forward  AATGATACGGCGACCAC
                  reverse  CAAGCAGAAGACGGCAT
ATAC Sequencing Primer (custom Read 1)  GCCTGTCCGCGGAAGCAGTGGTATCAACGCAGAGTAC
Read 2 sequencing primer                GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG
Sample Index sequencing primer          CTGTCTCTTATACACATCTCCGAGCCCACGAGAC
Index kit (12009360)   CAAGCAGAAGACGGCATACGAGAT <8-bp sample index> GTCTCGTGGGCTCGG
```

The Bio-Rad spreadsheet linked from the upstream page gives the bead oligo **without** the
`TTTTTTTUUUTTTTT` linker (it starts `Bead-AATGATACG…`) and lists **192** 7-mers per
barcode position.

The official Bio-Rad Japanese SureCell guide M12173L (copyright 2019, hosted in a
2021-12 path) identifies the custom Read 1 primer as catalog **16005986**, 50 µM,
in its kit table (p. 5) and sequencing section (pp. 33–34). It confirms the
118/8/0/40 cycle layout but does not print primer bases. The 2024 guide at the
paper-cited number 10000106678 also names 16005986 without bases; its revision
history only reaches Ver B (2023). The recovered historical Ver A also identifies
16005986 by catalog number. The publication-linked v2.1 workbook and Bio-Rad’s
cDNA comparator support the candidate 37-nt contact. The exact order of 16005986
remains unresolved.

### 2c. Early comparison with the published paper

The table records the initial comparison. The original workbook and archive
review below supply the current assignments.

| Item | Paper (🟢) | Upstream (🟡) | Verdict |
|---|---|---|---|
| Bead constants, phase blocks, 3' s5 | as in 2a | identical | **agree** |
| Bead linker / P5 / Read-1 handle | cell left empty | `TTTTTTTUUUTTTTT` + P5 + 37-nt custom R1 site | upstream fills a gap; not checkable against the paper 🔴 |
| Barcode alphabet "HHHHHHH" | written as H | 192 barcodes per position, **171/192 contain G** 🟡 *(computed)* | "H" is a placeholder, **not** IUPAC H (= not G). Same for the Tn5 "HHHHHH": 86/96 Tn5 barcodes contain G 🟡 *(computed)* |
| 96 Tn5 barcodes | Table 6 | Bio-Rad sheet "dsci" | **identical list, same order** 🟡 *(computed)* |
| N7 index primer | 24 explicit primers | template `P7 <8> s7` | **agree** in layout |
| Bead release | "oligonucleotides … are cleaved from the physical bead" (Suppl. Note) | USER enzyme cuts the `UUU`, 37 °C 30 min | consistent; the 37 °C 30 min step is 🟢 in the PCR programme, "USER" is not named in the paper 🟡 |
| Read lengths | R1 118, i7 8, R2 40 | same | **agree** |
| Read-1 primer | "custom sequencing primer (part of the kit)" | sequence given | upstream adds the sequence |

### How the oligos interlock — 🟡 (computed with `lib/`)

- **Tn5 adaptors.** All 96 barcoded Read-1 adaptors = **`nextera.S5` + 6-nt barcode +
  `nextera.ME`**, 39 nt each. The 96 barcodes are distinct, minimum pairwise Hamming
  distance **3** (so 1-mismatch correction is unambiguous, as the methods use).
  The Read-2 adaptor is exactly **`nextera.ADAPTOR_S7`**. The ME complement
  `CTGTCTCTTATACA` = **`nextera.ME_RC[:14]`**, and the 3' ddC sits where the 15th
  complementary base is a C — so the "15-nucleotide" ME-complementary oligo of the
  methods is 14 written bases + ddC 🟢/🟡. Mixed 1:1:2 (R1 : R2 : ME-comp), so each
  transposome half gets either the barcoded s5 arm or the plain s7 arm; only the s5 end
  carries the Tn5 barcode.
- **N7xx primers** = **`illumina.P7` + 8-nt i7 + `nextera.S7`**, 47 nt, i.e. exactly
  `nextera.n7xx_primer(i7)`. The 8 nt are written as the **reverse complement of the
  standard Illumina N7xx index** (N701 contains `TCGCCTTA`, whose reverse complement
  `TAAGGCGA` is the N701 i7 read) — true for all 24. `lib/` has no N7xx index table, so the
  comparison to Illumina's list is by name, not asserted. 🟡
- **Bead oligo** (publication-linked ATAC-v2.1 workbook): `TTTTTTTUUUTTTTT` tether, then **`illumina.P5`** (29 nt,
  starts at position 15), then the 37-nt custom Read-1 site
  `GCCTGTCCGCGG` + **`rt.SMART_HANDLE`** + `AC` — i.e. the SMART/ISPCR handle
  `AAGCAGTGGTATCAACGCAGAGT` extended by `AC`, with a 12-nt 5' extension. Then
  BC1·phase·C1·BC2·C2·BC3 and a 3' **`nextera.S5`** (14 nt). The bead primes only through
  its 3' 14 nt, which anneal to the s5' of a tagmented fragment; a Tn5 barcode
  between s5 and ME (dsciATAC) is therefore **copied into the read, not primed over**.
- **ATAC Primer Mix**: Bio-Rad Ver A identifies stock 16005990. The two ordered
  oligos and their founding contacts remain unassigned.
- **Sequencing primers**: the model places a candidate Read 1 contact at the
  post-P5 handle and compatible Read 2 and Index 1 contacts on the N7 architecture.
  The exact study-used custom Read 1 stock remains open.
- **Barcode space** (Bio-Rad sheet): 192 7-mers per position, the **same list at BC1,
  BC2 and BC3**, minimum Hamming distance 3; the phase block is tied to the BC1 entry
  (39 none, 38 `A`, 39 `CG`, 38 `GCC`, 38 `NVGC`). 192³ ≈ 7.1 × 10⁶ bead barcodes; × 96
  Tn5 barcodes for dsciATAC. 🟡 *(computed from upstream file)*
- **Spike-in oligo**: 197 nt = `nextera.ADAPTOR_S7` + 15-nt constant + N₁₄ + 120-nt
  constant + `nextera.S5_RC`. Its 3' end is complementary to the bead oligo's 3' s5, so
  the bead primer extends on it and N7xx primes on its S7 end — it amplifies like an
  ATAC fragment, with no ME on the s5 side. Read 2 (S7+ME primer) reads the 15-nt
  constant then the 14 random bases: 29 nt, inside the 40-cycle Read 2 — matching the
  methods ("15-bp constant sequence … 14 bases downstream"). 🟡

## 3. Step by step

🟢 from the methods unless marked; formulations are deferred by the paper to the Bio-Rad
user guide. The recovered Ver A gives the stock identities and cycling tables.

1. **Cells / nuclei**: cell lines lysed Omni-ATAC style (0.1 % NP-40, 0.1 % Tween-20,
   0.01 % digitonin, 10 mM NaCl, 3 mM MgCl₂, 10 mM Tris pH 7.4, 3 min on ice), diluted
   with ATAC-Tween buffer. PBMC/BMMC: lysis during tagmentation (Whole Cell Tagmentation
   Mix, 0.1 % Tween-20, 0.01 % digitonin, PBS + 0.1 % BSA). Mouse brain: nuclei washed in ATAC-Tween buffer, then the whole-cell protocol.
2. **Bulk tagmentation**: ATAC Tagmentation Buffer + ATAC Tagmentation Enzyme (a
   concentrated Tn5 that the paper benchmarks against Illumina TDE1; 2.5 µL in 50 µL), 37 °C 30 min with agitation
   (ThermoMixer); then on ice. Products: s5/s5, s7/s7 and s5/s7 fragments with the 9-bp
   gap ([Tn5 tagmentation](../ref/concepts/tn5-tagmentation.md)); Tn5 stays bound so
   nuclei stay intact.
   - **dsciATAC variant**: Tn5 assembled in-house — barcoded R1 adaptor : R2 adaptor :
     ME-complement 1:1:2, 100 µM total in 50 mM NaCl, 85 °C then −1 °C/min to 20 °C,
     hold 2 min; diluted 1:1 in glycerol, mixed 1:1 with 14.8 µM Tn5, 30 min RT, stored
     −20 °C. One barcode per well: 24-plex (oligos 1–3, 13–15, …, 85–87), 48-plex
     (1–6, 13–18, …, 85–90), or 96-plex (1–96; 20 µL, 4 µL Tn5, 8,000 BMMCs per well).
     Wells pooled, washed in buffer without Tn5.
3. **Droplets**: tagmented cells/nuclei + PCR mix + beads on the ddSEQ Single-Cell
   Isolator; beads super-loaded (800 and 5,000 beads/µL named in the Methods λ estimate;
   5,000 beads/µL for mouse brain). Droplets with more than one bead are **kept**: their
   barcodes are merged computationally by BAP (Results; Methods "Identification of
   multiple beads per droplet"), not removed experimentally. The Methods name the
   SureCell ATAC-Seq Index Kit 12009360 for "bead barcoding and sample indexing"; that
   the kit primers are the Table 6 N70X primers is plausible, not stated 🟡.
4. **In-droplet programme** (C1000 Touch, deep-well module):
   37 °C 30 min → 85 °C 10 min → 72 °C 5 min → 98 °C 30 s → 8 × (98 °C 10 s, 55 °C 30 s,
   72 °C 60 s) → 72 °C 5 min. 🟢
   Interpretation 🟡 *(upstream + computed)*: 37 °C = USER cleaves the `UUU` linker and
   releases the bead oligo into the droplet; 72 °C 5 min = gap fill-in of the 9-bp
   Tn5 gaps, which also completes the s5'/s7' complements the primers anneal to;
   cycling = bead oligo (3' s5) × N7xx (3' s7) amplify s5/s7 fragments. s5/s5 fragments
   get the bead primer at both ends (P5 only) and s7/s7 the N7 primer at both ends
   (P7 only), so neither forms a clusterable library. 85 °C 10 min: purpose not stated 🔴
   (USER inactivation and/or Tn5 release are plausible 🟡).
   Graph order (2026-10-17 correction): the 37 °C / 85 °C bead-release interval and
   the 72 °C 5 min step happen **inside the droplets**, after partition. Earlier
   versions of the model filled gaps before encapsulation and discarded multi-bead
   droplets; both were repository modelling errors. The release step is a warned
   boundary; s5/s5 and s7/s7 products are an inferred, unresolved off-product (not
   physically separated by any represented step).
5. **Break emulsion** to release droplet contents, then perform AMPure XP clean-up.
6. **Second PCR**: 98 °C 30 s → 7–9 cycles (by cell input) of 98 °C 10 s, 55 °C 30 s,
   72 °C 60 s → 72 °C 5 min. The Bio-Rad guide names ATAC Primer Mix 16005990.
   The PCR uses the cleared AMPure eluate. AMPure XP, Bioanalyzer HS.
7. **Spike-in experiment only**: the 197-nt random oligo library added at 5 nM after
   tagmentation, before encapsulation.

## 4. Final libraries — 🟡 (assembled from the oligos above)

**dscATAC-seq** (top strand, 5'→3'):

```
[open outer boundary] · P5 · candidate R1 contact · BC1(7) · phase(0-4) · TATGCATGAC · BC2(7) · AGTCACTGAG · BC3(7) · s5 · ME · <genomic insert> · ME' · s7' · i7'(8) · candidate P7' -3'
```

**dsciATAC-seq**: as above with the 6-nt Tn5 barcode between s5 and ME:

```
[open outer boundary] · P5 · candidate R1 contact · BC1 · phase · C1 · BC2 · C2 · BC3 · s5 · <tn5bc:6> · ME · <genomic insert> · ME' · s7' · i7' · candidate P7' -3'
```

The bead workbook describes the starting tether. The endpoint after release and
the second PCR remains open in the study library.

## 5. Sequencing

🟢 NextSeq 550, High Output 150-cycle kit, loaded at 1.5 pM. **Read 1 118 cycles
(custom primer from the kit), i7 8 cycles, Read 2 40 cycles.** No i5 read.

| Read | Primer | Reads |
|---|---|---|
| Read 1 (118) | ATAC Sequencing Primer 16005986; candidate contact below | BC1 · phase · C1 · BC2 · C2 · BC3 · s5 · ME = **74–78 nt** (dsci: + Tn5 bc = **80–84 nt**), then **40–44 nt** of genome (dsci: **34–38 nt**) 🟡 *(computed)* |
| Index 1 (8) | `nextera.INDEX1_PRIMER` 🟡 | sample index (N7xx) |
| Read 2 (40) | `nextera.READ2_PRIMER` 🟡 | genome from the s7 end |

Barcodes are parsed with UMI-tools and assigned to the closest whitelist 6-/7-mer with ≤1
mismatch 🟢 — consistent with the minimum Hamming distance 3 of both lists 🟡.

## 6. Open questions

- 🔴 The exact released bead-side end and the supplied custom Read 1 primer order
  remain open. The publication-linked workbook gives a candidate starting tether
  and the pre-BC1 handle.
- 🔴 Purpose of the **85 °C 10 min** step; whether USER is the release mechanism (paper
  says only "cleaved").
- 🔴 Bio-Rad Ver A Tables 18–21 identify the second-PCR mix and cycling options. The primer orders remain open.
- 🟡 "HHHHHHH"/"HHHHHH" in the tables is not IUPAC H — most barcodes contain G.
- 🟡 Whether the 24 N7xx primers of Table 6 are identical to the ddSEQ Index Kit
  (12009360) content: plausible, not stated.

## 7. Bounded pass 2026-10-17 (round breadth-first-09)

Originals read (capped at three): author manuscript PMC10299900 JATS text lines
153–179 (tagmentation, droplet library preparation and sequencing, indexed Tn5 assembly,
24/48-plex wells), 83/87/99 (super-loading, cell loading above Poisson), 195–237
(multi-bead identification, bead concentrations); Supplementary Table 6 (MOESM8) all
sheets; Supplementary Note (MOESM1) lines 136–149. Scraper run on both bundles.
Bio-Rad guide 10000106678 (2024 revision on disk) and M12173L were not re-read in this
pass. The publication-era 2018 guide was unavailable at that time. No missing-information claim
is accepted by this pass.

## 8. How this note was made (tool evaluation)

`get_sources.py` got the PMC full text and all eight Springer supplements; the PMC
copies of the supplements came back as reCAPTCHA HTML pages saved under `.pdf`/`.xlsx`
names (and S4–S6 as `(manual)`), but the Springer files made them redundant. It did not
follow the upstream page's link to the Bio-Rad bead spreadsheet; that was fetched by hand
and converted with `doctext.py`. `scrape_primers.py` put Supplementary Table 6 first and
recognised P7/S7/ME in the index primers and adaptors, but did not flag `nextera.S5` in
the 96 barcoded Tn5 oligos (only `nextera.ME`). Reaction order came from reading the
methods.


## dscATAC first droplet PCR copy, 2026-12-03

The published Supplementary Note assigns first copying to the released bead
oligo, and Table 6 prints its 14-base 3′ s5 arm. For the representative
gap-filled s5/s7 class, the complementary s5 site is at the 3′ end of the
strand being copied. The diagram now shows extension across the genomic
region in the correct direction and follows the resulting daughter into
the remaining cycles of the same droplet PCR.

The physical gap fill and this selected tagmentation class remain inferred.
The model leaves the bead-bound precursor’s unpublished 5′ sequence,
study-specific index member and full paired cycle unassigned.

The defining Droplet library preparation and sequencing Methods
(PMC10299900, line 167) specifies emulsion disruption followed by AMPure
cleanup. The graph follows released droplet contents into that cleanup
and leaves cross-well pooling unassigned. The currently cached Bio-Rad
10000106678 guide (version 1.0.1, chapter 4, pp. 43–45) independently
illustrates a well-by-well workup with emulsion disruption before beads.
The publication-era Ver A also places emulsion disruption before the first AMPure cleanup in its section 7. The graph retains the study’s reported timing and scope.

### The bead attachment is cleaved before priming

The published Supplementary Note beside Supplementary Fig. 1d
describes cleavage of the barcoded oligonucleotides from the beads.
The workflow now shows the bead-linked oligo entering the droplet and
the released primer appearing alongside tagmented fragments and bead
material. The attached and released views leave linker chemistry and
the identity of the cleavage hold unresolved.
[Published article and supplements](https://pmc.ncbi.nlm.nih.gov/articles/PMC10299900/)

### The candidate N7 end is visible throughout recovery

The defining Droplet library preparation and sequencing Methods name kit
12009360. Supplementary Table 6's N70X sheet prints the P7, sample index and
s7 architecture. The published oligo sheet accompanies the indexed-Tn5
branch. For dscATAC, the audited diagram uses that N7 family as a candidate.
Its s7 arm pairs to the end of the first bead-primer daughter. Copying that
daughter and its reverse strand places the candidate P7 outside the
eight-base index and both upstream of the s7/ME contact. The diagram follows
this interval through both cleanups, re-amplification and loading. The
study-specific index member and the second-PCR primer sequences remain open.

Bio-Rad's Ommition guide, chapter 3, pp. 20–21 confirms the expected
SureCell Read 1 from the first bead barcode to genomic DNA in the two
reported layouts. Those diagrams begin at the first called barcode base,
leaving the external 5′ bead arm and the upstream custom Read 1 contact open.
Ver A Table 23 identifies the kit primer 16005986 by catalogue number.
[Bio-Rad Ommition guide](https://www.bio-rad.com/sites/default/files/2022-09/Bulletin_3408.pdf)


### Publication-era kit and deposited barcode workbook

Bio-Rad Ver A Tables 16 and 18–21 corroborate the droplet thermocycling and identify the subsequent ATAC Primer Mix 16005990. Tables 23–25 identify the custom Read 1 stock 16005986 and the single-index 118/8/0/40 layout. The contemporary instrument guide describes cartridge loading and run setup. The primer orders and purpose of the 85 °C hold remain open. [Bio-Rad Ver A](https://web.archive.org/web/20200618221914id_/https://www.bio-rad.com/webroot/web/pdf/lsr/literature/10000106678.pdf), [Illumina NextSeq 15057456 v01](https://web.archive.org/web/20160803214717id_/http://support.illumina.com:80/content/dam/illumina-support/documents/documentation/system_documentation/nextseq/nextseq-custom-primers-guide-15057456-01.pdf).

The deposited mouse whole-brain BarcodeLogic workbook starts at BC1 and lists the phase variants none, `A`, `CG`, `GCC` and `NVGC`. The drawing uses the `CG` example. The 40-cycle opposite mate has at least 74 known bases plus the genomic insert between its entry and the unresolved bead side, and Read 1 starts downstream of that side. The matched archive cannot expose that boundary. [GSE123576 BarcodeLogic workbook](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE123nnn/GSE123576/suppl/GSE123576_mousebrain_BarcodeLogic.xlsx).

## Publication-era bead-side arm

The open readout shows a candidate 37-base Read 1 contact. The ATAC-v2.1
workbook puts that handle directly before BC1, the first called barcode
in the deposited layout. Bio-Rad prints the identical sequence as a
first sequencing primer for a separate cDNA embodiment. The full
candidate pairs to the copied handle and its 3′ end places cycle 1 at
BC1. The supplied 16005986 oligo order and the physical bead-side end
after release and re-amplification remain open.
[Bio-Rad WO2018027048A1, paragraph 0022, SEQ ID NO. 9](https://patentimages.storage.googleapis.com/10/03/48/a9892f59b31f75/WO2018027048A1.pdf#page=10)

A representative transferred s5–mosaic-end strand accompanies the bead
through partitioning and bead release. The bulk dscATAC-seq adapter arm
is inferred from the published bead primer contact. The diagram then
carries the library to the NextSeq 550 at the reported 1.5 pM.

The study-linked BAP release includes the original ATAC Bead Structure workbook. Its ATAC-v2.1 row prints P5 and a fixed handle immediately upstream of BC1, following a uracil-bearing tether. The worksheet and the corresponding parser agree on both inter-barcode constants and all 192 seven-base barcode members, in the same order. The worksheet’s one-line v2.1 summary ends in the v2.0 terminal motif, while the v2.1 per-block row, published Table 6 and parser agree on s5. The diagram follows that verified s5 contact and carries the worksheet’s candidate P5 and fixed upstream handle through amplification. The precise release end, the outer physical boundary after the second PCR, and the complete custom Read 1 primer remain open. [Original bead workbook, v2 Beads](https://raw.githubusercontent.com/caleblareau/bap/7872481ecbf6b07a7b4aab7eac6c697c208b2a98/meta/20171216_ATAC%20Bead%20Structure.xlsx) · [Publication-tagged BAP parser](https://raw.githubusercontent.com/caleblareau/bap/7872481ecbf6b07a7b4aab7eac6c697c208b2a98/bap/barcode/modes/biorad_v2.py)


## Droplet recovery and a longer-read kit comparison

The publication-era Bio-Rad guide names Droplet Disruptor 12008761 and
water as separate additions after the droplet thermocycling. It directs
AMPure XP binding in the upper aqueous layer while the oil stays in the
well. Both liquid layers are discarded after the beads are recovered.
The molecular route follows the recovered aqueous DNA into the first
AMPure eluate and subsequent amplification. Bio-Rad’s separate mixed-species
ATAC disclosure corroborates the order of droplet PCR, emulsion breakage,
second PCR and sequencing. The two re-amplification oligos remain open.
[Bio-Rad Ver A §7.1](https://web.archive.org/web/20200618221914id_/https://www.bio-rad.com/webroot/web/pdf/lsr/literature/10000106678.pdf) · [Bio-Rad US11479816 B2, Example 3](https://patentimages.storage.googleapis.com/dc/7b/10/8a7c4dd75f8935/US11479816.pdf)

Suen et al. used the same SureCell library and index kits for perinatal
mouse testis and reported 150 bases per mate on HiSeq 2000.
The experiment inventory for GEO GSE164439 lists 300 bases per pair in
all eight runs. The selected P0 experiment SRX9806206 is listed as paired
genomic ATAC-seq. This is a separate longer-read comparison for adapter
read-through. The displayed dscATAC structure has 142 bases from the
opposite edge of the insert through the candidate P5 end when using the
CG phase block. Its dsciATAC counterpart adds six bases. A 150-base mate
would therefore require an insert of at most 8 or 2 bases respectively
to span the entire interval, even before any extra upstream bases. The
matched 40-cycle study mates provide no such span. No comparator reads
were sampled. [Suen et al. Methods](https://elifesciences.org/articles/75624#s4) · [GEO GSE164439](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE164439) · [ENA SRX9806206](https://www.ebi.ac.uk/ena/browser/view/SRX9806206)

### Sample index in the mouse library

All 16 original mate filenames for GSM3507342 carry N721. Supplementary
Table 6 places `GCAGCGTA` between P7 and s7 in its N721 order. The diagram
shows this inferred index entering droplet PCR and remaining in the cleared
AMPure eluate that feeds the second PCR. The package reports 118-base and
40-base mates. The separate index call, exact ordered kit oligos, and
physical bead-side boundary remain open. [Original SRA experiment package](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=6938207,6938135&retmode=xml)

## Library termini (ends gate, 2026-12-20)

- 🟡 After the second PCR the library is drawn from the first base of the candidate P5 (`AATGATACGGCG…`,
  from the BAP `ATAC-v2.1` worksheet row) to the P7 cap after the Table 6 N7 oligo. The 5′ end is inferred as the
  terminus of a standard P5-containing second-PCR product. ATAC Primer Mix 16005990 and the Read 1 stock 16005986 are not
  printed, so the end is not a verified primer order. The released bead oligo's own 5′ boundary (tether
  and cleavage products) is kept only on the droplet amplicons and is not carried past the second PCR.
- 🔴 Still open: the two ordered primers in the mix, whether the mix reaches into the pre-BC1 handle, and the bead-side boundary.

## Visible primer limits made specific (2026-12-20, round 2026-12-20-unresolved-primers)

Re-checked: Bio-Rad SureCell ATAC-Seq guide 10000106678 Ver A (Tables 18–19, §7 second
PCR), the Bio-Rad patent WO2018027048A1 and Supplementary Table 6 for P5/P7-terminal
re-amplification primers. 🔴 Bio-Rad prints part numbers only: the oligo sequences of ATAC
Primer Mix 16005990 (second PCR) and ATAC Sequencing Primer 16005986 are not printed, and
the patent prints no P5/P7 re-amplification primer. The second-PCR contacts therefore stay
undrawn; the page now says exactly which Bio-Rad components are undisclosed. The SRA mates
(118/40 bases) contain no index read. These texts live in shared dscatac.py/page_parts.py
and apply identically to the dsciATAC-seq page (same kit).
