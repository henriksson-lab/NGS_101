# 10x Chromium Single Cell 3' Feature Barcoding — antibody tags and sgRNAs on the 3' v3 bead

> **Evidence marking.** 🟢 verbatim from the source · 🟡 derived or inferred · 🔴 not
> published. Relationships marked 🟡 *(computed)* were worked out with `lib/` while
> writing this note.
> **Source situation:** this is a vendor kit with no defining paper. The primary chemistry
> sources are 10x user guides CG000185 Rev B (Cell Surface Protein) and CG000184 Rev A
> (CRISPR Screening), including their oligo appendices.

**10x Chromium Single Cell 3' Feature Barcoding** (10x Genomics, with the v3 3' chemistry,
2018; carried into GEM-X 3' v4, 2024). No defining publication. The scg_lib_structs page
cites as background:

- Stoeckius M *et al.* "Simultaneous epitope and transcriptome measurement in single
  cells." *Nat Methods* 2017. doi:[10.1038/nmeth.4380](https://doi.org/10.1038/nmeth.4380) — CITE-seq, the antibody-tag idea.
- Briner AE *et al.* "Guide RNA functional modules direct Cas9 activity and orthogonality."
  *Mol Cell* 2014. doi:[10.1016/j.molcel.2014.09.019](https://doi.org/10.1016/j.molcel.2014.09.019) — sgRNA scaffold module names.
- Sanjana NE, Shalem O, Zhang F. "Improved vectors and genome-wide libraries for CRISPR
  screening." *Nat Methods* 2014. doi:[10.1038/nmeth.3047](https://doi.org/10.1038/nmeth.3047) (GeCKOv2).
- Koike-Yusa H *et al.* "Genome-wide recessive genetic screening in mammalian cells with a
  lentiviral CRISPR-guide RNA library." *Nat Biotechnol* 2014. doi:[10.1038/nbt.2800](https://doi.org/10.1038/nbt.2800).
- Datlinger P *et al.* "Pooled CRISPR screening with single-cell transcriptome readout."
  *Nat Methods* 2017. doi:[10.1038/nmeth.4177](https://doi.org/10.1038/nmeth.4177) (CROP-seq).
- Mimitou EP *et al.* "Multiplexed detection of proteins, transcriptomes, clonotypes and
  CRISPR perturbations in single cells." *Nat Methods* 2019. doi:[10.1038/s41592-019-0392-0](https://doi.org/10.1038/s41592-019-0392-0) (ECCITE-seq; 10x 5').
- Frangieh CJ *et al.* "Multimodal pooled Perturb-CITE-seq screens in patient models define
  mechanisms of cancer immune evasion." *Nat Genet* 2021. doi:[10.1038/s41588-021-00779-1](https://doi.org/10.1038/s41588-021-00779-1) (preprint doi:10.1101/2020.09.01.267211).

Sources read (fetched by `tools/get_sources.py` into `$CHEM_DATA/sources/<slug>/`,
never committed). The vendor guides are cited from the bundles of the protocols that now
own them; this combined note was first written against the legacy bundle
`10x-chromium-single-cell-3-featurebarcoding/`, which still holds the background papers.

| File | What | Used for |
|---|---|---|
| `10x-chromium-single-cell-3-v3-cell-surface-protein/scg_CG000185_ChromiumSingleCell3__FeatureBarcode_CellSurfaceProtein_Rev_B.pdf(.txt)` | 10x 3' v3 Cell Surface Protein user guide (scg_lib_structs mirror of the vendor PDF) | **all Cell Surface Protein oligos, products and read layout** |
| `10x-chromium-single-cell-3-v3-crispr-screening/scg_CG000184_ChromiumSingleCellSingleCell3v3_FeatureBarcodingtechnology_CRISPR_RevA.pdf(.txt)` | 10x 3' v3 CRISPR Screening user guide (scg_lib_structs mirror of the vendor PDF) | **all CRISPR library oligos, products and read layout** |
| `10x-chromium-single-cell-3-ge-v3/scg_CG000183_ChromiumSingleCell3__v3_UG_Rev-A.pdf(.txt)` | 10x 3' v3 GEX user guide (same md5 as the legacy bundle's hand-added `upstreamdata_` copy) | bead oligos (dT, Capture Seq 1), TSO, cDNA primers, i7 index primer, read lengths |
| `10x-chromium-gem-x-single-cell-3-ge-v4/10x_CG000731_ChromiumGEM-X_SingleCell3_ReagentKits_v4_UserGuide_RevA.pdf(.txt)` | 10x GEM-X 3' v4 GEX user guide (same md5 as the legacy bundle's hand-added `upstreamdata_` copy) | v4 bead has **only Capture Sequence 1**; dual-index layout |
| [10x Chromium i7 Multiplex index map](https://cdn.10xgenomics.com/raw/upload/v1655155614/support/in-line%20documents/chromium-shared-sample-indexes-plate.json) | official vendor JSON, linked by the [3′ sample-index page](https://www.10xgenomics.com/support/universal-three-prime-gene-expression/documentation/steps/library-prep/sample-index-sets-for-single-cell-3) | v3 sample-index assignments, four 8-nt oligos per well |
| `006726_v1.full.pdf`, `nmeth.3047_*MOESM647_ESM.pdf` | Sanjana 2014 (preprint, SI) | GeCKO sgRNA scaffold (DNA) |
| `nmeth.4380_PMC5669064.html` | CITE-seq | poly(A) ADT design, Nextera-handle ADTs |
| `s41588-021-00779-1_*`, `2020.09.01.267211_*` | Perturb-CITE-seq (paper, SI, Table 8) | a 10x 3' v3 *alternative*: poly(A) ADT + CROP-seq dial-out |
| `s41592-019-0392-0_*` | ECCITE-seq | 5' relative, only skimmed |
| `nmeth.4177_*`, `nbt.2800_*` | CROP-seq, Koike-Yusa | vector background, not read in detail |

The background papers above are in the legacy `10x-chromium-single-cell-3-featurebarcoding/`
bundle. The scg_lib_structs page `upstream_10xChromium3fb.html` in that bundle is
inspiration only, **not a source**. Anything below attributed to that page (marked
"(upstream)", or written "as the upstream page writes them") records what it says for
comparison; it is unverified 🟡 and is not evidence until checked against a vendor guide.

Not fetched (listed `(manual)` in `MANIFEST.tsv`): Briner 2014 (Mol Cell, publisher page
only); the PMC supplements of nmeth.3047, nmeth.4380, s41588-021-00779-1 and
s41592-019-0392-0 (download gate). Later v3.1 and v4 Feature Barcode guides were not used
for the v3 schematics documented here.

---

## 1. What it is

The 3' v3 Gel Bead carries **three** primer species on the same bead, all with the same
16-nt cell barcode *pattern* and a 12-nt UMI 🟢 (CG000183, intro and appendix):

1. **TruSeq Read 1 handle + barcode + UMI + poly(dT)** — the ordinary 3' gene-expression primer.
2. **Nextera Read 1 (Read 1N) handle + barcode + UMI + Capture Sequence 1**.
3. **Read 1N handle + barcode + UMI + Capture Sequence 2**.

The gene-expression protocol uses only (1); Feature Barcoding uses (2)/(3) to prime from
any molecule that ends in the **reverse complement of a capture sequence**: an
oligo-conjugated antibody (TotalSeq-B type) or an sgRNA engineered to carry the capture
sequence. All three bead primers extend in the same RT, so mRNA and feature molecules from
one cell share a GEM but **not the same barcode sequence**: the upstream page states the
feature-primer barcodes differ from the dT-primer barcodes in the same bead and must be
translated with the Cell Ranger file `translation/3M-february-2018.txt.gz` (v3) or
`3M-3pgex-may-2023.txt.gz` (v4). 🟡 (upstream only)

| | New thing here | Where else it turns up |
|---|---|---|
| 1 | A **second, non-poly(dT) capture primer on the bead** with a different Read 1 handle (Nextera Read 1N), so feature libraries are separable by PCR from gene-expression cDNA | CITE-seq/Perturb-CITE-seq instead put a poly(A) tail on the ADT and share the dT primer |
| 2 | **Direct sgRNA capture** at the 3' bead via a capture-sequence insert in the scaffold, no polyadenylated reporter needed | ECCITE-seq does direct sgRNA capture on the 5' bead with a scaffold-specific RT primer; CROP-seq/Perturb-seq read a Pol II reporter |
| 3 | Antibody tags and sgRNAs **share** Capture Sequence 1; the read-2 side differs (TruSeq Read 2 in the ADT vs. TSO for the sgRNA) | — |

Builds on [reverse transcription](../ref/concepts/reverse-transcription.md) and, for the
sgRNA arm and the mRNA arm, [template switching](../ref/concepts/template-switching.md).
The antibody arm does **not** need template switching (§3, step 4).

## 2. Oligos

### Confirmed in the 10x 3' v3 user guide (CG000183, appendix "Oligonucleotide Sequences") — 🟢

```
Gel Bead, dT       5'-CTACACGACGCTCTTCCGATCT-NNNNNNNNNNNNNNNN-NNNNNNNNNNNN-TTTTTTTTTTTTTTTTTTTTTTTTTTTTTT-3'
Gel Bead, CS1      5'-GTCAGATGTGTATAAGAGACAG-NNNNNNNNNNNNNNNN-NNNNNNNNNNNN-TTGCTAGGACCGGCCTTAAAGC-3'
                   ("Primer not used for 3' Gene Expression")
TSO (PN-3000228)   5'-AAGCAGTGGTATCAACGCAGAGTACATrGrGrG-3'
cDNA Primers (PN-2000089)  Fwd 5'-CTACACGACGCTCTTCCGATCT-3'   Rev 5'-AAGCAGTGGTATCAACGCAGAG-3'
Chromium i7 Sample Index (PN-220103)  5'-CAAGCAGAAGACGGCATACGAGAT-NNNNNNNN GTGACTGGAGTTCAGACGTGT-3'
```

🟢 PN-220103 is the **Chromium i7 Multiplex Kit**. Each v3 index-plate well contains
four different 8-nt i7 oligos, not one fixed barcode: 10x lists SI-GA-A1 as
`GGTTTACT`, `CTAAACGG`, `TCGGCGTC`, `AACCGTAA` in the linked index map.

The guide's intro figure calls the bead dT "Poly(dT)VN", the appendix writes T30 without VN;
the v4 guide (CG000731) writes `TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTVN`. 🟢 both; the v3
inconsistency is the guide's own.

### Confirmed in the v3 Feature Barcode user guides (CG000185 / CG000184) — 🟢

```
Gel Bead, CS2      |--5'- GTCAGATGTGTATAAGAGACAG[16-bp cell barcode][12-bp UMI]CCTTAGCCGCTAATAGGTGAGC -3'

Capture Sequence 1 rc:  5'- GCTTTAAGGCCGGTCCTAGCAA -3'
Capture Sequence 2 rc:  5'- GCTCACCTATTAGCGGCTAAGG -3'

Antibody DNA oligo:  5'- GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT[random 10-mer][15-bp antibody barcode][random 9-mer]GCTTTAAGGCCGGTCCTAGCAA -3'

Feature cDNA Primers 1 (PN-2000096, CRISPR): mRNA pair = PN-2000089 pair above, plus
   sgRNA Fwd   5'- GCAGCGTCAGATGTGTATAAGAGACAG -3'
   sgRNA Rev   5'- AAGCAGTGGTATCAACGCAGAG -3'
Feature cDNA Primers 2 (PN-2000097, surface protein): mRNA pair, plus
   ADT Fwd     5'- GCAGCGTCAGATGTGTATAAGAGACAG -3'
   ADT Rev     5'- GTGACTGGAGTTCAGACGT -3'
Feature SI Primers 1 (PN-2000098, CRISPR only):
   Fwd 5'- AATGATACGGCGACCACCGAGATCTACACTCGTCGGCAGCGTCAGATGTGTATAAGAGACAG -3'
   Rev 5'- GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCTAAGCAGTGGTATCAACGCAGAG -3'
Feature SI Primers 2 (PN-2000099):
   5'- AATGATACGGCGACCACCGAGATCTACACTCGTCGGCAGCGTCAGATGTGTATAAGAGACAG -3'
```

sgRNA scaffolds as the upstream page writes them (RNA, then the capture sequence in DNA
letters as on the page). GeCKOv2 / mouse v1 / CROP-seq backbone:

```
5'- GUUUUAGAGCUAGAAAUAGCAAGUUAAAAUAAGGCUAGUCCGUUAUCAACUUGAAAAAGUGGCACCGAGUCGGUGCUUUUUU -3'
```

(🟢 as DNA in Sanjana 2014, `006726_v1.full.pdf` and `nmeth.3047_*MOESM647_ESM.pdf`.)
Perturb-seq backbone (Adamson 2016, Addgene #85967; paper not in sources, 🟡):

```
5'- GUUUAAGAGCUAAGCUGGAAACAGCAUAGCAAGUUUAAAUAAGGCUAGUCCGUUAUCAACUUGAAAAAGUGGCACCGAGUCGGUGCUUUUUUU -3'
```

and the four capture-sequence placements (upstream, following the 10x guide-RNA note):

```
CS1 in hairpin  5'- [Protospacer]GUUUAAGAGCUAAGCUGGAAACAGCAUAGCAAGUUUAAAUAAGGCUAGUCCGUUAUCAACUUGGCCGCTTTAAGGCCGGTCCTAGCAAGGCCAAGUGGCACCGAGUCGGUGCUUUUUUU -3'
CS2 in hairpin  5'- [Protospacer]GUUUAAGAGCUAAGCUGGAAACAGCAUAGCAAGUUUAAAUAAGGCUAGUCCGUUAUCAACUUGGCCGCTCACCTATTAGCGGCTAAGGGGCCAAGUGGCACCGAGUCGGUGCUUUUUUU -3'
CS1 at 3' end   5'- [Protospacer]GUUUAAGAGCUAAGCUGGAAACAGCAUAGCAAGUUUAAAUAAGGCUAGUCCGUUAUCAACUUGAAAAAGUGGCACCGAGUCGGUGCGCTTTAAGGCCGGTCCTAGCAAUUUUUUU -3'
CS2 at 3' end   5'- [Protospacer]GUUUAAGAGCUAAGCUGGAAACAGCAUAGCAAGUUUAAAUAAGGCUAGUCCGUUAUCAACUUGAAAAAGUGGCACCGAGUCGGUGCGCTCACCTATTAGCGGCTAAGGUUUUUUU -3'
```

### Other 10x-3'-v3 readouts in the sources (not Feature Barcoding) — 🟢

Perturb-CITE-seq (Frangieh 2021, Extended Data / Supplementary Table 8, `MOESM3_ESM.xlsx`)
ran 10x 3' v3 *without* the capture sequences: CITE-seq ADTs (poly(A)-tailed, captured by
the dT primer) and a CROP-seq "dial-out" PCR from the whole-transcriptome amplification:

```
CROPDialOut_R1       CTACACGACGCTCTTCCGATCT
CropDialOut_U6_F     GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCTTGTGGAAAGGACGAAACACC
CropDialOut_P5_R1    AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTC
Shari oligos 96 well CAAGCAGAAGACGGCATACGAGATNNNNNNNNGTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT
```

## 3. How the oligos interlock — 🟡 (computed with `lib/`)

Handles:

- Bead dT primer handle `CTACACGACGCTCTTCCGATCT` = **`illumina.TRUSEQ_READ1[-22:]`** (partial Read 1).
- Bead CS1/CS2 primer handle `GTCAGATGTGTATAAGAGACAG` = **`nextera.READ1_PRIMER[-22:]`**
  = the last 3 nt of `nextera.S5` + the full 19-nt **`nextera.ME`**. "Read 1N" is the
  Nextera Read 1 primer, so the feature reads use a *different* Read 1 primer from the
  gene-expression reads, on the same flow cell.
- Feature cDNA Fwd `GCAGCGTCAGATGTGTATAAGAGACAG` (27 nt) = `nextera.READ1_PRIMER[-27:]`:
  5 nt longer than the bead handle, so it extends the handle on the first PCR cycles.
- Feature SI Fwd (PN-2000098/99) = **`illumina.P5` + `nextera.READ1_PRIMER`** exactly (62 nt).
- Antibody oligo 5' end = **`illumina.TRUSEQ_READ2`** exactly (34 nt); ADT cDNA Rev
  `GTGACTGGAGTTCAGACGT` = `TRUSEQ_READ2[:19]`.
- TSO DNA part `AAGCAGTGGTATCAACGCAGAGTACAT` starts with **`rt.SMART_HANDLE`**; the
  cDNA Rev / "partial TSO" primer = `SMART_HANDLE[:22]`. Copied into cDNA, the TSO end
  reads `CCCATGTACTCTGCGTTGATACCACTGCTT` (30 nt) on the top strand.
- Feature SI Primers 1 Rev = **`illumina.TRUSEQ_READ2` + partial TSO** (56 nt): it
  converts the sgRNA amplicon's TSO end into a TruSeq Read 2 end, so that **both** feature
  library types end in Read 2 and take the same Chromium i7 primer.
- Chromium i7 primer = **`illumina.P7`** + 8-nt index + `TRUSEQ_READ2[:21]`.
- The 10x GEX sample-index forward primer (and Frangieh's `CropDialOut_P5_R1`) =
  `illumina.P5` + `TRUSEQ_READ1[4:24]` — P5 ends in `ACAC`, which is also the first 4 nt of
  TruSeq Read 1, so the two overlap.
- `CropDialOut_U6_F` = `TRUSEQ_READ2` + `TGTGGAAAGGACGAAACACC`, which ends in
  `crispr.U6_3PRIME` (the U6 promoter just before the spacer).

Capture sequences and sgRNA designs:

- CS1rc = revcomp(CS1) and CS2rc = revcomp(CS2); both 22 nt. The ADT's 3' end is CS1rc,
  so the **antibody oligo hybridises to the CS1 bead primer** and the bead primer extends
  across it (DNA template; MMLV RT has DNA-dependent polymerase activity).
- "3'-end" sgRNA designs = Perturb-seq scaffold minus its 7 terminal U + CSrc + 7 U
  (verified for CS1 and CS2). The capture sequence sits immediately before the Pol III terminator.
- "Hairpin" designs = scaffold up to `…CAACUUG`, then `GCC` + CSrc + `GGCC` replacing the
  `AAA` of the loop, then the rest of the scaffold (verified for CS1 and CS2). The CSrc is
  displayed in the loop of a hairpin closed by GGCC/GGCC.
- The upstream Perturb-seq scaffold differs from the Chen 2013 F+E scaffold at one
  position: `GCUAAGCUGG` vs `GCTATGCTGG` (index 12, A vs T). This comparison was made
  against a since-retired shared scaffold constant, not a source document; which is the
  Addgene #85967 sequence was not checked against a primary source. 🔴
- The scaffold part of the sgRNA cDNA (top strand, between CS1 and the protospacer) is
  exactly revcomp of the scaffold up to `…GGUGC` (86 nt) — i.e. in the 3'-end design the bead
  primer copies the whole scaffold before reaching the spacer.

Lengths (computed from the segments, 20-nt protospacer):

| Product | Computed | Upstream says |
|---|---|---|
| ADT cDNA after Feature cDNA PCR | **145 bp** | 129 bp — **disagrees** |
| sgRNA cDNA after Feature cDNA PCR | 213 bp | ~210 bp — agrees |
| Final ADT library | 212 bp | 211 bp — the primary guide's N10 is one base longer than upstream's N9 |
| Final CRISPR library | 314 bp (311 with a 17-nt spacer) | ~314 bp — agrees |

## 4. Step by step

Reaction order, primers and conditions are given in the 10x Feature Barcode guides;
relationships between their printed oligos remain computed where marked 🟡.

1. **Stain cells** with TotalSeq-B-type antibodies (surface protein) and/or use cells
   expressing capture-sequence sgRNAs (CRISPR). 🟡
2. **GEM generation** on Chip B (v3) / GEM-X chip (v4); the bead dissolves, cell lyses. 🟢
3. **RT in the GEM** (MMLV-type RT, 53 °C 45 min, 85 °C 5 min in the GEX guide 🟢 for v3):
   - mRNA: primed by the dT primer → template switch onto the TSO (standard 10x 3').
   - Antibody oligo: its 3' CS1rc anneals to the bead CS1 primer, which extends over the
     DNA oligo to its 5' end (copying barcode, random 9-mers and the TruSeq Read 2
     handle). The antibody oligo's 3' end is assumed blocked. 🟡 (upstream's assumption)
   - sgRNA: the CSrc anneals to the CS1 or CS2 primer; the primer copies the scaffold and
     the protospacer to the 5' end of the RNA, adds non-templated C's, and template
     switches onto the TSO. 🟡
4. **cDNA amplification** with Feature cDNA Primers (mixture with the mRNA pair):
   - surface protein (PN-2000097): ADT Fwd (Read 1N side) + ADT Rev (TruSeq Read 2 side).
     The antibody arm is amplified **between the bead handle and the antibody oligo's own
     Read 2 handle** — the TSO end, if made, is outside the amplicon. 🟡 (computed from primer positions)
   - CRISPR (PN-2000096): sgRNA Fwd (Read 1N side) + partial TSO.
5. **Size split**: mRNA cDNA mainly > 1 kb, feature products ~144 / ~213 bp (sizes as
   computed in §3). 🟢 CG000185 Rev B step 2.3 (txt lines 3871–3999): add 0.6X SPRIselect,
   transfer and keep 80 µl supernatant (Cell Surface Protein DNA; 2.3B: 2.0X SPRIselect,
   elute 40 µl), keep the pellet for the 3' Gene Expression library (2.3A). Only 5 µl of the
   40 µl feature eluate enters Sample Index PCR (step 4.1).
6. **CRISPR only — Feature PCR** with Feature SI Primers 1: adds P5 + full Read 1N and
   swaps the TSO end for a TruSeq Read 2 end. 🟡
7. **Sample-index PCR** with Feature SI Primers 2 (P5 + Read 1N) and the Chromium i7
   Sample Index primer (P7 + i7 + Read 2[:21]). 🟢 CG000185 Rev B step 4.1 (txt
   4990–5060): Amp Mix + PN-2000099, 98 °C 45 s; 10 cycles of 98 °C 20 s / 54 °C 30 s /
   72 °C 20 s; 72 °C 1 min; then 1.2X SPRIselect (step 4.2). Surface-protein cDNA PCR
   (step 2.2, txt 3676–3830): Amp Mix + Feature cDNA Primers 2, 98 °C 3 min; 98 °C 15 s /
   63 °C 20 s / 72 °C 1 min for 11–13 total cycles by cell load. GEM-RT 53 °C 45 min,
   85 °C 5 min (txt 3255–3290), then Recovery Agent and Dynabeads MyOne SILANE cleanup (2.1). The gene-expression library is made
   separately by fragmentation, A-tailing and Read 2 adaptor ligation (the 3' GEX
   chemistry; not repeated here).

## 5. Final libraries — 🟡 (assembled from the oligos above)

Gene expression (v3, single index; for reference):

```
5'- P5 · TruSeq Read 1 · <cbc 16> · <umi 12> · dT30(VN) · <cDNA> · TruSeq Read 2' · <i7 8> · P7' -3'
```

Surface protein (antibody-derived), 212 bp:

```
5'- P5 · Nextera Read 1 (33) · <cbc 16> · <umi 12> · CS1 (22) · <N9> · <antibody bc 15> · <N10> · TruSeq Read 2' (34) · <i7 8> · P7' -3'
```

CRISPR (sgRNA, 3'-end CS design), ~314 bp:

```
5'- P5 · Nextera Read 1 (33) · <cbc 16> · <umi 12> · CS1 or CS2 (22) · scaffold' (86) · <protospacer' 17–20> · TSO' (30) · TruSeq Read 2' (34) · <i7 8> · P7' -3'
```

Here `'` means "as its reverse complement on this strand". In the hairpin design the scaffold
segment would be only the part 3' of the insertion. 🔴 (not drawn upstream).

## 6. Sequencing

🟢 from the GEX guides: Read 1 28 cycles (16-nt cell barcode + 12-nt UMI); v3: i7 8,
i5 0, Read 2 91; v4 (dual index): i7 10, i5 10, Read 2 90.
🟢 CG000185 Rev B step 5 (txt 5176–5330) gives the same 28/8/0/91 recommendation for
Cell Surface Protein libraries and footnotes a **minimum** Read 2 length of 25 bp. The
schematic acquires the recommended 91 cycles (earlier model used the 25-bp minimum);
91 cycles read through Capture Sequence 1 into the UMI and cell barcode (computed).

🟡 (upstream): the Illumina Read 1 primer mix contains both TruSeq and Nextera Read 1
primers, so mixed GEX + feature pools need no custom primer. Index read with
`illumina.INDEX1_PRIMER`. Read 2 = TruSeq Read 2 for all three library types:

- ADT: Read 2 bases 11–25 are the 15-nt antibody barcode (after the 10-nt random block). 🟢
- sgRNA: Read 2 starts with 30 nt of TSO complement, then the protospacer at ~31–50,
  then scaffold. 🟡 (consistent with the computed 30-nt TSO' segment)

## 7. Agreements and disagreements with the upstream page

- **Agree** 🟢: bead dT and CS1 primers, TSO, cDNA primers, i7 sample-index primer, read 1
  28 cycles — identical in CG000183.
- **Disagree**: upstream says the ADT cDNA is **129 bp**; the primary guide's segments
  sum to **145 bp** and its final library to 212 bp (upstream uses N9 where the guide has N10).
- **Disagree / incomplete**: upstream says v4 library structure is "exactly the same" as
  v3. CG000731 says the v4 bead carries **only Capture Sequence 1** (no CS2), and v4
  libraries are **dual-indexed** (10 + 10). The v4 feature libraries presumably follow the
  same pattern with a dual-index i5 primer; not in the sources. 🔴
- **Typo upstream**: the bottom strand of the final CRISPR library (and the sequencing panels
  that reuse it) ends "`-3'`" where it must be "`-5'`".
- **Confirmed by primary guides**: the CS2 sequence, antibody oligo layout and
  PN-200009x Feature cDNA and SI primer sequences printed above are in CG000185
  and CG000184, not merely in the upstream drawing. 🟢

## 8. Open questions

- 🔴 Whether the antibody oligo's 3' end is blocked (upstream assumes so) and whether the
  RT also template-switches off the ADT (irrelevant to the amplicon, but it is the
  difference between "TotalSeq-B" and "TotalSeq-A" behaviour).
- 🔴 v4: feature-library index primer (dual-index i5/i7) and translation file details.
- 🔴 Which exact scaffold Addgene #85967 carries (A/T at scaffold index 12, §3).

## 9. How this note was made (tool evaluation)

`tools/get_sources.py` had already fetched 90+ files. The useful chemistry sources were
the upstream page, two 10x **gene-expression** guides and the CG000185/CG000184 Feature
Barcode guides. Most of
the bibliography rows are CRISPR-vector background papers, whose large xlsx tables (one
36 MB) made `tools/scrape_primers.py` on the whole directory exceed two minutes;
`--find` checks were fast (≈ 18 s). All §2/§3 relationships were computed with `lib/`.

## 10. Bounded source pass 2026-10-17 (round breadth-first-06, Cell Surface Protein)

Read CG000185 Rev B (`scg_CG000185_…Rev_B.pdf.txt`; vendor PDF mirrored by the scg
repository, manifest `what` = vendor guide): stepwise overview 1150–1240 and 1340–1460,
labeling guidelines 1465–1510, GEM-RT 3255–3290, step 2.2–2.3 3676–3999, step 4.1–4.2
4990–5175, step 5 5176–5330, oligo appendix 5840–6114; CG000149 Rev D labeling overview
520–600 (Fc block, 30 min 4 °C, viability-dependent washes). Scraper hits all fall in the
appendix lines read. Model corrections: printed Feature cDNA Primers 2, Feature SI
Primers 2 and Chromium i7 primers declared with exact PCR geometry; amplified feature DNA
now carries the 27-nt Partial Read 1N; added post GEM-RT recovery, 2.0X supernatant
cleanup and 1.2X final cleanup; the 0.6X pellet is a stored gene-expression branch, not
waste; Read 2 acquisition 91 (minimum 25). Still open: whether the antibody oligo 3' end is
blocked (not stated in Rev B), the Rev A→Rev B delta, the supplied antibody barcode
assignments, and CG000183/GEX-guide reagent identities.

Show removal of the GEM oil phase and the separate SILANE cleanup. Carry only the selected 5 µl feature aliquot into indexing and retain the other 35 µl as stock. Chosen index and molecular species within the recovered fractions remain unresolved.

### Feature library QC and optional Gene Expression pooling

CG000185 Rev B §4.3 and the quantification appendix use the mean
fragment size from Bioanalyzer or TapeStation to interpret KAPA qPCR.
The two assayed aliquots remain separate from the retained Feature
Barcode library. The concentration estimate informs the chosen
contribution to the illustrated pool. The guide's sequencing section
allows this library to share a pool with a separately completed 3′
Gene Expression library with a distinct sample index. The earlier
stored GEX cDNA is not the finished GEX input. The exact contributions
and platform-specific loading concentration remain open.
