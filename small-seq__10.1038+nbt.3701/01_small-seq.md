# Small-seq — single-cell small-RNA sequencing

> **Evidence marking.** 🟢 verbatim from the source · 🟡 derived or inferred · 🔴 not
> published · ✅ computed and asserted in `tools/selftest.py`.

**Small-seq** — Hagemann-Jensen M, Abdullayev I, Sandberg R, Faridani OR. "Small-seq for
single-cell small-RNA sequencing." *Nat Protoc* 2018;**13**(10):2407–2424.
doi:[10.1038/s41596-018-0049-y](https://doi.org/10.1038/s41596-018-0049-y)

Original method: Faridani OR *et al.* "Single-cell sequencing of the small-RNA
transcriptome." *Nat Biotechnol* 2016;**34**(12):1264–1266.
Pipeline: <https://github.com/eyay/smallseq>.

Sources read: the detailed protocol text and its Supplementary Table 1
(`41596_2018_49_MOESM1_ESM.pdf`, fetched by `tools/get_sources.py`; source files remain
gitignored). The supplement prints all 192 full SRX index primers. Illumina's
[TruSeq Small RNA adapter-sequences document](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/TruSeq-SmallRNA.htm)
confirms the stock RA5 body and RA3; the 2016 paper's archived analysis pipeline
confirms RA3 trimming and removal of the UMI plus `CA` from read starts.

---

## 1. Why this protocol is in the repo

Every other protocol here is a TruSeq-DNA or Nextera library with a different front end.
Small-seq is not. It brings four pieces of vocabulary the repo did not have:

| | New thing | Where else it turns up |
|---|---|---|
| 1 | **TruSeq *Small RNA* adapters** (RA5 / RA3) instead of the TruSeq DNA adapter | every small-RNA kit; the read-1 landing site is a different sequence entirely |
| 2 | **Sequential ligation** — 3' adapter, then destroy the leftovers, then 5' adapter | NEBNext Small RNA, QIAseq miRNA, CLIP/iCLIP variants |
| 3 | **A UMI in the 5' adapter**, ligated on, and the *first* thing sequenced | contrast SMART-seq3 (UMI in a TSO) and CRISPR-MIP (UMI on a probe) |
| 4 | **A masking oligonucleotide** — rRNA depletion by occupying an end, not by pulldown | any ligation protocol with one dominant unwanted species |

No polymerase is involved in attaching either adapter. There is no tagmentation, no
template switching, no oligo-dT, and no rGrGrG tail — all asserted ✅.

## 2. Oligos

🟢 The first five are verbatim from *Reagent setup* (p. 2414), which states: *"All oligonucleotides
are listed in the 5′ to 3′ direction."* Line-wrap spaces in the extracted text are closed
up; nothing else is changed. SR001 is the representative full index primer from
Supplementary Table 1; the other 191 change the eight-base index window.

```
RA5   5'- NH2-rGrUrUrCrArGrArGrUrUrCrUrArCrArGrUrCrCrGrArCrGrArUrC rHrHrHrHrHrHrHrH rCrA -3'
RA3   5'- rApp TGGAATTCTCGGGTGCCAAGG ddC -3'
RTP   5'- biotin CCTTGGCACCCGAGAATTCC rA -3'
RP1   5'- AATGATACGGCGACCACCGAGATCTACAC GTTCAGAGTTCTACAGTCCGA -3'
SR001 5'- CAAGCAGAAGACGGCATACGAGAT TTCGTGAT GTGACTGGAGTT CCTTGGCACCCGAGAATTCCA -3'

mask  5'- ATCGGCAAGCGACGCTCAGACAGGCGTAGCCCCGGGAGGAACCCGGGGCCGCAAGTGCGTTCGAAGTGTCGATGAT biotin -3'
```

Lengths ✅: RA5 26 nt of adapter + 8 UMI + 2 linker = **36 nt**; RA3 **21 nt**;
RTP **21 nt**; RP1 **50 nt**; SR001 **66 nt**; mask **76 nt**.

### The four of them interlock exactly

✅ All four relationships are computed, not quoted:

- **`RTP == revcomp(RA3)`**, base for base. That is not a coincidence, it is the
  mechanism of step 3: RTP anneals to leftover RA3 to make a blunt 21-bp duplex, which is
  what lambda exonuclease wants.
- **`RP1 == P5 + RA5[:21]`**, where `P5` is the canonical flow-cell sequence from
  `lib/illumina.py` (a vendor document, not this paper). So RP1 is the small-RNA P5 arm:
  29 nt of P5 welded to the first 21 nt of the 5' adapter.
- **RP1 stops 5 nt short of RA5's 3' end.** The missing five are `CGATC`. This matters —
  see [`02_sequencing_primer.md`](02_sequencing_primer.md).
- **RA3 begins `TGG`**, which is why the pipeline's precursor filter is called
  `remove_reads_with_genomic_TGG.py` 🟡 — reads from longer RNAs whose *genomic* sequence
  happens to continue `TGG…` get falsely trimmed into "small RNAs".

### Modifications, and what each is for

| Oligo | Modification | Purpose |
|---|---|---|
| RA5 | 5'-NH₂ (aminolink C6) | 🟢 blocks the 5' end, so RA5 cannot be a ligation *acceptor* — no 5'-adapter concatemers |
| RA5 | 3'-OH, all-RNA | 🟢 T4 RNA ligase 1 substrate |
| RA3 | 5'-rApp (**chemically** pre-adenylated) | 🟢 carries its own activation, so no ATP is needed; 🟢 "Enzymatic adenylation of the oligo after synthesis may reduce the efficiency" |
| RA3 | 3'-ddC | 🟢 blocked, cannot extend or ligate onward |
| RTP | 5'-biotin | 🟢 "protects it against the exonuclease" |
| RTP | 3'-terminal rA | 🟢 stated; no reason given 🔴 |
| mask | 3'-biotin | 🟢 "to block its end from undergoing extension" |

### Temperatures that fall out of the sequences

✅ Nearest-neighbour Tm (SantaLucia 1998, `lib/chemdraw.tm`, 0.5 µM / 50 mM Na⁺):

| Duplex | Tm | Published temperature it explains |
|---|---|---|
| RTP · RA3 (21 bp) | **59.8 °C** | 🟢 PCR 1 anneals at **60 °C** — within 0.2 °C |
| RP1 full length (50 nt) | 71.5 °C | 🟢 PCR 2 anneals at **67 °C**, below it |
| RP1's 21-nt annealing foot | 54.0 °C | the first cycle of PCR 1 is the hard one; after that RP1 binds full-length |
| masking oligo (76 nt) | 82.9 °C | 🟢 lysis is **20 min at 72 °C** — the mask stays annealed throughout |

🟡 This is the cleanest internal consistency in the paper: in PCR 1 the reverse primer is
the *leftover RT primer*, a bare 21-mer, and the annealing temperature is its Tm. In PCR 2
both primers carry full-length tails, and the annealing temperature goes up 7 °C.

## 3. The masking oligonucleotide

🟢 *"interference from the highly abundant 5.8S ribosomal RNA (rRNA) is avoided by using a
masking oligonucleotide that targets the 3′ end of the rRNA molecule"*, and 🟢 it *"binds
to the 3′ end of the highly abundant 5.8S rRNA, preventing ligation of the 3′ adapter to
these (interfering) rRNA molecules."*

The mechanism is subtractive by *omission*: an rRNA whose 3' end is inside a 76-bp duplex
cannot accept RA3, and without RA3 there is no RT primer site, so it never enters the
library. Nothing is pulled down and nothing is destroyed. 🟢 The authors attribute the
method's sensitivity to exactly this: *"probably achieved by the use of oligonucleotide
masking of rRNA instead of commonly used rRNA pulldown removal strategies."*

✅ What the mask must be annealing to — its reverse complement, 76 nt:

```
ATCATCGACACTTCGAACGCACTTGCGGCCCCGGGTTCCTCCCGGGGCTACGCCTGTCTGAGCGTCGCTTGCCGAT
```

🔴 **The paper never prints the rRNA.** Checking this base-by-base needs a 5.8S reference
sequence, which is *data* and so does not live in this repo (README, *Data policy*). It is
recorded above so the next person can BLAST it rather than retype it. ✅ The mask covers
about half of a 156-nt 5.8S, and ✅ it is not an Illumina sequence in disguise.

🟢 Two scope limits, both stated: *"The current rRNA-masking oligonucleotide is designed
for human and mouse cells"*; and *"no other rRNA species appeared in substantial amounts in
the final library, so we did not design any additional masking oligos for them."*

🟢 Omitting the mask is also the positive control for a cell having been deposited: a peak
appears at **270–290 bp** in cell-containing wells. See §6 — that number is reproduced by
the segment arithmetic.

## 4. Steps

| # | Paper steps | What happens | Note |
|---|---|---|---|
| 1 | 1–7 | FACS one cell into 3 µl lysis buffer: 0.13% Triton X-100, RNase inhibitor, **2 µM masking oligo** | 🟢 plate storable at −80 °C for 6 months |
| 2 | 8–9 | **72 °C, 20 min** | 🟢 lyses, unfolds RNA, anneals the mask; ruptures the nucleus too (snoRNAs are recovered) |
| 3 | 10–12 | **3' ligation**: RA3, **T4 RNA ligase 2 truncated KQ**, 8% PEG8000, 30 °C 6 h → 4 °C ≥10 h | 🟢 no ATP, so RNA–RNA ligation is impossible; 🟢 works through 2′-O-methyl 3' ends (piRNAs, plant miRNAs) |
| 4 | 13–15 | **Digestion of unligated RA3**: 5′-deadenylase then **lambda exonuclease**, with RTP added | 🟢 deadenylase converts 5'-rApp → 5'-P; RTP anneals; exonuclease eats the phosphorylated strand; RTP's biotin protects it |
| 5 | 16–18 | **5' ligation**: RA5, **T4 RNA ligase 1 + ATP**, 37 °C 1 h | 🟢 needs a 5'-phosphate, which capped mRNA lacks — so mRNA is excluded by chemistry |
| 6 | 19–21 | **RT**: SuperScript II, 42 °C 1 h, in **Taq buffer** | 🟢 Taq buffer because carried-over MgCl₂ is already in excess; RTP was added back at step 4 |
| 7 | 22–24 | **PCR 1**: RP1 only + leftover RTP as reverse primer, 13 cycles, anneal **60 °C** | ✅ = Tm(RTP) |
| 8 | 25–31 | **PCR 2**: RP1 + one **SRX** index primer per well, 13 cycles, anneal **67 °C** | 🟢 1 µl of PCR 1 as template |
| 9 | 32–35 | Pool, purify, optional size selection (Pippin **130–160 bp**, or 10% TBE gel cut **120–200 bp**) | 🟢 target **145–155 bp** |
| 10 | 36–38 | Sequence, **single read ≥51 bp** | see [`02_sequencing_primer.md`](02_sequencing_primer.md) |

The ordering of §4 steps 3–5 *is* the protocol. 🟢 *"If this procedure is not implemented,
the adapter dimer fraction will dominate the sequence reads."* Shared write-up:
[`../ref/concepts/small-rna-ligation.md`](../ref/concepts/small-rna-ligation.md).

## 5. The UMI

🟢 *"we introduced a custom-designed unique molecule identifier (UMI) into the 5′ adapter"*.

- 🟢 **8 positions, each `rH` = rA, rU or rC.** Not `N`: *"The H mix was chosen over the
  'N' mix … because it results in less unwanted primer annealing."* ✅ 3⁸ = **6,561**
  UMIs, the paper's own number — against 4⁸ = 65,536 for an 8-mer N.
- 🟢 Followed by **`rCrA`**, which *"serves as a linker between the small RNA insert and
  the UMI."*
- 🟢 **"Sequencing starts from the UMI"**, so it is read before any biology: ✅ offset
  **55** in the final library, immediately after P5 + RA5.
- 🟢 Trim 8 + 2 = **10 nt** before mapping; ✅ a 51-bp read leaves 41, and the paper's own
  worked example of a 76-bp read leaves 66. Both reproduced.
- 🟢 Deduplication uses the **adjacency method** (UMI-tools), requiring Hamming ≥ 2.

🟡 **Where the UMI sits is the whole design.** In SMART-seq3 the UMI rides on a TSO and
only labels molecules that template-switched. Here it is ligated onto *every* molecule that
got a 5' adapter, and is read first — so every read carries a count. The cost is that a
UMI placed before the insert cannot distinguish molecules by position: counting depends on
🟢 *"reads that have exactly the same sequence and length"* plus the UMI.

🟡 6,561 is small. The paper calls it *"in principle, high enough to count all the
molecules transcribed from a single locus"*; for an abundant miRNA in a single cell that is
an assumption, not a result, and saturation would bias counts downward — exactly the
failure mode addressed by lineage-UMI collision models.

## 6. Final library, and where the sizes come from

```
5'- P5 · RA5 · [8-nt UMI] · CA · small RNA · RA3 · revcomp(SRX common) · [8-bp i7] · revcomp(P7) -3'
```

✅ Published left arm, base for base, 86 bp:

```
AATGATACGGCGACCACCGAGATCTACAC GTTCAGAGTTCTACAGTCCGACGATC HHHHHHHH CA … TGGAATTCTCGGGTGCCAAGG
```

🟢 **The right arm is published.** SR001 is
`P7 + TTCGTGAT + GTGACTGGAGTT + RTP`; the supplement separately reports the index-read
barcode `ATCACGAA`, the reverse complement of the eight bases inside the ordered primer.
Its RTP foot anneals over RA3, so the newly copied arm is P7 + index + the 12-nt common
linker.

The exact sequence can be independently checked against two published size observations:

| Observation | Published | Implied right arm |
|---|---|---|
| miRNA cut window, insert ≈ 22 nt | 🟢 145–155 bp | 37–47 nt |
| 5.8S peak with the mask omitted, insert ≈ 156 nt | 🟢 270–290 bp | 28–48 nt |

✅ The windows overlap (they did not have to): **37–47 nt**. The printed arm is P7 (24) +
index (8) + common linker (12) = **44 nt**, inside both:

| Insert | Library | Published check |
|---|---|---|
| 0 (adapter dimer) | **130 bp** | — |
| 18 nt (shortest analysed) | 148 bp | — |
| 22 nt (typical miRNA) | **152 bp** | 🟢 cut target 145–155 bp ✅ |
| 40 nt (longest "small RNA") | 170 bp | 🟢 profile 100–300 bp ✅ |
| 156 nt (5.8S, mask omitted) | **286 bp** | 🟢 peak 270–290 bp ✅ |

🟡 **And this explains the paper's own complaint.** It lists as a limitation 🟢 *"the
abundance of adapter dimers in the sequencing reads, despite the effects of the digestion
step"*. The dimer is **130 bp** and the Pippin window 🟢 *starts* at 130 bp; the gel cut
🟢 120–200 bp contains it outright. The shortest real library is only **18 bp** away. On a
3% agarose cassette that separation is not achievable, so size selection can *reduce*
dimers but never remove them — which is exactly what the paper reports.

## 7. What this chemistry cannot do

- 🟢 **Ligation bias at both ends.** *"Small-seq is, however, biased toward certain sequence
  compositions at the ends of small RNAs"* — intrinsic to ligation; the random UMI
  *"may reduce the bias at one end."*
- 🟢 **It captures degradation products**, *"specifically those from tumors and primary
  cells"*, which map and annotate like genuine small RNAs.
- 🟢 **It captures contaminants from the enzymes**, so a no-cell control is mandatory and
  its Bioanalyzer trace *"looked almost identical"* to a single cell's.
- 🟢 **Plate scale only**: 192 samples per index set, one cell per well. The authors name
  the fix themselves — *"adapt dual-sample indexing and nano-well plates"*.
- 🟢 **Sensitivity**: *"40% of the miRNA genes detected in 1 μg of RNA can be detected in
  single cells"*, at 🟢 1–2 M reads per cell.

## 8. Unresolved

1. 🟡 **The loaded Read 1 oligo is not identified in the current declaration.**
   The page uses a derived entry-site query. Manufacturer instructions and cited
   linked sources are still being checked; no source-absence conclusion is accepted.
   See [`02_sequencing_primer.md`](02_sequencing_primer.md).
2. 🟡 **The mask's genomic target is not independently verified here.** Its reverse
   complement is recorded in §3; checking the target requires a reference sequence.
   This is a model verification gap, not a confirmed missing-source claim.
3. 🔴 **Why RTP's 3'-terminal base is a ribonucleotide (rA)** is stated but not explained.
   🟡 A 3'-rA is a plausible RNase-H2 / cleavable handle, but the paper does not say so and
   nothing downstream uses it.
4. 🟡 **5.8S is taken as 156 nt** to do the size arithmetic. The paper does not give a
   length. 150–160 all land inside the published 270–290 bp window, so nothing in §6
   depends on the exact figure.

## Source recovery and version scope (2026-10-16)

The recovered original 2016 Online Methods uses six-base RPI indexes and 43- or
51-base single reads. This schematic models the later 2018 detailed protocol,
whose Reagent setup and Supplementary Table 1 specify eight-base SRX indexes and
whose Step 38 recommends at least 51 bases. These are published versions, not a
publication discrepancy. The full 2018 original was already present as an ignored
manual PDF; earlier audit statements that it was unavailable were repository
source-discovery errors. Its oligos and reaction order have now been read in the
source bundle. Instrument-specific loaded-primer identity remains outside the
model evidence; no unpublished-information claim is accepted.

## Bounded pass 2026-10-17 (round breadth-first-18)

🟢 Re-read the 2016 Online Methods (`download.pdf.txt` lines 810–885) and Supplementary
Table 2 (`nbt.3701_..._MOESM4_ESM.pdf.txt` lines 6060–6331), and compared them with the
2018 Reagent setup (lines 642–684), Steps 10–16 (lines 817–960) and Steps 36–38
(lines 1280–1292). The 2016 3′ adapter, 5′ adapter, RT primer, 5.8S mask and RP1 bases and
modifications equal the 2018 Reagent setup, except that 2016 writes the mask's 3′ label as
`-TEG-biotin`. The 2016 index family is 48 `INDEX-RPI` primers
(`CAAGCAGAAGACGGCATACGAGAT`-6-nt index-`GTGACTGGAGTTCCTTGGCACCCGAGAATTCCA`), which share
the 2018 SRX common link and RTP foot. The 2016 Methods pool the PCR products and purify
them with a Zymo DNA Clean & Concentrator-5 column; they describe no size selection. These
are published-version differences, not source discrepancies.

🟡 Step 38 asks for "a single read of 51 bp or longer." The model uses the 51-cycle
minimum. Supplementary Table 1 gives the physical eight-base SRX barcodes. Step 37
refers instrument operation to the manufacturer's protocol, so the acquisition and
cycle counts of index reads remain unassigned for this implementation.


## Single-strand adapter geometry

The 2016 Online Methods and Supplementary Table 2 specify the adapter
order and modifications. The 2018 detailed protocol's adapter-ligation
section and steps 10–18 specify the reactive ends. The graph and page
share the same single-strand views. RA3 supplies the preadenylated 5′ end
for the first join to accessible RNA 3′ hydroxyl. RA5 contributes its
3′ hydroxyl to the second join, on RA3-ligated molecules with an RNA 5′
phosphate. Both products carry a marked bond, and the RA5 product retains
the UMI. The view selects the ligatable strand and its ends.

The 2016 Online Methods pool the indexed PCR products and purify the pool
on a Zymo DNA Clean & Concentrator-5 column. The modeled 2018 detailed
route specifies the 1 µL per-well transfer in Step 32 and offers the same
column in Step 32A. The graph follows one tagged well's aliquot into the
combined pool, preserves its well remainder, and carries the column eluate
to the 2018 optional size-selection stage. [2016 article](https://doi.org/10.1038/nbt.3701) · [2018 detailed protocol](https://doi.org/10.1038/s41596-018-0049-y)

The modeled Zymo cleanup follows the detailed protocol’s Step 32A. The PCR pool enters binding buffer before column loading and centrifugation. Two washes precede elution into TE or water, and the recovered eluate supplies the analytical aliquot. [Hagemann-Jensen et al., Step 32A](https://doi.org/10.1038/s41596-018-0049-y).


Hagemann-Jensen et al., Small-seq detailed protocol, steps 19–24. The graph derives the RTP-primed first strand from the ligated RNA and starts PCR1 with the RP1 copy on the RA5-derived contact. The computed daughter must match the pre-index amplicon.


The RTP input retains the published 5′ biotin and terminal-rA description
while the graph uses its base sequence for the contact and first-copy check.
The representative SR001 primer carries a structured index feature; the
library shows the reverse complement of the ordered index with that same
feature.
