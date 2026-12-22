# UDA-seq — research notes

> **Evidence marking.** 🟢 from the source · 🟡 derived or inferred · 🔴 open
> source question. The construction model is `tools/chem.py`.

## Sources read

- 🟢 Wang et al. 2025, *Nature Methods*, DOI `10.1038/s41592-024-02586-y`, PMC12165859
  (PMC Cloud JATS `s41592-024-02586-y_PMC12165859.xml.txt`): Results "Theory and design of
  UDA-seq" (lines 149–155); Methods lines 321–399 (nuclei isolation, fixation, i7-only
  Tn5 transposome assembly, sc3′/sc5′ RNA UDA-seq, Multiome UDA-seq and its library
  construction); preprocessing paragraph on round-1/round-2 barcodes (lines 433, 445).
- 🟢 Supplementary Table 7 (`MOESM8`, sheets "primer summary", "Truseq-i5 index primer",
  "Nextera-i7 index primer").
- 🟢 [UDA-Multiome protocol v1](https://doi.org/10.17504/protocols.io.5qpvokd4xl4o/v1),
  steps 7, 11, 13, 15 and 17 (PDF text lines 275–290, 323–329, 354–360, 390–397 and
  422–429). It calls the well-indexing oligo P5 primer and the downstream oligo Partial P5.
- Not read (deferred): protocols.io ref. 62 (sc RNA UDA-seq,
  doi:10.17504/protocols.io.n2bvjne15gk5/v1), and the 3′ (PN-1000268), 5′ (PN-1000263),
  GEM-X 5′ v3 and VDJ user guides; Supplementary Information PDF (`MOESM1`, image-only text).

## Protocol boundary

🟢 UDA-seq is an indexing wrapper rather than one analyte-specific chemistry. Fixed cells or
nuclei are intentionally overloaded into standard 10x droplets and receive a droplet
(round-1) barcode, are released intact when the emulsion is broken, are mixed and
dispensed into 96-well plates, and receive a well-specific (round-2) index by PCR. The
cell barcode is the 10x barcode combined with the post-index (Methods lines 433, 445). The
authors demonstrate RNA–ATAC (Multiome), RNA–VDJ and RNA–CRISPR configurations. The page
draws the Multiome route, which the Methods describe end to end.

## Oligos (Supplementary Table 7, primer summary) 🟢

```
Truseq-i5 index primer (96)  AATGATACGGCGACCACCGAGATCT-[8-bp sample index]-ACACTCTTTCCCTACACGACGCTCTTCCGATCT
                             (each row ends ...CGCTCTTCCGATC-s-T: 3' phosphorothioate; first index GGTTTACT)
Nextare-i7 index primer (96) CAAGCAGAAGACGGCATACGAGAT-[8-bp sample index]-GTCTCGTGGGCTCGG   (first index CGCCGTTT)
P5 primer                    AATGATACGGCGACCACCGAGA
Partial TSO                  AAGCAGTGGTATCAACGCAGAG
Bio-Partial TSO              Bio-AAGCAGTGGTATCAACGCAGAG
P7 primer                    CAAGCAGAAGACGGCATACGAGAT
Tn5-top_ME                   [5Phos]CTGTCTCTTATACACATCT[3ddC]
Tn5-bottom_Read2N            GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG
```

🟡 (computed with `lib/`): the i5 primer is `illumina.P5[:25]` + index + `illumina.TRUSEQ_READ1`;
it lacks the `ACAC` that follows `GATCT` in the 29-nt P5 of standard dual-index adapters.
The i7 primer is `illumina.P7` + index + `nextera.S7`. Tn5-top_ME is `nextera.ME_RC` and
Tn5-bottom_Read2N is `nextera.S7 + nextera.ME`. Their complementary mosaic ends
establish the inferred cassette register and leave s7 on the longer strand.
The publication links the cassette to RNA-library tagmentation. The exact
[Multiome protocol v1](https://doi.org/10.17504/protocols.io.5qpvokd4xl4o/v1),
steps 16–17, confirms this use and names the Nextera P7-index primer.
The drawn transfer boundary localizes the printed s7–ME arm on one inferred
cDNA fragment. Pairing computes a conditional PCR contact on the copied
s7 interval. The native gap, opposite terminus and occupied Partial P5
contact remain open. The printed P5 primer is `illumina.P5[:22]` and
Partial TSO is `rt.SMART_HANDLE` without its 3′ T.

Published naming discrepancy (shown on the page): the Methods use "Partial P5",
"Partial TSO/IS", "Bio-Tso/ISPCR", "Tso/ISPCR" and "TN5_R2_index", whereas Table 7 prints
only "P5 primer", "Partial TSO", "Bio-Partial TSO" and "Tn5-bottom_Read2N".
The model uses the printed P5 in well indexing. It shows the same 22-base order as
an inferred candidate for the separately supplied Partial P5 in ATAC enrichment,
biotinylated cDNA enrichment, on-bead cDNA PCR, and RNA library index PCR.
Full-length matching gives one site at the P5 end of each representative final
library. This compatibility supports the candidate. The original order and
occupied sites on the native PCR inputs remain open.

## Multiome UDA-seq, step by step 🟢 (Methods lines 325–395)

1. Fix nuclei: formaldehyde 1% (cell lines) or 1.5% (tissue), RT 10 min; wash twice.
2. Tagment **before** loading: 5 µL nuclei + 7 µL ATAC buffer B + 3 µL ATAC enzyme B
   (10x PN-1000283), 37 °C 60 min. (Results line 155 also says nuclei are tagmented before
   loading in the Multiome case.)
3. Overload the Chromium Controller (Multiome kit); in-GEM RT and ligation 37 °C 45 min,
   25 °C 30 min. The native splint and TSO geometry remain unresolved.
4. Release: 125 µL recovery agent; remove the oil phase; add 120 µL PBS to the 80 µL aqueous
   phase; dispense 2 µL per well of a 96-well plate.
5. 1 µL proteinase K + 5 µL EB per well, 55 °C 10 min, 85 °C 5 min; Dynabeads SILANE
   purification, 10 µL EB.
6. Well-index PCR for both modalities: 15 µL NEBNext Ultra II Q5, 0.5 µM each Partial TSO/IS,
   Truseq-i5 index (well-unique), P5 primer and Nextera-i7 index (well-unique); 72 °C 5 min,
   98 °C 3 min, 7 × (98 °C 20 s, 63 °C 30 s, 72 °C 1 min), 72 °C 1 min. Allocate half of each indexed well
   to the plate pool. Combine the selected aliquots, then purify the pool with 1.6× XP
   beads and elute in 160 µL EB. The remaining halves stay outside this library route.
7. ATAC: 40 µL + KAPA HiFi, Partial P5 + P7 primer; 98 °C 45 s, 7–9 × (98 °C 20 s,
   67 °C 30 s, 72 °C 20 s), 72 °C 1 min; 0.5–1.4× XP; MGISeq-T7 PE100.
8. cDNA: 40 µL + KAPA, Partial P5 + Bio-Tso/ISPCR, 4–5 cycles; MyOne Streptavidin C1 capture
   (B&W buffer, RT 60 min); on-bead PCR with Partial P5 + Tso/ISPCR, 4–5 cycles; 0.6× XP.
9. RNA library: i7-only Tn5 = cassette annealed 1:1 at 10 µM (75 °C 15 min, 60/50/40 °C 10 min
   each, 25 °C 30 min), 14 µL cassette + 8 µL TruePrep Tagment Enzyme + 78 µL coupling buffer,
   30 °C 1 h. Tagment 50 ng cDNA, 55 °C 10 min; 0.8× XP; NEBNext Q5 with Partial P5 +
   Nextera-i7 index, 72 °C 5 min, 98 °C 45 s, 8–9 × (98 °C 20 s, 60 °C 30 s, 72 °C 1 min),
   72 °C 5 min; 0.6–0.8× XP; MGISeq-T7 PE150.

## Final libraries and reads 🟡

The open preparation follows the printed Truseq-i5 and retained ATAC
bead intervals through pooling, and shows the Bio-Tso/ISPCR-derived end
through bead capture. Each final PCR shows the representative indexed
product before its size selection. The native primer contacts and the
intervals outside these windows remain open as described below.

Derived from the Table 7 primers, the step order and the matching 10x kit guide.

The defining paper names Multiome bundle PN-1000283. Its linked
[Multiome procedure v1](https://doi.org/10.17504/protocols.io.5qpvokd4xl4o/v1),
steps 3.2–3.3, identifies gel beads PN-2000261. The 10x CG000338 Rev B
Appendix (p. 80) prints the ATAC bead oligo as P5–N16–CGCGTCTG and places
this spacer immediately before s5 in the ATAC library. The inferred UDA
precursor follows that barcode-bearing strand through the pre-PCR cleanup
and shows the separate RNA modality. The same kit guide prints the
ME′–S7′ interval on the opposite side of the final ATAC insert, consistent
with the S7 annealing arm in the published Nextera-i7 PCR primer
(Supplementary Table 7). The representative pre-PCR duplex therefore
shows inferred S5–ME and S7–ME on opposite transferred strands, with
the barcode added to the S5 side. The selected end pair and its placement
are an inference for this retained fragment. The short untransferred
strands and the occupied ligation splint remain open. The exact MGI
index-read mask remains unassigned.

- RNA: P5[:25] · well index (8, round 2, i5 position) · TruSeq Read 1 · 10x barcode (16) ·
  UMI (12) · poly(dT) · cDNA · ME′ · s7′ · sample i7 (8) · P7′.
- ATAC: P5 · 10x barcode (16) · CGCGTCTG · s5 · ME · gDNA · ME′ · s7′ · well index (8, round 2, i7
  position) · P7′.

So the round-2 well index sits in the i5 read for RNA and in the i7 read for ATAC. The
cell barcode is 10x barcode × post-index, and FASTQs were grouped by post-index (lines 433, 445).
Sequencing was on MGISeq-T7 (RNA PE150, ATAC PE100). 🔴 No Illumina-to-MGI conversion, read
primers or index-read lengths are given in the inspected text.

## Model history

- Before the 2026-10-17 bounded pass, the module came from shared helpers. It placed
  tagmentation *after* in-droplet RT and put both barcodes inside Read 1 of generic
  TruSeq/Nextera libraries. The pass replaced it with a local graph that follows the
  Methods order and the Table 7 primer positions.

## Open questions

- 🔴 The original downstream Partial P5 order could confirm the candidate.
  Final-library read sequence alone would not distinguish the alternative
  primer lengths that could have copied this P5 interval. MGI conversion
  and index-read lengths also remain open.
- 🔴 sc3′/sc5′ RNA, VDJ and CRISPR routes are not drawn; their step-by-step protocol is
  protocols.io ref 62 (not read). The sc RNA route uses the Truseq-i5 index + Partial TSO/IS
  well PCR (KAPA, 10–11 cycles) followed by the same i7-only Tn5 library (Methods 349–355).
- 🔴 ExoSAP-IT and direct-PCR purification alternatives for the RNA route (Methods 347).

## Fixed-nucleus recovery before tagmentation

The published fixation method pellets the nuclei after formaldehyde
treatment, removes the fixation supernatant, and washes the pellet twice
with PBS–BSA and RNase inhibitor. The washed pellet is resuspended in
chilled diluted nuclei buffer. The schematic tracks fixation supernatant
and wash liquids separately and uses the resuspended nuclei for
chromatin tagmentation. Molecular carryover from each wash remains
unassigned.


The cited UDA Multiome protocols.io v1 places Quenching Agent addition and mixing in steps 4.1–4.2, before GEM cleanup in step 5. The graph preserves the barcoded GEM state through the reaction stop and then opens the emulsion. Occupied RNA and barcode-ligation geometry remain open.

## Primer-site wording (2026-12-20)

🔴 10x CG000338 does not print its ATAC Tn5 adapter, the Multiome TSO or the gel-bead RNA oligo. The well-index PCR view therefore does not draw the opposite ATAC end or the cDNA primer sites. The Partial TSO / Bio-Partial TSO contacts rest only on the Table 7 primer sequence. Page text now says this instead of calling the sites unassigned. Next step: draw the standard Nextera Read 2N (S7–ME) end as inferred, following the 2026-12-20 standard-chemistry rule.
