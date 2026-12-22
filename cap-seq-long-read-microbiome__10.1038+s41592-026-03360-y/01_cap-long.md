# CAP-seq (long-read microbiome)

Mengzhen Li, Shiyan Li, Hengxin Liu et al. *Large-scale single-cell long-read genomics enables high-resolution microbiome profiling*. Nature Methods, 16 December 2026. [Version of record](https://doi.org/10.1038/s41592-026-03360-y)

CAP-seq profiles microbial communities by grouping genomic long reads by the cell from which they originated. Each cell is enclosed in a semi-permeable hydrogel capsule (CAP), a ~60 µm sphere with a dextran-rich core and a PEGDA shell. The shell retains double-stranded DNA above about 400 bp but lets enzymes, primers, dNTPs and buffers through. Lysis, genome amplification and tagmentation can therefore run on all capsules at once in bulk. A second droplet step pairs each capsule with a barcode bead, and linear amplification writes the bead's barcode onto that capsule's fragments. After the capsules are dissolved, a bulk PCR amplifies the barcoded fragments. Oxford Nanopore sequencing then reads them as long reads (article lines 95–126; Extended Data Fig. 1).

## Sources read

| Source | Locator | Used for |
|---|---|---|
| Article, version of record | `s41592-026-03360-y.pdf.txt`: main text lines 95–126, Methods lines 3011–3201, Data and Code availability lines 3364–3377 | Workflow, reagents, conditions, analysis |
| Extended Data Fig. 1 | Rendered PDF page 18 | Step order, including "5. Gap filling and Tn5 displacement" and the final fragment layout |
| Supplementary Table 1 | `41592_2026_3360_MOESM4_ESM.xlsx.txt`, sheet `Primers_&_sequences` | Oligos and the "Final read" layout |
| [CAP-seq protocol v1](https://doi.org/10.17504/protocols.io.yxmvm8rp6g3p/v1) | Steps 31–58 | Bench recipes; discrepancies noted below |
| [ABclonal RK20239 manual](https://img.abclonal.com/abclonal-manage/Datasheet/NGS/RK20239.pdf) | Section 6 "Library structure", Figure 1 (page 6) | Tn5 adapter arms; the N5xx index-primer structure |
| Deposited reads, NGDC PRJCA047574 | CRR2207647, CRR2205494 | The bulk PCR reverse-primer end and native-barcode remnants (see "Read evidence") |
| [Oxford Nanopore Chemistry Technical Document](https://nanoporetech.com/document/chemistry-technical-document#adapter-sequences) | CHTD_500_v1_revAV_24July2026, adapter sequences and native-barcode flanks (copy in `sources/oxford-nanopore-native-barcoding-v14/`) | Native Adapter, barcode flanks, NB01–NB24 |
| [Li et al., Adv Sci 2022](https://doi.org/10.1002/advs.202203652) (PMC9731718) | Full text and Supporting Information | Capsule predecessor; searched for an MDA primer, none named |
| [Du et al., Anal Chem 2025](https://doi.org/10.1021/acs.analchem.5c05488) (PMC12676518) | Methods, 16S CAP-seq workflow | Bead-pairing device; independently prints the same bead primer (`CTACACGACGCTCTTCCGATCT`-N7-`ACAG`-N7-`GTCA`-N7) and a 15-cycle Phusion program; MDA primer not named |

The Supplementary Information PDF (Notes 1–3) covers analysis only and contains no oligo or chemistry details. Li et al., Anal Chem 2024 (PECS-dPCR), also cited by protocol v1, has no open copy and was not read.

## Step-by-step protocol

Marks: 🟢 stated in a source · 🟡 inferred.

1. **Encapsulate the cells** 🟢. Cells in PBS are spiked into the dextran-rich inner phase at 600 cells per µl, giving ~5% capsule occupancy. A flow-focusing chip emulsifies the dextran and PEGDA phases in HFE-7500 with 2% surfactant. UV light (365 nm, 4 min) gels the PEGDA shell. The capsules are extracted from oil with 20% perfluorooctane and washed in DPBS with 0.1% Tween-20.
2. **Lyse the cells inside the capsules** 🟢. First lysozyme (1,800 U) and lysostaphin (20 U) with 1% Triton X-100 at 37 °C for 2 h. Then, after EDTA washes, proteinase K (1 mg) with 1% SDS at 55 °C for 30 min. The released genome stays in the capsule.
3. **Amplify the genomes by MDA** 🟢. Phi29 polymerase (Vazyme N106-02) and inorganic pyrophosphatase work at 30 °C for 2 h, and the reaction is stopped at 65 °C for 10 min. The initiating primer is not named in the article, protocol v1, Supplementary Table 1 or the lab's earlier capsule papers. The model assumes random hexamers 🟡, the usual MDA primer; the choice does not change the downstream chemistry.
4. **Tagment inside the capsules** 🟢. ABclonal Tag Enzyme 50 (RK20239) at 55 °C for 10 min. The capsules are then washed. Tn5 inserts the N7 arm (`GTCTCGTGGGCTCGG` + mosaic end) and the N5 arm (`TCGTCGGCAGCGTC` + mosaic end) at random. Fragments therefore end N7–N5, N7–N7 or N5–N5 🟡. Each transferred strand leaves a nine-base gap 🟡, as drawn in the T50 manual (page 6).
5. **Pair capsules with barcode beads** 🟢. A bead-pairing device (Extended Data Fig. 2b; Du et al. 2025) merges droplets so that each holds one capsule, one bead and the linear amplification mix. The mix contains Phusion, Deep Vent, ET-SSB, DTT, PCR stabilizer and dNTPs. DTT dissolves the polyacrylamide bead (PercentBio RRF0991), releasing single-stranded primers. Each primer reads `CTACACGACGCTCTTCCGATCT` (PCR handle) · `NNNNNNN` · `ACAG` · `NNNNNNN` · `GTCA` · `NNNNNNN` · `GTCTCGTGGGCTCGG` (N7 handle).
6. **Fill the gaps and displace Tn5** 🟢 (Extended Data Fig. 1 step 5). The Methods program starts with 72 °C for 5 min before the first denaturation. The exact molecular ends after filling are 🟡: each recessed 3′ end extends through the gap and copies the opposite mosaic end and adapter handle. Deep Vent is strand-displacing.
7. **Linear amplification writes the barcode** 🟢 (Extended Data Fig. 1 step 6). 98 °C for 3 min, then 15 cycles of 98 °C 10 s, 60 °C 30 s and 72 °C 5 min, under QX200 oil. The bead primer's 3′ N7 handle anneals to the copied N7 complement 🟡 and extends to the fragment's far end. For an N7–N5 fragment, the product reads PCR handle · cell barcode · N7 arm · genomic DNA · N5-arm complement, which is the workbook's "Final read" row. Only the bead primer is present, so N7–N5 copies grow linearly. N7–N7 fragments can receive a bead primer at both ends 🟡 (see "Read evidence").
8. **Dissolve the capsules** 🟢. The droplets are broken with perfluorooctane and washed in TE with 0.1% Tween-20. 20 µl of packed capsules (~9,000 cells) are dissolved in 40 µl 0.8 M NaOH at 55 °C for 10 min and neutralized with 40 µl 0.8 M acetic acid. The DNA is purified with AMPure XP into 15 µl water.
9. **Bulk PCR** 🟢. 15 µl product, 25 µl KAPA HiFi HotStart ReadyMix, 5 µl of each primer. 98 °C for 3 min, then 16 cycles of 98 °C 10 s, 60 °C 30 s and 72 °C 5 min. Protocol v1 adds a final 72 °C for 5 min. The products are bead-purified and checked on a Bioanalyzer (expected ~1–3 kb, Extended Data Fig. 1).
   - The forward primer is `CTACACGACGCTCTTCCGATCT` 🟢.
   - The reverse primer is printed as `TCGTCGGCAGCGTC` 🟢. The reads show that the primer used also carried P5 and an i5 index 🟡 (see the discrepancy below).
10. **Prepare and run the Nanopore library** 🟢. Ligation Sequencing Kit V14 (SQK-LSK114) with Native Barcoding Kit 24 V14 (SQK-NBD114.24), per the manufacturer's generic protocol link. Sequenced on a GridION Mk1 with a P2 Solo, using a PromethION flow cell (FLO-PRO114M). Adapter and barcode-flank sequences are from the Oxford Nanopore Chemistry Technical Document 🟢; the ligation itself is drawn on the [native-barcoding page](../oxford-nanopore-native-barcoding-v14/native-barcoding-v14.html). Which native barcode each library received is not reported and does not matter for the method.
11. **Analysis** 🟢. Dorado 0.8.3 in sup mode, then NanoFilt filtering at Q ≥ 15 and 20–60,000 bases. The authors locate `GTCTCGTGGGCTCGG` with a local alignment (score ≥ 26) and validate the adjacent barcodes against a whitelist. They trim adapters with Cutadapt and split reads per cell with BBMap demuxbyname. The whitelist, 3 pools of 96 seven-base barcodes (`barcode_seq.xlsx`), is in the authors' [GitHub repository](https://github.com/Liulab2023/CAP-seq) named under Code availability.

## Oligos and reported read structure

Supplementary Table 1, sheet `Primers_&_sequences`, prints these sequences without modification annotations:

| Entry | Sequence or structure |
|---|---|
| Tn5 ME and adaptor N7 | `GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG` |
| Tn5 ME and adaptor N5 | `CTGTCTCTTATACACATCTGACGCTGCCGACGA` (read orientation) |
| Bulk PCR forward primer | `CTACACGACGCTCTTCCGATCT` |
| Bulk PCR reverse primer | `TCGTCGGCAGCGTC` |
| Barcode-bead oligo | `CTACACGACGCTCTTCCGATCT` · `NNNNNNN` · `ACAG` · `NNNNNNN` · `GTCA` · `NNNNNNN` · `GTCTCGTGGGCTCGG` |

The **Final read** row reads 5′→3′: PCR handle · 29-base cell barcode (three 7-base blocks with linkers `ACAG` and `GTCA`) · N7 arm · genomic fragment · N5 arm. The N7 arm is the 15-base handle plus the 19-base mosaic end `AGATGTGTATAAGAGACAG`. The reverse complement of the reverse primer, `GACGCTGCCGACGA`, is the last 14 bases of the N5 arm.

## Read evidence

The procedural sources the article cites for library construction were reviewed alongside the reads: the Methods, protocol v1, Supplementary Table 1 and the T50 manual. The Oxford Nanopore link points to a generic product page; adapter and barcode sequences were taken from the Chemistry Technical Document instead.

**Runs and basecalls.**
- CRR2207647 (FMT-1 before FMT, run 1): median Q 18.3.
- CRR2205494 (five-pool replicate 1): median Q 8.7.
- The FASTQ headers name `dna_r10.4.1_e8.2_400bps_sup@v4.3.0`, but the mock-community deposit is far below the Q15 filter that the analysis section describes.

**Method.** Python regex fuzzy search in the outward-oriented first and last 250 bases of each read, using the first 3,000–6,000 reads of each run.

**The reverse-primer end.** In CRR2207647, 3,244 of 3,470 ends carrying `TCGTCGGCAGCGTC` + mosaic end also carry, directly upstream, `AATGATACGGCGACCACCGAGATCTACAC` (P5) and an eight-base index.
- The index is `CTAAGCCT` in 3,070 of those ends. CRR2205494 shows `TAGATCGC` in the same place.
- This is the N5xx structure printed in RK20239 section 6: `AATGATACGGCGACCACCGAGATCTACAC` (i5-index) `TCGTCGGCAGCGTC…`.
- The Tn5 arms and the bead primer carry no P5, so only the bulk PCR reverse primer can add it 🟡.

**The forward end.** The Nanopore adapter (`…CCTGTACTTCGTTCAGTTACGTATTGCT`) abuts the 22-base handle directly. The full TruSeq Read 1 sequence appears upstream in 0 of 1,761 handle ends, so the forward primer is the published 22-mer 🟢. Basecalling trimmed the native barcode from almost every read. In the first 5,000 reads of each run, 119 of 4,612 adapter ends in CRR2207647 still held a native barcode within 60 bases of the adapter (NB15 66, NB17 39, NB16 14; up to 3 edits), and 0 of 505 in CRR2205494. Several barcodes in one run suggest a shared flow cell; the residue is trimming misses.

**Read-end classes** in 4,418 CRR2207647 reads of at least 600 bases:

| Ends | Share | Interpretation 🟡 |
|---|---|---|
| Cell-barcode handle and P5 | 43.8% | The intended N7–N5 product |
| P5 at both ends | 28.7% | N5–N5 fragments, amplified by the reverse primer alone |
| P5 at one end only | 14.9% | Truncated or unrecognized other end |
| Cell-barcode handle at one end only | 6.6% | Truncated or unrecognized other end |
| Cell-barcode handle at both ends | 4.8% | N7–N7 fragments primed by bead primers at both ends |
| Neither | 1.2% | — |

**About half of the reads carry no cell barcode 🟡.** bascet `li2026` gives 3,959,096 of 8,728,865 CRR2207647 reads (45.4%) a cell barcode, with 0.004–0.009% false calls against decoy barcodes. In a 1M-read sample, 47% of reads have no barcode cassette at all; 81% of those have P5 at one or both ends and no PCR handle. Reads that physically carry a cassette are recovered at about 93%. The rest fail on damaged cassettes, conflicting ends or inserts under 300 bp.

The cause is the library design, not sequencing errors:
- Tn5 loaded with mixed N7 and N5 adapters gives N7–N5, N7–N7 and N5–N5 fragments in about 50/25/25%.
- The 15 linear cycles with the bead primer copy only N7 ends.
- The bulk PCR reverse primer anneals at both ends of an N5–N5 fragment and amplifies it exponentially for all 16 cycles without any bead primer. These products carry no cell barcode.
- The identical ~70-base ends of an N5–N5 fragment can fold into a panhandle that suppresses PCR, but only for short fragments. The P5-at-both-ends share of (P5 both ends + barcode and P5) grows with read length:

| Read length | P5 at both ends |
|---|---|
| < 0.5 kb | 21% |
| 0.5–1 kb | 15% |
| 1–2 kb | 39% |
| 2–4 kb | 66% |
| > 4 kb | 76% |

Median read length is 1,732 bases for P5-at-both-ends reads and 1,193 for barcode-and-P5 reads. Size selection for long reads therefore enriches the unbarcoded product, and relying on semi-suppressive PCR alone would not fix it at these lengths. Loading Tn5 with N7 adapters only, or pulling down bead-primer products (for example a biotinylated bead primer) before the bulk PCR, would. The mock-community runs are too low in quality (median Q 8.7) to separate these classes cleanly; 10–20% of their reads get a barcode.

The cell-barcode handle usually starts within the first 50 bases of a read end, occasionally up to ~150. Insertions and deletions inside the barcode blocks are common, so barcode extraction should align the whole cassette rather than cut fixed positions. bascet's `li2026` chemistry handles this.

## Source discrepancies and open questions

- **Bulk PCR reverse primer.** Supplementary Table 1 and Extended Data Fig. 1 give only `TCGTCGGCAGCGTC`, but the reads show P5 + i5 + `TCGTCGGCAGCGTC`. The model uses an N5xx-format primer with the published 14 bases at its 3′ end; that 3′ part is shown as published, and P5 and i5 are marked inferred. The exact orders and the i5 set are unpublished; which index a library used does not change the method. The observed indexes are `CTAAGCCT` and `TAGATCGC`.
- **MDA mix.** The article prints 20 mM dNTP and 2× buffer. Protocol v1 step 32 prints 2 mM dNTP and names a 10× buffer stock without a volume. The initiating primer is unnamed; random hexamers are assumed 🟡.
- **Flow cell.** The article gives FLO-PRO114M; protocol v1 step 58 gives FLO-MIN114. The P2 Solo takes PromethION flow cells, so the model follows the article.
- **Native-barcode ends.** The kit revision used is not given; sequences follow the current Chemistry Technical Document (rev AV). The junction register between barcode flank and amplicon is inferred, as on the native-barcoding page.
- **Delegated methods still unread.** The bead manufacturing reference (ref. 39, Sci Rep 2021) and the Vazyme N106 packaging are listed in the source review. Neither affects the modelled sequences.

The [bioRxiv v3 review](02_biorxiv-v3.md) records the historical preparation. See the [retrieval manifest](ref/MANIFEST.md) for the journal sources and `catalogue/source_reviews/` for the review record.
