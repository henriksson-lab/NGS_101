# Dissecting Immune Circuits by Linking CRISPR-Pooled Screens with Single-Cell RNA-Seq

Defining DOI: https://doi.org/10.1016/j.cell.2016.11.039

> **Evidence marking.** 🟢 verbatim from the source · 🟡 derived or inferred · 🔴 not
> published. The scg_lib_structs page is not used as a source.

## Sources read

| Source | Locator | Sections | Use |
|---|---|---|---|
| Defining article (version of record) | Jaitin et al., Cell 167:1883–1896.e1–e7 (2016); institutional `CELL2016.pdf` (Hubrecht copy; printed title, DOI and pagination checked) | STAR Methods: UGI cloning pp. e2–e3 (text 2510–2540), CRISP-seq library preparation p. e4 (2603–2640), Sequencing and UGI-seq low-level processing p. e5 (2643–2663), Data availability (2791–2794) | UGI cassette, all UGI-seq oligos, branch split, read processing |
| Defining article supplementary tables | Cell publisher Tables S1–S5 (`1-s2.0-S0092867416316117-mmc1…5.xlsx`, ars.els-cdn.com, PII S0092867416316117) | All sheets: S1–S4 are expression/cluster tables; S5 lists 46 gRNA spacers | No library oligos; gRNAs are not part of any sequenced library |
| Delegated MARS-seq original | Jaitin et al., Science 343:776 (2014) Supplementary Material: Tables S7–S8 (`scg_jaitin-sm.pdf`, Science's own table extract; MANIFEST identity checked); Supplementary Figures (`NIHMS666898-supplement-Sup_Figures.pdf`, PMC4412462 author-manuscript supplement); Supplementary Methods (as reviewed for the MARS-seq page, coauthor-uploaded text) | Table S7 (RT1, ligation adapter, RT2, P5_Rd1, P7_Rd2), Table S8 (pool adapters), Fig. S2 (ten-step order), Methods conditions | Capture/RT1, pooling, Exo I, second strand, IVT, fragmentation, ligation, RT2 and PCR of the delegated steps |

Scraper (`tools/scrape_primers.py`) was run on the CRISP-seq bundle (article and Tables S1–S5);
every oligo used here was then verified in the original text. Supplementary Figures S1–S6 are
inside the article PDF (text 2970–3890) and contain no library schematic beyond Fig. 1A.

## What is new

🟢 The lentiGuide-derived vector expresses EBFP or mCherry with an 8-nt random **unique guide
identifier (UGI)** inserted immediately downstream of the WPRE, 372 bp upstream of the SV40
poly(A) signal. The UGI–gRNA pairing of each vector is established by Sanger sequencing. The
guide RNA itself is not polyadenylated and is not captured.

🟢 The single-cell transcriptome is MARS-seq (cited to Jaitin 2014). From the pooled,
DNase-treated, 1.2× SPRI-cleaned aRNA, half is fragmented into the MARS-seq library and 10–12%
goes **unfragmented** into a parallel UGI-seq library: ligation with the UGI ligation adaptor
(together with the MARS-seq samples), the same ligation cleanup and RT as MARS-seq but with a UGI
RT primer, an intermediate 10-cycle PCR that adds a plate barcode, and the MARS-seq final PCR.

## Oligos

🟢 CRISP-seq STAR Methods (verbatim):

```
UGI coding oligo          ctccctttgggccgcctcCCCGCGTCGACGGATCCNNNNNNNNGacttacaaggcagctgtaga (N = random)
UGI ligation adaptor      ATGATCAAGCGACCACCGAG, 5′ phosphate, 3′ C3 spacer (blocker)
Second RT UGI primer      CTCGGTGGTCGCTTGATCAT
Barcoded PCR forward      CTACACGACGCTCTTCCGATCTNNNNNXXXXTCCCCGCGTCGACGGATC (N random, XXXX = 4-base plate barcode)
P7_Rd2 PCR reverse        CAAGCAGAAGACGGCATACGAGATGTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT
UGI-seq 5′ primer (reads) TCCCCGCGTCGACGGATCC
```

🟢 Jaitin 2014 Table S7/S8 (delegated): RT1
`CGATTGAGGCCGGTAATACGACTCACTATAGGGGCGACGTGTGCTCTTCCGATCTXXXXXXNNNNTTTTTTTTTTTTTTTTTTTTN`;
ligation adapters `/5Phos/<4-nt pool>NNNAGATCGGAAGAGCGTCGTGTAG/3SpC3/`; second RT primer
`TCTAGCCTTCTCGCAGCACATC` (as printed); P5_Rd1
`AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT`; P7_Rd2 as above.

🟢 Indel-seq (STAR Methods p. e6, separate bulk editing check): Cebpb partial Rd1
`ACACGACGCTCTTCCGATCTCCTGGTAGCCCAGGTAGGC`, Cebpb partial Rd2
`CTGGAGTTCAGACGTGTGCTCTTCCGATCTTCTCCGACCTCTTCGCCG`, Itgam partial Rd1
`ACACGACGCTCTTCCGATCTTGTCTGGTTAACAGCCTTTG`, Itgam partial Rd2
`CTGGAGTTCAGACGTGTGCTCTTCCGATCTCCATTTCCCATCCTAACTTC`, P5-Rd1 forward (= MARS-seq P5_Rd1),
P7-i7-partial Rd2 reverse `CAAGCAGAAGACGGCATACGAGATXXXXXXXGTGACTGGAGTTCAGACGTGTGCT`.

## How they interlock (🟡 computed in `tools/chem.py`)

- The second RT UGI primer is the exact reverse complement of the UGI ligation adaptor.
- The forward-primer arm `TCCCCGCGTCGACGGATC` is the sense cassette sequence ending one base
  before the UGI (the last two bases of the WPRE homology arm plus the BamHI flank). The
  processing primer is the arm plus that next base, `…GGATCC`, so Read 1 runs N5 → plate barcode
  → arm → C → UGI.
- The forward-primer handle `CTACACGACGCTCTTCCGATCT` is the 3′ 22 nt of TruSeq Read 1 and the 3′
  end of P5_Rd1, so the MARS-seq final PCR adds P5 to the intermediate amplicon.
- P7_Rd2 = `illumina.P7` + `illumina.TRUSEQ_READ2`; its 3′ 20 nt pair with the copied RT1 handle
  `GACGTGTGCTCTTCCGATCT`, so it primes on the 3′ end of the RT2 cDNA in both branches.

## Step by step (graph in `tools/chem.py`)

1. 🟢/🟡 RT1 in each capture well writes the cell barcode and RMT onto every poly(A) RNA,
   including the fluorophore–UGI transcript. The RT1 constant part is the 2014 Table S7 sequence
   (identical in the later MARS-seq2.0 RT1 set); the barcode and RMT lengths are the **7 and 8
   nt** extracted by the CRISP-seq processing section, not the 2014 6/4 nt. 🟡 inferred.
2. 🟢 Pool, Exo I, SPRI, second-strand synthesis, T7 IVT, DNase I, 1.2× SPRI (CRISP-seq text;
   conditions from the 2014 Methods). aRNA is antisense:
   `5′-GGGGCGACG…-cell barcode-RMT-U20-N-antisense transcript-3′`.
3. 🟢 Split: half to the transcriptome branch, 10–12% to UGI-seq; the remainder's fate is not stated.
4. UGI-seq: T4 RNA ligase I joins the adaptor 5′ phosphate to the aRNA 3′ hydroxyl (unfragmented,
   so the adaptor sits at the far 3′ end of the antisense RNA, inside the fluorophore region);
   ligation cleanup; RT with the UGI primer gives sense cDNA that runs through the UGI, the 3′ UTR,
   poly(A), RMT, cell barcode and the RT1 handle. Intermediate PCR (10 cycles): P7_Rd2 primes on
   the copied RT1 handle; the forward primer then pairs just 5′ of the UGI on the P7 copy, so the
   amplicon drops the adaptor and fluorophore region. Final MARS-seq PCR with P5_Rd1 and P7_Rd2.
5. Transcriptome: Zn²⁺ fragmentation, 2× SPRI, pool-adapter ligation (Table S8 ix1 shown),
   ligation cleanup, RT2, 1.5× SPRI, P5_Rd1/P7_Rd2 PCR, 0.7× SPRI.

6. Indel-seq: about 4,000 sorted cells per sample; freeze–thaw/SDS/RNase/proteinase K lysis;
   2.5× SPRI; PCR1 (28 cycles, KAPA HiFi) with gene-specific primers carrying partial Read 1/2
   tails; 0.8× SPRI; PCR2 (5 cycles) with P5-Rd1 and the indexed P7 primer, whose 3′ 20 nt match
   the start of the partial Read 2 tail (🟡 computed); 1× SPRI; MiSeq. The graph connects the
   single-cell and bulk sorts through one infected-cell input.

## Final libraries and read layout (🟡 assembled)

UGI-seq, top strand: `P5 · TruSeq Read 1 · N5 · plate barcode (4) · TCCCCGCGTCGACGGATC · C · UGI (8) ·
GACTTACAAGGCAGCTGTAGA · 3′ UTR (≥372 nt, not printed) · N · A20 · RMT′ (8) · cell barcode′ (7) ·
TruSeq Read 2′ · P7′`. Read 1 (TruSeq Read 1 primer) reads N5, plate barcode, UGI-seq primer and UGI;
Read 2 reads the cell barcode and RMT.

MARS-seq: `P5 · TruSeq Read 1 · N3′ · pool barcode′ · transcript 3′ region · N · A20 · RMT′ · cell
barcode′ · TruSeq Read 2′ · P7′`.

Indel-seq: `P5 · TruSeq Read 1 · Cebpb forward site · target exon · Cebpb reverse site′ · TruSeq
Read 2′ · i7′ (7) · P7′`; MiSeq read mode not stated (Read 1 and i7 drawn as acquired, Read 2 open).

🟢 NextSeq 500; about 60–80k reads per cell (MARS-seq) and 4k (UGI-seq). Cycle numbers are not
reported. GEO GSE90486 (single-cell) and GSE90487 (indel) were not used for read analysis.

## Published discrepancy carried from MARS-seq

The 2014 Table S7 RT2 string `TCTAGCCTTCTCGCAGCACATC`, read right to left, is
`CTACACGACGCTCTTCCGATCT`, the reverse complement of the adapter handle and of the 3′ end of P5_Rd1.
The transcriptome branch uses the reversed reading (declared as `SourceDiscrepancy`, shown on the
page and in `catalogue/published_discrepancies.md`). The same 22-nt sequence is printed 5′→3′ as
the handle of the CRISP-seq barcoded forward primer.

## Open questions

- The 2016 RT1 well-barcode members and the pool-adapter set actually used (N3 vs N5 random part)
  are not printed; the page draws the 2014 Table S8 ix1 adapter and RT1 with 7/8-nt fields, inferred.
- Vector sequence between the UGI cassette and the poly(A) site, and the aRNA 3′ end position, are
  not printed (placeholders).
- Read cycle numbers and PCR cycle number of the final reactions.
- Cleanups between the UGI RT and the intermediate PCR, and between the two PCRs, are not described.

## Review history

- 2026-10-29 / 2026-10-30 / 2026-12-10: capped passes recorded the oligos and held the page as a
  partial model (`unassembled_source`).
- 2026-12-23 (round 2026-12-23-guide-capture): both libraries assembled and the hold covered as
  modelled; see `catalogue/source_reviews/crisp-seq__10.1016+j.cell.2016.11.039.json`.
