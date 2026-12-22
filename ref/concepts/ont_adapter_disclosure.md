# Oxford Nanopore sequencing adapters: what is actually disclosed

Research note, 2026-12-20. It answers the question "has nobody figured out the ONT
adapter sequences?" for the kits our pages use. It is a maintainer reference, not page
content. Before any base goes onto a schematic, check it against the original listed
here. Downloaded originals are in `$CHEM_DATA/sources/_ont_adapters/` (see its
`MANIFEST.tsv`). The ONT Chemistry Technical Document is also cached under
`sources/oxford-nanopore-ligation-sequencing-v14/`.

## Evidence classes

- **a**: strand sequence printed by Oxford Nanopore in a public document.
- **b**: sequence in ONT's own open-source software (Dorado code or its documentation). These are recognition templates for trimming, not oligo orders, but they come from the vendor.
- **c**: example sequence in an ONT patent. These are research constructs. No patent says they are the commercial kit.
- **d**: inference from reads, signal or computation by third parties, or in this note.
- **e**: genuinely undisclosed.

## Short answer

Much more is known than "ONT does not disclose" suggests.

- **The sequenced part of every DNA adapter is printed.** It is the 28-nt top strand plus the duplex partner strand. For Kit 14 ONT prints it itself (a). For R9 kits it is in ONT's Dorado code and documentation (b).
- **One complete R9-era adapter is printed in a patent.** ONT's WO2018060740 prints a "Standard SK007 adapter" with its 5′ leader, C3 and iSp18 spacers, BNA bases, blocker strand and cholesterol tether (c). Its sequenced 28 + 22 nt are identical to Dorado's LSK109 templates, so the commercial R9 AMX is very probably built the same way. The patent does not prove this.
- **For direct RNA, the RT adapter (RTA) is printed by ONT** (a). The basecallable region of the RNA004 ligation adapter appears in Dorado (b) and as the CHTD "RNA Barcode Adapter" top strand (a).
- **What remains genuinely closed (e):**
  - the commercial motor protein and how it is loaded;
  - the exact commercial leader, spacer and modification chemistry for each kit generation;
  - the full RMX and RLA strands;
  - the Kit 14 adapter tails beyond the printed 27–28 nt;
  - the rapid-adapter attachment chemistry;
  - the "fuel fix" change in AMX-F.

## 1. Ligation kits, R9 era: SQK-LSK108, LSK109 (AMX) and NSK007

| Component | Strand | Sequence (5′→3′, verbatim) | Class | Locator |
|---|---|---|---|---|
| LSK109 adapter, read start | top, sequenced | `AATGTACTTCGTTCAGTTACGTATTGCT` | b | Dorado v0.7.0 `dorado/demux/AdapterDetector.cpp` l.49; Dorado 2.1.0 docs, barcoding/custom_primers (`LSK109_front`, kits SQK-PSK004, SQK-LSK109) |
| LSK109 adapter, read end | bottom DNA | `AGCAATACGTAACTGAACGAAGT` (insert A + bottom strand) | b | same files (`LSK109_rear`) |
| NSK007 Y adapter | top / bottom | `AATGTACTTCGTTCAGTTACGTATTGCT` / `GCAATACGTAACTGAACGAAGT` | d | Porechop `adapters.py` (`SQK-NSK007_Y_Top/Bottom`, read-derived) |
| "Standard SK007 adapter", top (leader strand) | top | `/5SpC3/` + 29 × `/iSpC3/` + `GGCGTCTGCTTGGGTGTTTAACC` + `TTTTTTTTTT` + `/iSp18/ /iSp18/ /iSp18/ /iSp18/` + `AATGTACTTCGTTCAGTTACGTATTGCT` | c | WO2018060740A1, Example 3/4 (PDF p.108–109); spacer count checked in the Google Patents text |
| SK007, bottom | bottom | `/5Phos/GCAATACGTAACTGAACGAAGT` + `/iBNA-A//iBNA-meC//iBNA-A//iBNA-T//iBNA-T/` + `TTTGAGGCGAGCGGTCAA` | c | same |
| SK007, blocker | third strand | `/5BNA-G//iBNA-G//iBNA-T//iBNA-T//iBNA-A/AACACCCAAGCAGACGCCTT` | c | same |
| Cholesterol tether | tether | `/5//CholTEG/TTGACCGCTCGCCTC` (SK43); later examples `/5CholTEG/TT/iSp18//iSp18//iSp18//iSp18/TTGACCGCTCGCCTC` | c | WO2018060740A1 Examples 3–4 and later; also WO2015150786 SEQ ID NO:54 |
| Leader-blocking oligo | — | `TTGACCGCTCGCCTC` (ONLA16941) | c | WO2018060740A1 Example 2 |

Computed relations (d, checked by hand):

- The SK007 top-strand 3′ 28-mer and the bottom-strand 5′ 22-mer are exactly the Dorado LSK109 front and rear templates.
- The five BNA bases `ACATT` complete the duplex: they are revcomp(`AATGT`). The adapter's 3′ T is the dT overhang.
- The blocker pairs with the leader. `GGTTA` + `AACACCCAAGCAGACGCC` is revcomp(`GGCGTCTGCTTGGGTGTTTAACC`).
- The tether `TTGACCGCTCGCCTC` is revcomp of the bottom-strand tail `GAGGCGAGCGGTCAA`.
- The leader `GGCGTCTGCTTGGGTGTTTAACC` also occurs in ONT's PCR_PSK primers (Dorado) and in the 1D² sequences (Porechop).

Older patents (WO2014135838 SEQ 10, WO2015110813 SEQ 28/37, WO2015150786 SEQ 52, WO2016034591 SEQ 431) use the R7-era 27/28-mer `GGTTGTTTCTGTTGGTGCTGATATTGC(T)` in the same leader architecture:

- poly-T helicase loading site;
- 4 × iSp18 or iSpC3 stall;
- tether strand `GCAATATCAGCACCAACAGAAACAACCT` with 6 × iSp18, TT and 3′ cholesterol-TEG.

That 28-mer is Porechop's `SQK-MAP006_Y_Top_SK63` (d).

## 2. Ligation kits after R9.4.1: SQK-LSK110 (AMX-F), LSK112 and Kit 14 SQK-LSK114 (LA)

| Component | Strand | Sequence | Class | Locator |
|---|---|---|---|---|
| Ligation Adapter (LA), Kit 14 | top | `CCTGTACTTCGTTCAGTTACGTATTGCT` | a | CHTD_500_v1_revAV_24July2026 §15 "Adapter sequences" |
| LA, Kit 14 | bottom | `GCAATACGTAACTGAACGAAGTACAGG` | a | same |
| "LSK110" adapter (Dorado applies it to every Kit 14 kit: LSK114, NBD114, RBK114, RAD114, ULK114, PCS114, …) | front / rear | `CCTGTACTTCGTTCAGTTACGTATTGC` / `AGCAATACGTAACTGAACGAAC` | b | Dorado master 651980f `dorado/demux/adapter_primer_kits.cpp` l.28–48; also v0.7.0 |

Notes:

- **Bottom strand.** The LA bottom strand is revcomp(top) without the 3′ T, so it gives the dT overhang. Its 3′ `ACAGG` occupies the register of the SK007 BNA `ACATT`. ONT does not print modifications.
- **AATG → CCTG.** The first four bases changed between LSK109 and LSK110 (b). This is the only sequence difference visible in the printed region.
- **Not printed for Kit 14 (e):**
  - the 5′ leader, spacers and motor;
  - any tether-binding tail on the bottom strand;
  - modifications;
  - the AMX-F "fuel fix" and AMX-H changes.

## 3. Native barcoding: NBD103/104 (AMII), NBD111/112, NBD114 (NA)

| Component | Strand | Sequence | Class | Locator |
|---|---|---|---|---|
| Native Adapter (NA) | top | `CCTGTACTTCGTTCAGTTACGTATTGCT` | a | CHTD revAV §15 |
| NA | bottom | `ACGTAACTGAACGAAGTACAGG` | a | same |
| Native barcode flanks | NB top | `AAGGTTAA`–barcode–`CAGCACCT` | a | CHTD revAV, native barcode section |
| Native barcode flanks | NB bottom | `GGTGCTG`–barcode–`TTAACCTTAGCAAT` | a | same |
| NA/NB read junction | read | `ATTGCTAAGGTTAA` (NB_1st_FRONT) | b | Dorado `dorado/utils/barcode_kits.cpp` l.40 |
| R9 native barcode read, full start / end | read | `AATGTACTTCGTTCAGTTACGTATTGCTAAGGTTAA`+bc+`CAGCACCT` / `AGGTGCTG`+bc+`TTAACCTTAGCAATACGTAACTGAACGAAGT` | d | Porechop `make_full_native_barcode_adapter` |

What follows from these (d, computed):

- **Cohesive end.** The NA bottom strand lacks the 5′ `GCAAT` of LA, so the NA top strand has a 6-nt 3′ overhang `ATTGCT`. The NB bottom strand ends in the 6-nt 3′ overhang `AGCAAT` = revcomp(`ATTGCT`). NA therefore ligates to native barcodes through a 6-nt cohesive end, leaving a nick on each strand.
- **dA end.** The NB top strand `…CAGCACCT` against `GGTGCTG…` leaves the 3′ T overhang for the dA-tailed insert.
- **R9 AMII.** Porechop's R9 reads show AMII used the AATG top strand with the same junction `…TATTGCT|AAGGTTAA`. The AMII bottom strand is not printed. By analogy with NA it is probably the truncated `ACGTAACTGAACGAAGT…` (d).

## 4. Rapid kits: RAD004/RBK004 (RAP), RAD114/RBK114/ULK114 (RA, RAP T)

| Component | Strand | Sequence | Class | Locator |
|---|---|---|---|---|
| Rapid Adapter (RA), Kit 14 | top | `CCTGTACTTCGTTCAGTTACGTATTGCT` | a | CHTD revAV §15 |
| Rapid Adapter T (RAP T, cDNA-PCR kits) | top | `CCTGTACTTCGTTCAGTTACGTATTGCT` | a | same |
| Rapid barcode flank (RBK004, RBK110.96, RBK114) | tag | `GCTTGGGTGTTTAACC`–barcode–`GTTTTCGCATTTATCGTGAAACGCTTTCGCGTTTTTCGTGCGCCGCTTCA` | a | CHTD revAV rapid barcode section. ONT adds: "These are not the full sequences due to proprietary information." |
| RAD tag after adapter (RAD114, ULK114) | read | `GCTTGGGTGTTTAACCGTTTTCGCATTTATCGTGAAACGCTTTCGCGTTTTTCGTGCGCCGCTTCA` (v0.7.0); truncated `GTTTT…CTTCA` in master | b | Dorado v0.7.0 `AdapterDetector.cpp` l.66; master `adapter_primer_kits.cpp` l.72 |
| RBK004 read start | read | `AATGTACTTCGTTCAGTTACG` + `GCTTGGGTGTTTAACC` + bc + `GTTTTCGC…GCTTCA` | d | Porechop `make_new_full_rapid_barcode_adapter` |
| RBK001 read start | read | `AATGTACTTCGTTCAGTTACG` + `TATTGCT` + bc + `GTTTTCGC…GCTTCA` | d | Porechop `make_old_full_rapid_barcode_adapter` |
| Native MuA transposon end | — | `GTTTTCGCATTTATCGTGAAACGCTTTCGCGTTTTTCGTGCGCCGCTTCA` | (Thermo patent) | US9834811B2, SEQ ID NO:1 "native MuA transposon end" |

What follows from these (d):

- **The FRA tag is a MuA end.** The 50-nt 3′ part of the rapid tag is, base for base, the native bacteriophage Mu (MuA) transposon end. It ends in the transferred 3′-CA, which joins the genomic DNA. ONT does not name the transposase. The tag sequence identifies the FRA transposome as MuA-type.
- **Reads cross the attachment point.** The `GCTTGGGTGTTTAACC` part is the same sequence as the SK007 leader segment. In R9 RBK004 reads, the adapter-derived `…GTTCAGTTACG` runs straight into that segment.
- **Still open (e):**
  - the chemistry that joins RA/RAP to the tag (ONT withholds it as proprietary);
  - the bottom strand, leader and motor;
  - which bases at the joint come from the adapter and which from the tag.

## 5. cDNA kits (PCS111/114, DCS109 primers)

All are printed by ONT (a), CHTD revAV §15:

- RTP `CTTGCCTGTCGCTCTATCTTCAGAGGAG`
- SSPII `TTTCTGTTGGTGCTGATATTGCTTTVVVVTTVVVVTTVVVVTTVVVVTTTmGmGmG`
- CRTA `CTTGCGGGCGGCGGACTCTCCTCTGAAGATAGAGCGACAGGCAAG`
- cPRM forward `ATCGCCTACCGTGACAAGAAAGTTGTCGGTGTCTTTGTGACTTGCCTGTCGCTCTATCTTC`
- cPRM reverse `ATCGCCTACCGTGACAAGAAAGTTGTCGGTGTCTTTGTGTTTCTGTTGGTGCTGATATTGC`

Dorado repeats the SSP/VNP and PCS110 primer templates (b).

## 6. Direct RNA: SQK-RNA002 (RTA + RMX) and SQK-RNA004 (RTA + RLA)

| Component | Strand | Sequence | Class | Locator |
|---|---|---|---|---|
| RT adapter, Oligo A (ligates to RNA 3′ end) | top | `/5PHOS/GGCTTCTTCTTGCTCTTAGGTAGTAGGTTC` | a | ONT DSS_9197_v4_revK_29June2026, "Direct RNA sequencing – sequence-specific (SQK-RNA004)", oligo table (custom RTA replacing the kit RTA) |
| RT adapter, Oligo B | bottom | `GAGGCGAGCGGTCAATTTTCCTAAGAGCAAGAAGAAGCC(TTTTTTTTTT)` | a | same; the T10 is swapped for a target-specific 3′ complement |
| RTA, SQK-RNA001 | bottom | `GAGGCGAGCGGTCAATTTTCCTAAGAGCAAGAAGAAGCCTTTTTTTTTT` | b (third party citing ONT) | Boldogkői lab, Sci Data 2018 10.1038/sdata.2018.119 Table 7 |
| RTA, SQK-RNA002 revision | both | as above | b | RIPpore 10.3390/toxins14070470 §4.10 cites ONT DSS_9081_v2_revK_14Aug2019 (not retrieved) |
| RNA004 adapter, basecalled at read 3′ end | top (RNA-model call) | `GGTTGTTTCTGTTGGTGCTG` | b | Dorado master `poly_tail_config.h` l.10 (`rna_adapter`); `adapter_primer_kits.cpp` l.29 (RNA004 rear, kits RNA004, RNA004_XL, DRB004-24) |
| RNA Barcode Adapter (RBA, SQK-DRB004.24) | top | `5'-GGUUGUUUCUGUUGGUGCUGAUAUUGC-3'` (printed with U) | a | CHTD revAV §15 |
| RNA barcode flank | — | `GGCUUCUU`–barcode–`CCAAUUUGUGGGUUCGU` | a | CHTD revAV RNA barcode section ("not the full sequences due to proprietary information") |

What follows from these (d):

1. **RTA ends.** The RTA duplex pairs Oligo A's `GGCTTCTTCTTGCTCTTAGG` with Oligo B. That leaves:
   - on Oligo A, a 10-nt 3′ overhang `TAGTAGGTTC`. Smith et al. 2019 (PLoS ONE 10.1371/journal.pone.0216709, Fig 1) state that this ssDNA overhang is needed to ligate the ONT sequencing adapter;
   - on Oligo B, a 5′ tail `GAGGCGAGCGGTCAATTTT`. Its `GAGGCGAGCGGTCAA` is exactly the SK007 bottom-strand tether site, complementary to ONT's patent cholesterol tether `TTGACCGCTCGCCTC`. Smith 2019 omitted this tail and still sequenced, consistent with it being a tether-hybridisation site rather than a ligation contact.
2. **The RNA004 adapter is probably in RLA, not RTA.** Dorado applies the same `GGTTGTTTCTGTTGGTGCTG` template to SQK-RNA004 and to DRB004. DRB004 replaces the RTA with barcoded adapters but keeps the ligation adapter, so the sequence most probably lies in RLA (and in RBA, its barcoding-kit counterpart) rather than in the RTA. It is the R7-era leader 27-mer `GGTTGTTTCTGTTGGTGCTGATATTGC` used in ONT's patent adapters. ONT staff state (dorado#1279) that the RNA model cannot call DNA, and Dorado searches for this template with the RNA model. Together with the U-notation in CHTD, this suggests at least that stretch of RLA/RBA is basecallable as RNA. The chemical identity of that stretch (RNA versus DNA) is not printed.
3. **RNA002 RMX.** No sequence is published. Thomas et al. 2021 (ACS Nano 10.1021/acsnano.1c06488, Fig 1B) assign a signal segment to "the 3′ strand of the ONT RMX adapter" but give no bases.

## 7. Motor, pore, tether

| Item | What is known | Class |
|---|---|---|
| Motor protein | ONT patents use T4 Dda helicase variants (e.g. WO2015110813, WO2016034591 examples). R9.4 has "a new motor enzyme (whose origin was not disclosed)" (Wang et al. 2021, Nat Biotechnol 10.1038/s41587-021-01108-x). ONT publications call it only "a motor enzyme". | c for Dda; e for the commercial enzyme |
| Motor loading and stall | Patent constructs load the helicase on a poly-T leader and stall it at 4 × iSp18 or iSpC3 spacers (WO2014135838 "enzyme stalling"; WO2015110813) | c |
| Tether | Patents: cholesterol-TEG oligo with iSp18 spacers hybridising `GAGGCGAGCGGTCAA` (or `GCAATATCAGCACCAACAGAAACAACCT`). Kits: "Flow Cell Tether" composition not printed. | c / e |
| Pore | R9: CsgG mutants. R10: CsgG:CsgF dual constriction (Van der Verren et al. 2020, 10.1038/s41587-020-0570-8). | published |

## 8. Implications for our pages (not yet applied)

- **R9 AMX pages** (CaBagE, CapTrap-seq, CELLO-seq, nCATS, Pore-C, RAGE-Seq, MC-4C, Nano3P-seq with LSK109 adapters):
  - Already shown: the 22-nt duplex arm and dT overhang from Dorado (b).
  - Could add the `AATG` leader bases. The leader architecture could appear as a labelled patent-example (c) reference view, never as the kit sequence.
- **LSK110 / AMX-F pages** (ScISOr-seq2, Telomere Profiling, CELLO-seq LSK110 runs):
  - Can draw the `CCTG` top strand and the 18/27-nt duplex. Sources: Dorado "LSK110" (b) and CHTD LA (a, Kit 14).
- **Native barcoding with AMII** (Telo-seq, NBD111): can show the computed 6-nt `ATTGCT`/`AGCAAT` cohesive end and the NB flanks (a).
- **Rapid / RAP** (R2C2 RAD004 branch, ultra-long, cDNA-PCR RAP T):
  - Can show the MuA-end tag `GTTTTCGC…GCTTCA`, the `GCTTGGGTGTTTAACC` segment and the RA top strand (a).
  - The joint chemistry stays a placeholder.
- **Direct RNA** (Nano-C RNA002, RNA004, PORE-cupine, nano-COP, Nano-tRNAseq):
  - The RTA is already printed and drawn.
  - Can label the Oligo B 5′ tail as the probable tether site (d) and the Oligo A `TAGTAGGTTC` overhang as the RMX/RLA ligation contact (d, Smith 2019).
  - Can show the RNA004 basecalled adapter stretch `GGTTGTTTCTGTTGGTGCTG` as a read-level observation (b).
- **Remains a placeholder everywhere:** the motor and its position, the commercial spacers and modifications, the Kit 14 and RNA adapter bottom-strand tails, RMX, the rest of RLA, and the rapid attachment chemistry.
