# GAGE-seq — source notes

Defining preprint: Zhou et al. (2023), [doi:10.1101/2023.07.20.549578](https://doi.org/10.1101/2023.07.20.549578). Published version: Zhou et al. (2024), [doi:10.1038/s41588-024-01745-3](https://doi.org/10.1038/s41588-024-01745-3).

- 🟢 Current authority is the published2024 paper, Supplementary Methods and Supplementary Table1; previous preprint readings are historical.
- 🟢 RNA is reverse-transcribed with biotinylated poly(dT) or random-hexamer primers; genomic DNA undergoes in-situ contact ligation.
- 🟢 DNA and cDNA receive two rounds of 96-well ligation barcodes using analyte-specific adapter sets. Streptavidin beads then separate cDNA from DNA.
- 🟢 Both branches are preamplified, Nextera-tagmented and indexed. The indexed libraries are pooled by modality and sequenced PE150 on Illumina HiSeq, NextSeq, or NovaSeq. The Methods do not assign an instrument to each pool.
- 🟢 The version-of-record workbook prints: every 96-well RNA and Hi-C adapter plate, strand-specific
  modifications, RNA splints and blockers, the post-TdT primers, Hi-C pre-amplification
  primers, and terminal index-primer sets.
- 🟢 The two RNA ligation rounds can be reconstructed exactly. Linker 1 bridges
  the RT-primer handle to Round1_01; the RNA linker 2 bridges Round1_01 to Round2_01.
  Both complementary arms are checked by local source-owned Scene declarations.
- 🟢 The terminal shells differ by branch, as Supplementary Figure 1 indicates:
  chromatin-contact molecules use Nextera P5 with TruSeq P7, whereas RNA molecules use
  TruSeq P5 with Nextera P7. Representative A1/index primers are modeled exactly;
  alternate wells change only their printed whitelist sequences.

## Bounded source pass 2026-10-17 (round breadth-first-10)

Read: published PMC11323187 JATS Methods lines 141–171 (lysis, RT, 1st/2nd-round
chromatin fragmentation, combinatorial barcoding, reverse crosslinking/separation,
sequencing) and data-processing line 177; publisher Supplementary Methods
(MOESM1) lines 91–131 (scHi-C and scRNA-seq library construction) and Figure S1
caption lines 535–551; Supplementary Table 1a–1i workbook (MOESM3) A1 rows.
The bioRxiv preprint was not re-read (superseded).

- 🟢 Order (Methods): high-salt lysis and SDS → in-situ RT (Maxima H Minus,
  biotinylated RT primers) → MseI + CviQI digestion (25 °C, 2 h) → T4 DNA ligase
  proximity ligation (16 °C overnight) → DdeI re-digestion (37 °C, 1 h) → round-1
  ligation in 96 wells (25 °C, 3 h) → pool, ~7,500 cells per 96-well plate, 60 °C
  SDS lysis ≥24 h → round-2 ligation with Hi-C-AD2, RNA-AD2, 5′-P TNA/TA
  Nextera-P5-AD and RNA ligation-1 block (25 °C, 24 h) → proteinase K, 60 °C
  reverse crosslinking → isopropanol precipitation → MyOne C1 streptavidin
  separation. The Methods describe no end fill-in: MseI/CviQI (TA) and DdeI (TNA)
  5′ overhangs are what the AD-1 TNA/TA ends are designed to match (Figure S1).
  The model previously had a fill-in step and RT after ligation; corrected.
- 🟢 Hi-C supernatant (Supplementary Methods): precipitation, ligation of
  5′-P-TNA/TA-Nextera-P5-AD with Hi-C-AD1-Block (22 °C, ≥20 h), AMPure, 9-cycle
  Q5 pre-PCR with Nextera-P5-pre-primer / Trueseq-P7-pre-P-S, TDE1 tagmentation,
  7-cycle indexed Nextera P5 / TruSeq P7 PCR.
- 🟢 RNA beads: TdT with CoCl2 and 0.95 µM dGTP / 0.05 µM ddGTP, so the tail is
  poly(G) (the earlier model said poly(C)); Post-TdT PCR 13–18 cycles with
  Post-TdT-PolyC12-S and Post-TdT-P5(T7); Nextera XT tagmentation; 12-cycle
  indexed TruSeq P5 / Nextera P7 PCR.
- 🟢 Table 1a prints `/5Phos/AGA CAG GAC ACT GAC /iBiodT/TC GTT…VN`: the biotin-dT
  is a base, so the RT primer is {{= gage_seq.RT_DT }}; the earlier model dropped it.
- 🟢 Table 1e A1 `AD-1_F_1` = `/5Phos/TNAA AGTACACG CTG TCT CTT ATA CAC ATC TGA` and
  Table 1g A1 `AD-1_R_1` = `/5Phos/TGACTTG TAGTG CAG CGTGTACT T`. The earlier model
  used the RNA Round1 barcode and dropped the 3′ G of the forward strand; corrected
  and drawn as a Scene duplex with the Y arms unpaired. AD-2 (Tables 1h/1i) pairs
  through `TATCAGCGAGATCGG` and leaves `CAAGTCA` to anneal to the AD-1_R `TGACTTG`.
- 🟢 Read structure from Methods line 177: DNA read 2 = BC2 (1–8), 15-nt joint
  (9–23), BC1, then 35 nt trimmed; RNA read 1 = N10 UMI, BC2, 30-nt linker
  (19–48), BC1 (49–56), round-1 arm (57–71). The final constructs were reordered
  to this layout (the earlier DNA construct placed both barcodes on the P5 side).
- 🟡 The UMI is the N10 of the Round2 oligo (Table 1d), not the RT primer.
- Open: the Methods trim 12 nt from DNA read 1, matching an AD-1 BC1 + A + TNA end
  rather than a Tn5 end. The model draws the Tn5 end after tagmentation and does
  not decide which P5 end read 1 starts from.
- Open: Hi-C-AD1-Block sequence and the annealed Nextera-P5-AD duplex are not in
  the inspected tables; that ligation is drawn as an unavailable-geometry state.
- Open: the published Methods call the round-1 plate "CARE-seq 1st-round adaptors"
  and print "500 mM dNTP, 10 mM Biotinylated RT primers"; neither changes the
  modelled molecules and the concentrations are not modelled.

## Native graph migration — 2026-10-18 batch02

Three published originals were inspected:2024 NatureGenetics article10.1038/s41588-024-01745-3, Supplementary Methods MOESM1 and Table1 MOESM3. The directory retains its defining preprint slug; the superseded preprint is excluded from current authority. Source tests found two repository transcription errors: the Post-TdT-PolyC12-S primer is AGAGTGAACCCCCCCCCCCC (12 terminalCs total), and the Trueseq-F-L-1 index is10nt CATGCGAGAA. Its original workbook rich-text green span is C ATG CGA GAA, followed by the black canonical arm AC ACT CTT…. The prior12nt assignment included armAC and duplicated it in the full primer. These are model corrections, not published discrepancies. Local RNA splint Scenes check both supplied complementary arms and draw the Round2 N10 UMI. Native ss G-tailed cDNA, capped contactDNA and pre-index tagmented pools now feed their own PCR steps; conditional final endpoints cannot supply their own precursors. Published PE150 is positive; physical index-primer lengths do not establish index-read acquisition. The existing DNA read1 trim/start uncertainty remains explicit.

The local graph owns the named reagents, source order, physical branch decisions, primers, endpoint and read declarations. Independent molecular populations occupy separate Scene rows; subsequent RNA-template fate and complete native end geometry remain explicit model boundaries. Curator-written review targets are local and are not derived from graph contents. This is a capped migration pass, not a completed missing-information audit; no missing-information claim is accepted.

## Implementation read-table correction — 2026-10-18

The local read table explicitly retains source PE150 for both branches and the conditional DNA read1 start. Each index row gives the physical index length from the printed primer, the Fig. S1 legend's index 1/index 2 assignment, and that index-read cycle counts are not printed (handling Undetermined); omitting an index-primer geometry no longer produces a negative acquisition assertion in the table. Physical index feature identities and R1/R2 binding geometry remain intact. This implementation-only correction references the existing three-original migration scope; no originals were re-read.

## Local Hi-C P5 cap and preamplification site

Published Supplementary Table 1a prints both phosphorylated forward P5
cap variants and the common reverse oligo. Supplementary Methods
“scHi-C sequencing library construction” (text lines 92–111) names the
two caps and Hi-C-AD1-Block in the post-separation ligation. The end classes
follow Supplementary Fig. S1a (text lines 535–548). The checked local
assembly pairs 13 bases of the source-written strands and aligns the 5′
TNA or TA end to a compatible restriction end. The selected product strand
marks the bond from the genomic 3′ hydroxyl to the adapter 5′ phosphate.

The capped-end view checks the 20-base 3′ landing of
Nextera-P5-pre-primer on the representative capped strand. Native
blocker placement, reciprocal sealing, the opposite preamplification
site on that same contact molecule and the subsequent tagmented
pre-index ends remain open.

### Index PCR geometry (2026-12-20)

🟡 The printed Supplementary Table 1 index primers end in Nextera S5 (Nextera-P5-2A) and TruSeq Read 2 (TruSeq-8bp-R1) for contact DNA, and TruSeq Read 1 (TruSeq-F-L-1) and Nextera S7 (Nextera-P7-6A) for RNA. 🟢 The Fig. S1 legend (MOESM1) assigns read 1/index 2 to the Nextera i5 end and read 2/index 1 to the TruSeq i7 end of the scHi-C library, and read 1/index 2 to the TruSeq i5 end of the RNA library. The model therefore draws the retained tagmented fragment with the barcode end and one Tn5 end of the matching type (S5 for contact DNA, S7 for RNA), the non-transferred ME strand and the 9-nt gap; the initial 72 °C hold of the printed index programme fills the gap and copies the adapter, and both index PCRs now have exact primer geometry on that inferred gap-filled template. 🔴 Neither the Methods nor the supplements print index-read cycle counts.

