# BLISS — research notes

Defining source: Yan *et al.*, [10.1038/ncomms15058](https://doi.org/10.1038/ncomms15058).

## Evidence used

- 🟢 Fixed cells or tissue are immobilized, DSB ends are blunted, and a double-stranded adapter is ligated directly to breaks in situ.
- 🟢 The adapter contains a T7 promoter, RA5 sequence, sample barcode and an 8–12-nt UMI.
- 🟢 T7 in-vitro transcription linearly amplifies break-adjacent sequence before completion of the Illumina RNA-style library.
- 🟢 The article-cited [Protocol Exchange v1](https://doi.org/10.1038/protex.2017.018) specifies custom-synthesized TruSeq Small RNA RA3 ligation to IVT RNA, RTP reverse transcription, then RP1 and a chosen RPI index primer for PCR. The [Illumina sequence table](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/TruSeq-SmallRNA.htm) prints RA3 `TGGAATTCTCGGGTGCCAAGG`, RTP `GCCTTGGCACCCGAGAATTCCA`, and RP1 `AATGATACGGCGACCACCGAGATCTACACGTTCAGAGTTCTACAGTCCGA`, plus the RPI family. A sample-specific RPI member remains unassigned within the inspected source scope.
- 🟢 Supplementary Data 1 prints both strands of eleven classic BLISS adapters
  and ten longer-UMI adapter variants. The page uses classic adapter A1 as its
  representative exact duplex.
- 🟢 Supplementary Fig. 1a marks the sample-barcode end as the blunt ligation
  site and shows a 5′ phosphate on its bottom strand. The opposite bottom-strand end has
  a two-base 3′ overhang that prevents head-to-tail adapter concatemers.
- 🟡 RA3/RTP/RP1/RPI are a distinct library-finishing family; Supplementary Data 1
  lists the break adapters. The model shows RA3 ligation before RT. The method says
  these oligos were custom synthesized from TruSeq Small RNA sequences, but custom RA3 end modifications and the RPI index chosen for a sample remain
  unassigned within the inspected scope.

## Bounded source pass 2026-10-17 (round breadth-first-07)

Read: article PMC5437291 JATS lines 86 (workflow), 132 (adapter preparation), 136, 148
(prefix filtering), 154/158 (R1 prefix); Supplementary Information Fig. 1a caption
(lines 1–18); Supplementary Data 1 rows A1–A11; Protocol Exchange PDF lines 160–290
(Day 1–4 procedure). The Protocol Exchange file on disk is the Research Square
revision v2 (doi:10.21203/rs.2.1448/v2, posted 13 Nov 2019). The article cites
protex.2017.018; the original PCR section was checked separately, and most details below are
attributed to v2.

- 🟢 Model correction: the A1 oligos previously carried one extra G at the T7/RA5
  junction (`…CACTATAGGGGG TTCAG…`). Supplementary Data 1 prints
  `…CACTATAGGGGTTCAGAG…` (75-nt top, 77-nt bottom). This was a repository
  transcription mistake, not a source error. The self-test now compares A1 with the
  workbook.
- 🟢 Methods line 132: oligos were standard desalted IDT oligos, and "sense oligos" were
  phosphorylated with T4 PNK before annealing (95 °C 5 min, cooled to 25 °C over 45 min).
  Fig. 1a puts the 5′ phosphate on the bottom (ligating) strand and says it is added
  either during synthesis or with T4 PNK. The classic Supplementary Data 1 rows print no
  /5Phos/, so the drawn `/5Phos/` is the post-kinase state. Which strand "sense" means is
  not stated.
- 🟢 Protocol Exchange v2 steps now in the graph: LB1/LB2 lysis in situ, Quick Blunting
  (1 h, RT), T4 DNA ligase 16–18 h at 16 °C, 3–5 high-salt washes that remove unligated
  adapters, proteinase K extraction (55 °C overnight), column or phenol–chloroform
  cleanup, sonication to 300–500 bp, AMPure 0.8× concentration (SpeedVac alternative),
  MEGAscript T7 IVT 14 h at 37 °C, DNase I, RNAClean XP 1.8×, RA3 ligation (70 °C 2 min,
  then T4 Rnl2tr 1 h at 28 °C), RTP/SuperScript III RT (1 h at 50 °C), RP1 + chosen RPI
  PCR with NEBNext HF 2X (10–16 cycles), then AMPure 0.8×. The CRISPR-BLISS A-tailing
  branch is not drawn.
- 🟢 Published discrepancy, shown on the page: Supplementary Data 1 adapters A3 and A6
  print the same barcode (`TGATGATC` top, `GATCATCA` bottom). The model draws A1 only.
- 🟢 Read layout: R1 begins with the 8-nt UMI plus the 8-nt barcode prefix (Methods
  lines 148, 158). Most libraries were sequenced single-end (line 88, Supplementary Data 2).

Open: full reconciliation with the cited protex.2017.018 revision; Protocol Exchange Supplementary
Table 2; RA3 custom end modifications; the RPI member; exact RA5-side read-primer bases
and cycle counts; an exact final-library sequence (left as roles).

## Protocol boundary

The page covers original BLISS. Its suspension implementation, sBLISS, is a separately named protocol and is not silently merged here.

## Source-owned validation migration (2026-10-18)

The final construct and graph are now declared locally rather than selected by
`protocol_specs.get`. The explicit representative is classic adapter A1: its UMI
and sample barcode each occupy eight positions and carry structured identifier
features. The former generic ten-position payload defaults have been removed.
RP1/RPI-installed arms, selected RPI, exact RA5-side sequencing-primer geometry and
acquired cycles remain unassigned; no generic TruSeq endpoint is substituted.
The graph uses actual first-strand cDNA as the PCR precursor. IVT RNA and retained
genomic DNA occupy independent molecular rows; DNase changes the DNA population,
and RNA cleanup then yields the RNA-only material. cDNA contains the complement
of the A1 barcode rather than its forward orientation.

This bounded pass re-read three originals: published PMC5437291 JATS workflow,
adapter preparation and read-prefix Methods (lines 86–88, 130–136, 148–158);
published Supplementary Data 1 classic A1–A11 rows; and the explicitly 2019 v2
Protocol Exchange PDF Day 1–4 procedure (lines 160–290). Bundle primer-scraper hits
were checked against the workbook. The original article-cited protocol revision,
its separately cached attachments, custom RA3 end modifications, selected RPI and
exact acquired run remain deferred. The 2019 v2 operations are version-qualified;
complete equivalence with the article-cited original is not asserted. Earlier
Fig.1a-based adapter-end declarations are retained from the prior review, without
a new figure reading. This is not a full source audit or a publication-absence claim.

## RA3 ligation and reverse-transcription handoff

The 2019 Protocol Exchange v2 assigns RA3 ligation to the 3′ end of the IVT RNA.
The model shows the two regional single-stranded ends and marks the RNA–RA3
junction in the ligated product. The Illumina table prints the full RA3 and
RTP bodies, and RTP is the reverse complement of RA3. The first-strand cDNA
therefore carries that defined end into PCR. The custom RA3 activation and
distal modification, the chosen RPI member, and the final PCR pairing remain
open. [Protocol Exchange v2](https://doi.org/10.21203/rs.2.1448/v2)
[Illumina sequence table](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/TruSeq-SmallRNA.htm)

The [cited Protocol Exchange v1](https://doi.org/10.1038/protex.2017.018) names RP1 and a selected RPI in Library indexing and amplification. A conditional diagram pairs the terminal interval of the printed [Illumina RP1 order](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/TruSeq/SmallRNA.htm) to the classic A1 RA5-derived first strand. The complete custom RP1 order, occupied template and RPI member remain open.

## Sequential primer contacts in the classic A1 reference

The cited Protocol Exchange v1 gives the RA3 ligation and reverse
transcription immediately before library indexing. The local graph uses
those v1 sections for the selected RNA finishing steps. The conditional
PCR view starts with a completed A1 first strand and extends Illumina's
RP1 reference far enough to copy its RTP-derived end. That product
regenerates the RA3 sequence on the opposite strand, where the vendor's
common 21-base RPI terminus can pair. The RPI family's index window is
separate from the eight-base sample barcode in the BLISS break adapter.

The views show what pairing can follow a complete RP1 copy. Actual
custom primer orders, the selected RPI member, site occupancy, and
acquired cycles remain open. No reads were sampled.
[Article-cited Protocol Exchange v1](https://doi.org/10.1038/protex.2017.018)
[Illumina TruSeq Small RNA oligo table](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/TruSeq-SmallRNA.htm)

### Checkpoint 4060 source follow-up

The article-cited Protocol Exchange v1 quantifies the cleaned classic library by Qubit dsDNA HS before storage, with optional Bioanalyzer sizing. The graph allocates the Qubit portion separately from the retained human sequencing stock. It leaves the optional sizing branch and the exact acquisition mask unassigned. [Protocol Exchange v1](https://doi.org/10.1038/protex.2017.018)

The [cited v1 Supplementary Table 2 workbook](https://assets-eu.researchsquare.com/files/nprot-5597/v1/supplement_0.xlsx) lists both classic A1 strands in Sheet1. Those two entries match the publisher’s Supplementary Data 1 and corroborate the A1 adapter used in the diagram. This worksheet details the break adapters. The exact ordered modified RA3 and selected custom RPI remain open.


## 2026-12-19 — classic A1 finishing and library ends

The original Protocol Exchange v1 procedure supports the production
route from in situ blunting and tagging through T7 transcription,
RNA cleanup, RA3 ligation, RTP annealing, amplification and recovery.
Its attached `supplement_0.xlsx` identifies itself as Supplementary
Table 2 and supplies the same two A1 oligos as the journal's
Supplementary Data 1. The later v2 export is a separate revision.
[Article-cited Protocol Exchange v1](https://doi.org/10.1038/protex.2017.018) · [v1 Supplementary Table 2](https://assets-eu.researchsquare.com/files/nprot-5597/v1/supplement_0.xlsx)

The compatible Illumina RTP order `GCCTTGGCACCCGAGAATTCCA`
includes a 5′ G overhanging the 21-base RA3 contact. In the inferred
first-strand cDNA, that G remains part of RTP. RP1 binds the copied
RA5 interval and adds P5. The indexed RPI primer then pairs to the
RA3 sequence in the RP1 daughter. The copied extra RTP base is
outside the RPI contact. The two reciprocal products give a full
P5/P7-ended DNA library after AMPure recovery.

- RP1 reference: `AATGATACGGCGACCACCGAGATCTACACGTTCAGAGTTCTACAGTCCGA`.
- RPI reference family:
  `CAAGCAGAAGACGGCATACGAGAT[6 bases]GTGACTGGAGTTCCTTGGCACCCGAGAATTCCA`.
  [Illumina TruSeq Small RNA sequence table](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/TruSeq-SmallRNA.htm)

The compatible Read 1 footprint spans the copied RA5 sequence and
ends next to the eight-base UMI. The eight-base A1 barcode
(`CATCACGC`) follows the UMI, then the break-adjacent genomic DNA.
The vendor-family six-base RPI index belongs to the opposite PCR
end. The specific RPI member, custom RA3 modification order, exact
loaded sequencing primer and run-specific cycles remain open.
