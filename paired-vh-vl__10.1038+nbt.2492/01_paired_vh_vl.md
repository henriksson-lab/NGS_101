# Paired VH:VL — physical linkage of antibody-chain amplicons

DeKosky et al. (2013), *High-throughput sequencing of the paired human immunoglobulin heavy and light chain repertoire*, [10.1038/nbt.2492](https://doi.org/10.1038/nbt.2492).

## Bounded sources inspected

Two originals were read: the published-version text available as
`nbt.2492_PMC3910347.xml.txt`, Results overview (paragraph 71), and Online Methods,
Analysis of memory B-cell VH:VL pairings in response to seasonal influenza
vaccination (paragraphs 103–107); and the published supplement
`nbt.2492_41587_2013_BFnbt2492_MOESM35_ESM.pdf.txt`, Supplementary Figure 1 and
Tables 5–7; the rendered original Supplementary Figure 1 (PDF page 2, printed
page 10) was inspected as well. The available article XML is a **final-version author manuscript**;
this provenance is not equated to a preprint. Its Methods was compared with the
published supplement for the reported linkage architecture. The source-bundle
oligo scraper was run. Large supplementary sequencing-result tables are data,
not experimental primer authority; one >10 MB result table was automatically
skipped by the scraper, not judged irrelevant by an absence audit.

## Source-defined native pairing

🟢 Cells settle into 125-pL microwells. Poly(dT) magnetic beads capture mRNA after
lysis under a dialysis membrane. Beads are recovered and washed before they are
emulsified with Quanta OneStep Fast RT-PCR mix and the Table 5 primer pools.
RT is followed by overlap-extension PCR, linking heavy and light chains from the
captured material. After bulk mineral oil removal, three diethyl ether extractions
break the emulsion and recover the aqueous fraction. A SpeedVac removes residual
ether before silica-column binding and two washes. A 4 µL aliquot of the 40 µL
nuclease-free water eluate enters nested PCR with the Table 6 primers, followed by
gel purification.

🟢 The approximately 850-bp product runs from N-terminal CH1 through VH, the
linker, VL and the N-terminal Cκ/Cλ region. Paired-end MiSeq 2×250 sequencing
interrogates the terminal CDR-H3/CDR-L3 portions. Separate VH/VL amplifications
(Table 7) are an optional branch for upstream variable-region information; they
must not be substituted for the linked-repertoire branch. This is physical
chain linkage, rather than separate chains associated only by a cell barcode.

## Complementary overlap tails

The graph follows heavy-chain and light-chain copies from the same emulsion PCR through a paired intermediate into one derived linked strand. The check covers the local 17-base overlap. The variable and constant-region flanks remain schematic.

🟢 Table 5 heavy-variable primers start with `TATTCCCATGGCGCGCC`; light-variable
primers start with `GGCGCGCCATGGGAATA`. Their reverse-complement relationship is
computed in the local model. Supplementary Figure 1 describes priming of first
strands, incorporation of complementary tails, denaturation, annealing and
extension to generate the linked product. No biological V(D)J sequence is
invented to demonstrate a complete source-derived receptor.

🟢 Representative Table 5 oligos (written 5′→3′):

| Primer | Sequence |
|---|---|
| CHrev-AHX89 | CGCAGTAGCGGTAAACGGC |
| CLrev-BRH06 | GCGGATAACAATTTCACACAGG |
| hVH4-DP63-fwd-OE | TATTCCCATGGCGCGCCCAGGTGCAGCTACAGCAGTGGG |
| hVK5-fwd-OE | GGCGCGCCATGGGAATAGCCGAAACGACACTCACGCAGTCTC |

These representatives do not replace the full degenerate primer pools. Many
other Table 5 sequences contain IUPAC positions that must remain degenerate if
modelled. A complete primer-table transcription and family-site coverage audit
remain deferred; inspected sequences are not an absence claim.

## Current model scope and deferred targets

The local representation models bead capture, emulsion RT/linkage, recovery,
nested PCR and gel selection. A primer-tail overlap can be checked without
claiming transcript-dependent amplification specificity or correct single-cell
pairing. Exact chain templates and nested primer landing bases are not drawn;
the sequencing adapters are read-backed (see below). A source-limited handoff to
sequencing is explicit; no generic ligation/tagmentation kit is invented.

Deferred: full rendered Tables 5–7 comparison; remaining
article/supplement sections; underlying cited repertoire primer methods
(references 3 and 25) and exact inheritance scope; complete sequencing-library
adapter/primer procedure; optional separate-chain and expression-validation
branches; independent review. PMC manual-download rows are not evidence that a
published counterpart is absent: the published MOESM35 PDF was obtained directly.
No missing-information claim is accepted.

The rendered Supplementary Figure 1c explicitly shows a complementary-strand
**by-product**. The graph carries this material class copresent through recovery and leaves its downstream molecular fate unassigned; it does not silently isolate or discard it before workup, or claim the gel quantitatively removes it. This limitation is displayed by the graph renderer. The local
linkage reference checks the two primer tails and retains one overlap, while
chain bodies/lengths are schematic placeholders, not a source-defined receptor.

## Public preparation page

The public page uses actual copresent reaction-stock provenance for Table5 components, with no extra CHrev/CLrev dose. Source coproduct classes enter recovery with linked material and may persist later. Actual4µl of40µl recovered cDNA is selected for nested PCR; no unsourced QC is added. Receptor-body placeholders are symbolic and inferred by default, with no assigned biological gene lengths. The full downstream library remains an unassembled positive sequencing handoff.


The published memory B-cell Methods report paired-end MiSeq sequencing of the gel-extracted linked preparation. The graph separates delivery to that instrument from the unresolved molecular finishing of the selected material.

The first PCR now shows separate first-strand contributors before their tails can pair. The linked reference first appears after extension and persists through recovery and the nested-PCR split, where the primer footprints remain unresolved.

## Healthy-donor IgG+ library and archived read pairs

The open route follows the two healthy-donor IgG+ analytical libraries through
the reported 35-cycle nested PCR, gel extraction and MiSeq. The known central
linkage interval stays visible through the handoff. Figure 1e shows the linked
product entering paired-end sequencing. The physical adapters, exact
sequencing-primer contacts and which mate reports which chain remain open.
[Published article, Figure 1 and Online Methods](https://www2.egr.uh.edu/~nvaradar/Pubs/2013/DeKosky_NatBiot.pdf)

The paper reports 2 × 250. Submission SRA061316 identifies IgG+ donor 1
(SRX203002/SRR611538, 1,046,575 pairs) and donor 2 (SRX203003/SRR611539,
1,206,350 pairs). For each run, the official experiment XML describes
two 251-base application reads in 502-base spots, with the archived
forward and reverse reads starting at coordinates 1 and 252. These
are archive coordinates. The historical trimming and the one-base
difference from the published read length remain unassigned.
[NCBI experiment metadata](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=270372,270373&retmode=xml)

## Outer adapters and nested primers (read-backed, 2026-12-20)

- 🟢 Supplementary Table 6 prints the nested primers, including
  hIgG-all-rev-OEnested `ATGGGCCCTGSGATGGGCCCTTGGTGGARGC`,
  hIgKC-rev-OEnested `GTGCGGCCGCAGATGGTGCAGCCACAGTTC` and
  hIgLC-rev-OEnested `GTGCGGCCGCGAGGGYGGGAACAGAGTGAC`. They carry no Illumina sequence.
- Neither the article nor the SRA records name a library kit. The article cites no
  library-preparation method for the MiSeq step; ref. 25 (Lim et al. 2010) is a V-gene
  primer-design citation, outside the adapter route.
- 🟡 Bounded read check (first 20,000 spots of SRR611538 and SRR611539; reads and
  manifest under `$CHEM_DATA/reads/paired-vh-vl__10.1038+nbt.2492/`, outside the repository).
  Read starts in both mates are the 5′ ends of hIgG-all-rev-OEnested (~5,000 per 20,000 in Read 1) and
  hIgKC/hIgLC-rev-OEnested; IgA and IgM nested primers appear in at most five reads. Read 1
  read-through (1,769 of 1,783 occurrences preceded by A) is
  `A`+`GATCGGAAGAGCACACGTCTGAACTCCAGTCAC`+6-nt index+`ATCTCGTATGCCGTCTTCTGCTTG`
  (index `CTTGTA` in SRR611538, `ACTGAT` in SRR611539). Read 2 read-through is
  `AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATT`. These are TruSeq-type
  single-index adapters with an insert-terminal dA. Both chain orientations appear at Read 1, which fits non-directional
  ligation. The page draws this read-backed library as INFERRED, using the standard
  TruSeq Read 1 arm on the P5 side (the read-through supplies the P5 complement) and the
  IgG/kappa example in one orientation. The end repair, A-tailing and ligation reactions
  themselves are not described by the source, so the handoff stays a single
  source-limited step. The physical adapter oligos and their supplier are still unknown.
- The nested PCR now uses the Table 6 primers as inputs (hIgG-all; hIgKC/hIgLC). Its
  product ends are those primer sequences. Their constant-region landing bases are not
  drawn.
