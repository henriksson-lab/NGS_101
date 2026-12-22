# Phospho-seq

**Defining work:** Blair J. D. et al., "Phospho-seq: integrated, multi-modal profiling of
intracellular protein dynamics in single cells", *Nature Communications* 16, 1346 (2025),
doi:10.1038/s41467-025-56590-7, open article PMC11794950. The directory is named for this
published DOI; the bioRxiv preprint doi:10.1101/2023.03.27.534442 (which named it until
2026-10-17) is superseded and no longer supplies
active claims; earlier source-review passes that read it are history.

## Sources for the selected preparation

- Published PMC11794950 Methods, JATS text lines 213–217 (tag orders), 241–245
  (scATAC v1.1 modifications and tag PCR) and 255 (mixed-library sequencing).
  The article PDF text line 1948 confirms the hash poly(A) count.
  [Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11794950/)
- Cited ASAP-seq Methods, JATS text line 234 and MOESM1 text lines 253–256,
  print the inherited 3′-blocked BOA and BOB orders.
  [ASAP-seq](https://pmc.ncbi.nlm.nih.gov/articles/PMC8763625/)
- The November 3, 2023 Phospho-seq ATAC companion, pp. 4–6, confirms the
  manufacturer’s v1.1 route, the split of the retained material, separate
  tag PCRs and 34/8/16/34 run. The old paper link now returns 404. The
  author’s current ATAC page links the same printed edition.
  [ATAC companion](https://phospho-seq.com/post/protocol_3/PhosphoSeq_Protocol.pdf)
- 10x CG000209 Rev G pp. 36–37 (cleanup), step 4 (sample-index PCR and
  double-sided size selection), p. 45 (sequencing) and Appendix A1 p. 52
  (transposition, bead and index-PCR oligos and products). This edition
  documents the named kit PN-1000175. The study guide revision is unassigned.
  [CG000209 Rev G](https://cdn.10xgenomics.com/image/upload/v1666737555/support-documents/CG000209_Chromium_NextGEM_SingleCell_ATAC_ReagentKits_v1.1_UserGuide_RevG.pdf)

## Molecular boundary

🟢 Antibodies are click-conjugated (mTz-PEG4 antibody, TCO-PEG4 oligo; 2–4 oligos per
antibody), pooled and freed of unconjugated oligo by 40% ammonium sulfate and 50 kDa
MWCO filtration. Fixed, permeabilized cells are blocked for 30 min with 1 µg TotalSeq-A
CD298/B2M hashing antibodies and 100 µg of a 3′-blocked oligo (organoid runs also add
free TotalSeq-A spike-in oligos), pooled, stained 1 h RT with the SSB-preincubated
antibody pool, washed and resuspended in 10x nuclei buffer.

🟢 30,000 cells are tagmented (7 µl ATAC buffer B + 3 µl ATAC enzyme) and the 10x scATAC
v1.1 protocol continues with ASAP-seq changes: 0.5 µl of 1 µM each of BOA and BOB is added
to the barcoding reaction; a 5 min 40 °C step starts the GEM incubation. After silane
elution in 43.5 µl, 40 µl goes to SPRI and 3 µl is set aside. The first-SPRI supernatant
is saved: it holds the hash and antibody tags while ATAC DNA stays on the beads.

🟢 Supernatant + 32 µl SPRI (5 min), 80% EtOH, elute 42 µl EB; combine with the 3 µl
aside and split into TotalSeq-A and TotalSeq-B PCRs: 50 µl 2× KAPA HotStart ReadyMix,
2.5 µl 10 µM P5, 10 µM P7, 22.5 µl H2O, 22.5 µl input; 95 °C 3 min, 14–18 × (95 °C 20 s,
60 °C 30 s, 72 °C 20 s), 72 °C 5 min; 1.6× SPRI, elute 20 µl EB.

## Oligos (published, verbatim)

- 🟢 Hashing tag: `/5AmMC12/CCTTGGCACCCGAGAATTCCA[15 X]B` + 28 A + `*A*A` (30 A in total).
- 🟢 Antibody tag: `/5AmMC12/GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT[10 N UMI][15 X barcode][9 N UMI]GCTTTAAGGCCGGTCCTAGC*A*A`.
- 🟢 Blocking oligo: 29 N + `/3ddC/` (described as a 30-nt 3′-blocked oligo).
- 🟢 P5 `AATGATACGGCGACCACCGA`; P7 TotalSeq-A `CAAGCAGAAGACGGCATACGAGATXXXXXXXXGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA`; P7 TotalSeq-B `CAAGCAGAAGACGGCATACGAGATXXXXXXXXGTGACTGGAGTTCAGACGTGTGC` (X = i7).
- 🟢 (ASAP-seq) BOA `TCGTCGGCAGCGTCAGATGTGTATAAGAGACAGNNNNNNNNNVTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT/3InvdT/`; BOB `TCGTCGGCAGCGTCAGATGTGTATAAGAGACAGTTGCTAGGACCGGCCTTAAAGC/3InvdT/`.
- 🟢 Phospho-seq-multi only: HTO additive `CCTTGGCACCCGAGAATT*C*C`, ADT additive `GTGACTGGAGTTCAGACGTGTGC*T*C`, SI-PCR P5 `AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGC*T*C`.

The author companion prints the same RPxx and D7xx families. Its generic
P5 is `AATGATACGGCGACCACCGAGA` (22 bases), with 12–16 cycles. The published
Methods print the 20-base P5 given above and 14–18 cycles. Both orders are
prefixes of the full 29-base bead P5. The graph uses the published tag-PCR
order and models the companion as a documented alternate.
[ATAC companion, pp. 5–6](https://phospho-seq.com/post/protocol_3/PhosphoSeq_Protocol.pdf)

## How the sequencing termini are formed

- The retained mixed-end ATAC fragment carries Read 1N and Read 2N
  transposition arms. GEM fill and bead extension produce a strand
  with P5, the 16-base 10x cell barcode, Read 1N, accessible DNA and the
  Read 2N complement. The first SPRI split puts this population on
  beads. In the ATAC index PCR the kit reverse primer binds the Read 2N
  complement. This first P7-bearing copy creates the P5-side template
  for the reciprocal primer, SI-PCR Primer B. The indexed amplicon
  carries both flow-cell ends into the kit’s double-sided SPRI cleanup.
- BOA’s T30 fits the hash tag’s A30, including its two terminal
  phosphorothioate-linked A bases. The V at the end of N9V can pair with
  the adjacent B anchor. The hash copy carries an N9V bridging identifier,
  dT30, the complementary 15-base hash barcode, and the TruSeq Small RNA
  handle. This bridging identifier comes from BOA. In the separate
  hash PCR, RPxx binds the 21-base handle complement and adds 12 upstream
  bases, the 8-base i7 word and P7.
- BOB’s 22-base capture tract is the reverse complement of the printed
  antibody tag’s `GCTTTAAGGCCGGTCCTAGC*A*A` interval. The inferred copy
  carries the BOB-binding interval, the 9-base UMI part, the 15-base
  antibody barcode, the 10-base UMI part and the TruSeq DNA handle.
  D7xx binds 23 bases of that copied handle and adds its i7 and P7.
  The original tag order carries both UMI parts.
- Both tag products have the PN-2000210-compatible P5, cell barcode
  and Read 1N end because the bridge carries the rest of the Read 1N
  region. In both tag PCRs, the first indexed copy exposes the
  complementary P5 region. Extension from the published short P5
  order reconstitutes the full bead-derived end. SPRI selection
  retains the indexed products. Both aliquots come from the mixed
  42 µL plus 3 µL pool, and each drawing tracks the tag type amplified
  by its corresponding P7 primer. Exact bridge occupancy and the yield
  of any individual tag from either contribution remain open.

## Sequencing

The published NextSeq 550 run pools 65% ATAC, 25% ADT and 10% HTO.
Its Read 1/i7/i5/Read 2 cycle order is 34/8/16/34. The serially acquired
read positions are source-compatible inferences in the diagram.

- ATAC Read 1 and Read 2 enter opposite ends of the accessible-DNA
  fragment. Cell Ranger ATAC consumes the paired genomic reads and cell
  barcode.
- In the compatible ADT layout, Read 2 cycles 1–10 cover one UMI
  component, cycles 11–25 cover the antibody barcode, and cycles 26–34
  cover the other UMI component. Read 1 begins from the BOB-capture side.
- The compatible HTO Read 1 first covers the 10-base bridging identifier
  and then dT. The opposite-end sequence carries the hash barcode.
  The mixed-run cycle counts and RPxx order do not establish the
  native HTO i7 and Read 2 sequencing oligos. The physical i7 interval
  and both termini are still fixed by the PCR product.
- The compatible i5 route reads the 16-base cell barcode in all three
  views. Instrument orientation determines how i5 appears in the data.
  Exact i7 members for a selected pool remain open. The study matches
  tag reads to tag references using alevin.

Phospho-seq-multi uses separate preparation and readout. Its published
Methods report BOB without BOA, TSA capture by direct poly(A) priming,
additives during preamplification, 50/8/16/86 ATAC and ADT sequencing
with eight dark i5 cycles, and 40/8/44 cDNA readout. The ATAC-only map
here follows the three libraries above.
[Published Methods, Phospho-seq-multi](https://pmc.ncbi.nlm.nih.gov/articles/PMC11794950/)

## Remaining source questions

The study does not identify a historical revision or lot for every
10x stock used. The guide supports the depicted compatible kit structure,
and the bridge topology is inferred from the source-printed oligos rather than
a study-specific structural assay. The direct CITE-seq conjugation protocol
cited in the article remains unavailable at its original WordPress URL.
Its scope is preparation of the antibody–oligo conjugate before this
diagram’s selected input. No missing-information claim is accepted.
