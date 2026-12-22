# NanoSeq — research notes

Defining source: Abascal *et al.*, "Somatic mutation landscapes at single-molecule
resolution", *Nature* 593, 405–410 (2021),
[10.1038/s41586-021-03477-4](https://doi.org/10.1038/s41586-021-03477-4).

## Sources read

- The published article text is behind the publisher page (manifest row `(manual)`); not read.
- Accepted author manuscript (Cambridge repository 1810/319175; local
  `author_manuscript.pdf.txt`): Results lines 264–279 (fragmentation and ddBTP A-tailing),
  Methods "BotSeqS and NanoSeq library preparation protocols" lines 1268–1369, "DNA
  quantification, dilution and PCR amplification" lines 1370–1386 and 1461–1464, and the
  read-processing Methods lines 1590–1622.
- Published Supplementary Information (Springer MOESM1): Note 2 (restriction-enzyme choice,
  lines 63–74), Note 3 (Mung Bean alternative, lines 76–110), Note 4 (modified A-tailing,
  lines 111–128). Supplementary Table 3 (MOESM3 sheet "SupTable3 – Restriction enzymes")
  lists the candidate enzymes only.
- The oligo scraper's hits in MOESM3 are indel alleles from Supplementary Table 6, not oligos.
- The author manuscript cites "Supplementary Note 3" for the dATP/ddBTP mix. In the
  published Supplementary Information that topic is Note 4. This is an ordinary numbering
  change between versions, not a published discrepancy.

## Evidence used

- 🟢 Input: 10 ng genomic DNA (or LCM sections in 20 µl) bound with 100 µl of a 50:50
  water/AMPure XP mix, then on-bead fragmentation with 0.5 µl 5 U/µl HpyCH4V in CutSmart
  (25 µl, 37 °C, 15 min), followed by a 2.5x AMPure cleanup.
- 🟢 HpyCH4V was chosen from 14 candidate 4-bp cutters for its genome and coding coverage.
  AluI and HpyCH4V leave blunt ends (SI Note 2). HpyCH4V cuts at TGCA, so read ends begin
  with `TCA` after the adapter (Methods).
- 🟢 A-tailing: 15 µl reactions with Klenow fragment (3'→5' exo-) in NEBuffer 4 and
  either 1 mM dATP or 1 mM equimolar dATP/ddBTPs, at 37 °C for 30 min. With ddBTPs present,
  extension from an internal nick stops at an incorporated ddBTP, making that strand
  unamplifiable (SI Note 4).
- 🟡 This repository previously called this step "restrictive end repair". The sources
  describe restriction fragmentation without end repair, followed by modified A-tailing.
  The model now uses the source's step.
- 🟢 Ligation: the A-tailing product is added to 22.4 µl of mix with 0.33 µl 15 µM xGen
  Duplex Seq Adapters (IDT 1080799) and 0.56 µl 400 U/µl T4 DNA ligase, at 20 °C for 20 min.
  This is followed by a 1x AMPure cleanup.
- 🟢 Quantification: KAPA library quantification (KK4835) with two added HPLC-purified
  primers (NanoPCR1 and NanoPCR2 in the published Methods; no modifications printed). These are
  qPCR oligos, not the PCR primers used to amplify the library.

```
{{oligo: nanoseq_chem.NANOQPCR1}}
{{oligo: nanoseq_chem.NANOQPCR2}}
```
- 🟢 The library is diluted to the target amount (typically 0.3 fmol) and amplified in 50 µl
  with NEBNext Ultra II Q5 Master Mix and dried UDI-containing PCR primers. Cycling is
  98 °C, then 98 °C 10 s / 65 °C 75 s, with 10–16 cycles depending on input. Two consecutive
  0.7x AMPure cleanups follow, and reads are 150 bp paired-end (HiSeq2500, HiSeqX, NovaSeq).
- 🟢 Read structure: reads begin `NNNTCA` or `NNNXTCA`. `NNN` is a 3-nt random barcode, `X`
  an optional spacer, `T` the adapter overhang, and `CA` the HpyCH4V end. Four adapter
  bases are clipped.
- 🟢 The exact NanoqPCR1/2 sequences remain assay reagents. They do not establish the full ligated xGen strands or production UDI primer architecture.
- 🟡 The partial endpoint preserves the positive `NNN`–`T`–`CA…TG`–`A`–`nnn` no-spacer core between the cited primer-derived ends and unassigned intervening spans. The optional spacer is a separate source-reported alternative, not a fixed extra base in every molecule.
- 🟡 Native adapter strands, UDI index widths and complete sequencing-primer geometry remain unassigned in this bounded pass. The source-positive 150-base biological reads are declared without inferring index acquisition. Restriction-derived 5′ phosphate is an enzymology inference, distinct from the printed reaction recipe.

## Variants not drawn

- BotSeqS comparison libraries: sonication to 450 bp and direct ligation (Methods).
- Mung Bean NanoSeq: sonication, Mung Bean nuclease, T4 PNK, then dATP/ddBTP A-tailing
  (Methods; SI Note 3).
- The no-ddBTP NanoSeq condition (plain dATP).

## Open questions

- The cited [Protocol Exchange v1](https://doi.org/10.21203/rs.3.pex-1298/v1)
  specifies both dried UDI primer families, including their 3′ terminal
  phosphorothioate bond and unassigned barcode window.
- IDT xGen Duplex Seq Adapter documentation, for the strand sequences and the spacer
  design.
- The two versions were compared for the analytical qPCR reagents. Broader comparison remains deferred.

## Protocol boundary

NanoSeq is not Nanopore sequencing. It is a distinct Illumina rare-variant protocol and
does not replace the general Duplex Sequencing page.

## Bounded native-graph migration, 2026-10-18

Two originals were inspected: the identity-verified accepted manuscript, library preparation/quantification/PCR Methods (text 1268–1422, final cleanup 1461–1464) and read processing (1590–1626), plus published Supplementary Information Notes 2–4 (60–128). The mandatory bundle scraper ran; its oligo pointers were verified in these originals. Other workbook alleles are not reagent oligos. No additional originals were chased.

The graph now owns its source-specific states without a shared recipe selector or length-imposing RNA helper. HpyCH4V and dA-tail scenes preserve source-known terminal bases around an insert of unknown molecular length. Both qPCR and production PCR receive their actual native adapter-ligated precursors. A separately sampled 1:500 assay aliquot produces analytical amplicons; the retained stock proceeds to the molecular bottleneck. qPCR amplification is not treated as an unchanged production molecule. The candidate ddBTP-terminated nick has a blocked 3′ end and remains unresolved rather than physically discarded.

Exact historical xGen1080799 strands, study UDI members and widths, sequencing-primer sites and optional spacer allocation remain deferred. No publication-absence conclusion is accepted.

## Published PCR evidence

The [Nature version of record](https://public.websites.umich.edu/~zhanglab/clubPaper/05_27_2021.pdf#page=8)
prints analytical NanoPCR2 as `GTGACTGGAGTTCAGACGTGTG`. The accepted
manuscript and Protocol Exchange v1 print the shorter
`GTGACTGGAGTTCAGACGTG`. The diagram uses the Nature value for the
qPCR reagent and flags the difference. The stock used in the experiments
remains unverified.

The production PCR input is the diluted, ligated library stock. The
cited Protocol Exchange v1 primer patterns define the expected
primer-derived ends around the previously established duplex barcode
core. Its oligos are separate from the qPCR assay reagents. The historical
xGen adapter sequences, precise template footprints and the intervening
arm-to-barcode spans remain open. No index width or sample member is assumed.


## Analytical primer stock

The study identifies KK4835 and adds two study primers to the supplied
premix. The Roche data sheet identifies KK4835 as the ABI Prism mix and
prints the two shared Illumina quantification primers. The reported study
instrument is a LightCycler 480. The model preserves that instrument and
kit combination, the separate standard wells and the study-added primer
orders. Native contacts of these four primers on the pre-index ligated
library remain open. [Roche KR0405 v8.17, pp. 1–2](https://rochesequencingstore.com/wp-content/uploads/2017/10/KAPA-Library-Quantification-Kit-for-Illumina.pdf)

## Adapter arms and qPCR amplicon (2026-12-20)

🟡 IDT does not print the xGen Duplex Seq Adapter (1080799) strands in
the sources read. Under the 2026-12-20 standard-chemistry rule the model
now draws TruSeq-type arms, inferred from three source facts. The
published NanoPCR1 and NanoPCR2 qPCR primers are the 5′ parts of TruSeq
Read 1 and Read 2. The Protocol Exchange UDI primers end in the full
TruSeq Read 1 and Read 2 sites. Reads start directly with the NNN barcode.
The adapter top strand is drawn as Read 1–NNN–T-3′ and its partner as
NNN′ followed by the Read 2 complement. Their 13-base stems pair and the
forks stay single-stranded. The former "left/right unresolved span"
placeholders in the final library are removed. The qPCR product is now
drawn as the NanoPCR1–NanoPCR2 amplicon across the barcode core
(`{{= sum(len(p.top) for p in chem.QPCR_AMPLICON if not p.is_role_token()) }}` bases plus the genomic insert).
The exact IDT adapter strands, any modifications and the UDI index
widths remain open.
