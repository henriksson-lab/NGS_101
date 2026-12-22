# HiCAR — research notes

Wei et al., *Molecular Cell* (2022),
[doi:10.1016/j.molcel.2022.01.023](https://doi.org/10.1016/j.molcel.2022.01.023).

## Sources read

- 🟢 The defining article and STAR Methods (PMCID: PMC8934281).
- 🟢 The published supplements retrieved 2026-12-20 from the Elsevier CDN (PII
  S1097276522000983): Document S1 (`mmc1.pdf`, figures and detailed protocol) and
  Table S1 (`mmc2.xlsx`, oligonucleotides). The PMC author-manuscript copies remain
  behind the PMC download gate; the published versions are used.
- 🟢 The authors’ expanded protocol, Lu et al., *Current Protocols* (2023),
  [doi:10.1002/cpz1.899](https://doi.org/10.1002/cpz1.899), read for version history only.

The defining molecular boundary is the 2022 CviQI/NlaIII implementation with the
oligos printed in its Table S1. The expanded 2023 protocol changes the first digest to
MseI and uses a different HiCAR7-iN adapter family; neither change is projected
backward onto this page.

## Defining oligos (published Table S1)

- 🟢 BfaI-truseqR1-pmeI-nextera7 (adapter) `/5Phos/TAAGATCGGAAGAGCGTCGTGTttaaaCGGAGATGTGTATAAGAGACAG`.
- 🟢 Tn5MErev (adapter) `/5Phos/CTGTCTCTTATACACATCT`.
- 🟢 TruseqR1 (splint oligo) `ACACGACGCTCTTCCGATCT`.
- 🟢 NEB primer i501 `AATGATACGGCGACCACCGAGATCTACACTATAGCCTACACTCTTTCCCTACACGACGCTCTTCCGATCT`.
- 🟢 Nextera-pcr-i7-10-L `CAAGCAGAAGACGGCATACGAGATCAGCCTCGGTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG`.

How they interlock (computed in `tools/chem.py`):

- 🟡 Tn5MErev is the reverse complement of the adapter’s 3′ 19-nt mosaic end, so the
  loaded adapter has a duplex mosaic end and a 30-nt single-stranded 5′ flank.
- 🟡 The splint is the reverse complement of adapter bases 3–22. Annealed, it leaves
  the adapter’s 5′ TA single-stranded, compatible with the TA overhang CviQI (G^TAC)
  leaves on a cut partner. The adapter bases between the splint and Tn5MErev
  (TTAAACGG) are single-stranded until the T4 DNA polymerase fill-in.
- 🟡 The adapter carries the PmeI site GTTTAAAC across the splint site and the lower-case
  `ttaaa`. Document S1 step 42 states that PmeI digests the Tn5 adapter and linearizes the
  circle; the blunt cut leaves the TruseqR1 site at one end and CGG plus the mosaic end
  at the other.
- 🟡 NEB i501 ends in the splint sequence and Nextera-pcr-i7-10-L ends in the adapter’s
  CGG plus mosaic end, so both prime inward on the PmeI-linearized contact. Read 1
  therefore begins with the adapter TA before the CviQI-cut partner, and the NlaIII
  circularization junction lies between the two genomic regions.
- The 2023 HiCAR7-i0 string (`/5Phos/taGGTCTGAGTTCGCACAAAGGGAAGAGCGTCGTGTGGAGATGTGTATAAGAGACAG`)
  lacks the PmeI site and is a later design; it is retained only as version history.

## Construct-changing steps

1. 🟢 Crosslink 30,000–100,000 cells and tagment accessible chromatin with Tn5 loaded
   with the engineered HiCAR7 adapter.
2. 🟢 Digest nuclei with 100 U CviQI for 2 h at room temperature in the presence of
   TruseqR1 splint (Document S1 step 18), then perform in-situ T4 ligation for 4 h. The adapter’s single-stranded
   flank is thereby joined to spatially proximal restriction-cut genomic DNA.
3. 🟢 Reverse crosslinks, purify DNA, and use T4 DNA polymerase plus dNTPs for 30 min at
   room temperature to repair the staggered Tn5 gaps.
4. 🟢 Digest with NlaIII for 1 h at 37 °C, purify, dilute DNA to 1 ng/µl and circularize
   by intramolecular T4 ligation for at least 2 h at room temperature.
5. 🟢 Treat the purified circle pool with PmeI for 1 h at 37 °C, which cuts the
   adapter and linearizes each circle (Document S1 step 42), then perform
   12-cycle Q5 PCR with the splint-side and mosaic-end-side primers
   (defining Methods, “Step 5. PmeI digestion and PCR”). The source does not
   identify every PmeI cleavage product. PCR yields the final linear
   flow-cell-compatible library.

## Reads

🟢 Read 1 derives from CviQI-digested interacting genomic DNA. Read 2 derives from the
Tn5-tagmented accessible anchor. Thus a pair is asymmetric by design: R2 supports the
one-dimensional open-chromatin signal and R1 supplies its spatial partner. The i501 and
i7-10-L sequences provide the two sample indexes; no UMI or cell barcode is present.

## Bounded source check — 2026-10-17

Read the published defining article (PMC8934281 author-manuscript JATS): Design
text line 84, transposome assembly 192, detailed Steps 1–5 198–216 and
Figure S3 caption 284. Read later published author protocol PMC10575683
Tables 1/2 (1388–1446), adapter assembly (398–422), overview 434 and changed
MseI/splint2 digest 682. Ran the bundle oligo scraper and followed HiCAR7-i0
and both PCR-primer hits to those tables. These are two originals, not two
independent audit readers. No chemistry facts were taken from upstream drawings.

Added source-stated EDTA stop/wash/SDS–Triton preparation, T4 polymerase heat
inactivation, 0.9X SPRI recovery after NlaIII, purification after circularization,
and final 300–750-bp gel extraction. Named T4 DNA ligase and Q5. Recovery steps
remain summaries where exact chemical states are unresolved. Candidate Tn5
products are unresolved downstream fates, not physically discarded just for
lacking a selected anchor configuration. Gel exclusion has a represented separation.

The original Table S1 PDF and other supplement workbooks remain manifest manual
entries, so no identity equivalence with the later oligo table is asserted.
HiCAR7-i0 and the two PCR primers are shown with explicit later-source provenance;
the compatible final arms are inferred. The source names original primers i501
and i7-10-L, but matching names alone does not verify exact variant equivalence.
The older 20-nt splint string is retained only as a historical module constant,
removed from the displayed oligo list and its unsupported transcription check.
PCR geometry is unavailable on the actual PmeI-treated template; exact landing
on an illustrative final amplicon does not validate inverse PCR from that template.
Removed assumed 150/8/8/150 acquisition counts. R1/R2 roles are source-supported;
exact acquired cycle counts and index configuration remain open.

Deferred: original 2022 Table S1 and remaining supplements, exact transferred
adapter/splint and junction geometry (including PmeI/NlaIII ends), historical
Tn5/predecessor 4C/vendor originals, complete off-product propagation and selected
study run. Do not substitute the later MseI method or call the unavailable
original oligos confirmed absent. This is a capped pass, not complete validation.

### Post-tagmentation nuclear recovery

The published workflow separates the EDTA stop and BSA wash from SDS
treatment. After SDS treatment, the nuclear RNA supernatant is saved
for a separate library. The recovered pellet continues through Triton
quenching and the NEBuffer wash before CviQI. The schematic now shows
those physical fates. Occupied tagmented ends and the molecular
composition of the wash fractions remain open.
[Study STAR Methods, steps 1–2](https://pmc.ncbi.nlm.nih.gov/articles/PMC8934281/)

### PmeI-to-PCR handoff

The [2022 HiCAR Methods, steps 4–5](https://pmc.ncbi.nlm.nih.gov/articles/PMC8934281/) elute the cleaned circularization reaction in 16 µL, take 14 µL into the PmeI digest, and add the inverse-PCR reagents to that same mixture. The schematic now shows the selected aliquot, remaining eluate and PCR reagent additions. The exact Table S1 oligo orders and occupied contacts remain unresolved.

### Contact recovery after proximity ligation

The defining Step 3 specifies pelleting the nuclei and discarding the
supernatant, reversing crosslinks in the retained fraction, then
recovering DNA by ethanol precipitation and an ethanol wash. The
schematic now shows those operations separately and carries the
recovered contact preparation into T4 DNA polymerase gap filling.
The exact molecular composition of the removed fractions remains open.
[Study STAR Methods, Step 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC8934281/)

### Preparative gel and library extraction

The defining Step 5 recovers products in the 300–750 bp interval by gel extraction using Zymo D4002. The diagram separates gel selection from kit recovery, then sends the recovered DNA to sequencing. The native 2022 adapter and primer assignments remain unresolved. [Study STAR Methods, Step 5](https://pmc.ncbi.nlm.nih.gov/articles/PMC8934281/).

## Source follow-up

The defining 2022 STAR Methods Step 5 names Zymo D4002 for recovering the 300–750 bp library interval. Zymoclean D4002 manual 1.2.1 describes dissolution of the excised agarose followed by Zymo-Spin binding, washing and elution. The page now shows these as reference workups. The study manual revision, Table S1 and native primer contacts remain open. [Zymo manual](https://files.zymoresearch.com/protocols/_D4001T_D4001_D4002_D4007_D4008_Zymoclean_Gel_DNA_Recovery_Kit_ver_1_2_1_LKN-SW_.pdf#page=4).

The deposited GM12878 HiCAR replicate 1 links to a paired DNBSEQ-T7 run averaging 200 bases per spot. The diagram records the biological read pair and keeps the index primer sites as conditional molecular references without assigning index cycles to that run. Native 2022 Table S1 associations remain open. [GSM4977255](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4977255) · [SRR19355492](https://www.ncbi.nlm.nih.gov/sra/SRR19355492)

### Published Table S1 — 2026-12-20

The published Elsevier supplements (Document S1 and Table S1) were retrieved directly
from the publisher CDN and recorded in the source manifest. Table S1 resolves the
earlier gated-supplement blockers: the schematic now draws the defining adapter,
Tn5MErev, the TruseqR1 splint on the adapter flank, and exact inward PCR sites for the
two printed primers on the PmeI-linearized contact. Earlier statements above about the
gated Table S1 and later-source representatives are historical. Still open: base-level
NlaIII and CviQI junctions, index acquisition and per-mate cycle counts. A second
independent pass on the published supplements is still needed.
