# CUTAC — source-owned molecular model

CUTAC uses antibody-tethered pA(G)–Tn5 under low-salt conditions to favor accessible DNA near transcription-associated nucleosomes. The antibody-to-accessible-site connection is spatial, not a covalent molecular bond.

## Original sources and scope

- 🟢 [Henikoff et al., eLife (2020)](https://doi.org/10.7554/eLife.63274), original Methods, identifies in-house pA–Tn5 and commercial Epicypher pAG–Tn5 separately. Low-salt options vary between experiments. Its post-tagmentation route is SDS release, Triton neutralization, gap filling/PCR and post-PCR SPRI cleanup.
- 🟢 Linked [in-house loading protocol 8yrhxv6](https://doi.org/10.17504/protocols.io.8yrhxv6), November 26, 2019, integer29425: original table prints the complete three loaded strands, including the MErev phosphate. The anonymous public API preserves whole table cells that are fragmented by PDF extraction.
- 🟢 Linked [CUT&Tag-direct with CUTAC Version2](https://doi.org/10.17504/protocols.io.bmbfk2jn), September18,2020, integer42055: materials and PCR sections specify custom Buenrostro primers and explicitly say **“Do not use Nextera or NEBNext primers.”** The PCR step permits universal **or** barcoded i5 with uniquely barcoded i7.
- 🟢 Cited [Buenrostro2015](https://doi.org/10.1038/nature14590) original MOESM36 workbook prints the custom indexed PCR families. Their source-specific arms overlap the in-house ME-A/B adapters. Shared canonical sequence names do not make the full custom PCR oligos interchangeable with a vendor kit's primers.

## Loaded oligos: in-house branch only

All strands are written 5′→3′, with source modification retained:

ME-A: `{{= cutac.ME_A }}`

ME-B: `{{= cutac.ME_B }}`

MErev: `/5Phos/{{= cutac.ME_REVERSE }}`

These source-known oligos enter the graph as an annealed pool. The original publication's commercial pAG–Tn5 input is a distinct reagent; this in-house table does not assign its loaded molecular contents or historical kit version.

## Conditional assembly and validation

🟡 The represented branch combines the cited in-house adapter pool with the permitted **barcoded-i5** custom PCR family. The selected i5/i7 members and their sample assignment are unassigned. The universal-i5 alternative is not silently converted into a variable sample barcode.

🟡 A/B, A/A and B/B fragment-end assemblies are inferred possibilities, not measured product frequencies or asserted dimer pairings. Same-end products remain explicit unresolved terminals; no absolute amplification impossibility or physical discard is asserted.

The graph follows the CUTAC release/neutralization route before gap filling and PCR. 🟢 Article Methods and Version2 steps35–45: after tagmentation the beads are magnetized, the liquid withdrawn and the beads washed in 50 µL 10 mM TAPS pH 8.5, 0.2 mM EDTA; 5 µL 0.1% SDS (article: plus 10 µL TAPS) releases pA(G)–Tn5 at 58 °C (Version2: 1 h); 15 µL 0.67% Triton X-100 neutralizes; 2 µL each 10 µM i5/i7 primer and 25 µL non-hot-start NEBNext 2× master mix are added; Version2 cycles 58 °C 5 min and 72 °C 5 min (gap filling), 98 °C 30 s, then 12 cycles of 98 °C 10 s / 60 °C 10 s and 72 °C 1 min; clean-up uses 65 µL (1.3 vol) SPRI slurry, 80% ethanol washes and (article) elution in 20 µL 1 mM Tris-HCl pH 8, 0.1 mM EDTA. The TAPS wash and both discarded liquids are graph steps. It does not import the earlier CUT&Tag extraction sequence. Exact inward binding of the declared custom PCR arms is recomputed on the conditional A/B template; this validates that assembly, not its selection in every experiment.

The article reports paired-end HiSeq2500 Turbo sequencing. The model does not assign exact loaded sequencing-primer oligos, acquired cycle counts or index orientation from PCR-site architecture alone.

## Remaining source work

The audit remains in progress. The original dataset workbook supplies metadata and names additional extraction-protocol files; those names need source-identity checks. The transparent-reporting form points to the analysis tutorial. Linked nuclei-preparation and precursor methods also need their bounded original-source checks. A commercial reagent's unassigned contents and selected indexes are model questions, not invented unavailable specification documents or confirmed publication-wide absence.

## Native DNA entering the initial extension

The selected in-house A/B product now shows the two adapter-bearing transfer strands and the recessed 3′ ends created by the canonical Tn5 stagger. The genomic bases are symbolic. The same precursor is carried through the TAPS wash and SDS release to the two initial gap-filling holds named in CUTAC Version 2. Nontransfer adapter-strand occupancy remains unresolved. [CUTAC paper](https://doi.org/10.7554/eLife.63274), [CUTAC Version 2](https://doi.org/10.17504/protocols.io.bmbfk2jn), [primary Tn5 study](https://doi.org/10.1093/nar/26.8.1927)

🟢 Published Methods report a 2 µL aliquot of the cleaned eluate for Agilent 4200 TapeStation analysis, followed by mixing the barcoded libraries for paired-end HiSeq 2500 sequencing on a two-lane Turbo flow cell. Version 2, step 50, specifies capillary electrophoresis for library size distribution and concentration. Its PE25 example and recommendation do not assign cycle counts to every published experiment.

The SPRI cleanup now follows DNA on the magnetic bead fraction before washing and transferring the eluate for QC. The article specifies 20 µL 1 mM Tris-HCl with 0.1 mM EDTA, which the model uses. Version 2 step 47 specifies 22 µL 10 mM Tris-HCl and documents the magnetic separation and wash order. [Published Methods](https://elifesciences.org/articles/63274) · [CUTAC Version 2, steps 42–49](https://doi.org/10.17504/protocols.io.bmbfk2jn)

### Conditional paired sequencing contacts

The fixed A and B arms and the permitted Buenrostro PCR products put both
compatible sequencing-primer intervals immediately ahead of the genomic
overhangs. The checked diagram shows those windows on the selected A/B
library. It does not assign the actual sequencing primer stocks, acquisition
mask or kit index members. The detailed protocol's exclusion of Nextera and
NEBNext PCR primers remains in force for PCR.
[Defining CUTAC Methods](https://doi.org/10.7554/eLife.63274) ·
[Author protocol](https://doi.org/10.17504/protocols.io.bmbfk2jn)

## Prose limits made specific (2026-12-20, round 2026-12-20-unresolved-primers)

- 🟡 Same-end (A/A, B/B) fragments: computed from the declared primer arms, only one of
  the two Buenrostro primers can copy such a fragment, so any product carries P5 or P7 at
  both ends and lacks the P5/P7 pair for paired-end clustering. 🔴 The CUTAC sources do not
  report their abundance or whether they are removed; the page now says exactly this.
- 🟡 The readout now declares the standard Nextera Read 1 and Read 2 sequencing primers
  (Illumina adapter sequences), inferred vendor chemistry matching the Buenrostro S5/S7 + ME
  arms; their contacts are drawn on the final library. 🔴 The article does not report cycle
  counts or whether index reads were acquired.
- 🔴 Index members per sample are not reported; i5/i7 windows stay N8 placeholders with that label.
- The stale source-oligo exception for the in-house adapter pool was removed: the text twin
  now matches the pool strands directly.
