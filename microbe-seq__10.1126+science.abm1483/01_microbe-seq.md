# Microbe-seq — research notes

Defining source: Zheng et al., 2022, *High-throughput, single-microbe genomics with strain resolution, applied to a human gut microbiome*, Science, [doi:10.1126/science.abm1483](https://doi.org/10.1126/science.abm1483).

## Sources read

- 🟢 Published *Science* article, [author-lab mirror](https://drive.google.com/uc?export=download&id=1YP9OvFHr0qXfHCGFUQTZCwvKl3sQNU_M), archived as `source_pdf_1c29fef2fbc25eb3129e.pdf`. The current pass checked the published Methods, Sequencing, against the preprint read layout.
- 🔴 Published Table S8 and the supplement remain unverified. The publisher supplement route returned HTTP 403. The previously indexed OSTI copy is the bioRxiv v1 preprint.
- 🟡 Linked bioRxiv preprint 10.1101/2020.12.14.422699 v1 (superseded). The molecular model retains the preprint scope of supplementary Methods (`media-1`, lines 40–113) and Table S6 (`media-3`, lines 217–700).

## Molecular path (preprint)

🟡 Microbes are encapsulated with lysis reagents. Sample droplets are then merged with MDA-reagent droplets and incubated at 30 °C for 6–8 h, then 65 °C for 10 min. A second merger adds commercial Nextera tagmentation reagent (55 °C, 10 min). A third merger adds PCR reagents and one barcoding hydrogel bead. The barcoding program starts at 72 °C for 4 min, which covers gap filling of the tagmented ends. It continues at 98 °C for 30 s, then 10 cycles of 98 °C 7 s / 60 °C 30 s / 72 °C 40 s.

🟡 Droplets that merged during PCR are removed with a droplet size-filter device. The emulsion is broken with 20% PFO, and the aqueous phase is purified with 1.1× AMPure. A bulk Phusion PCR (5–10 cycles) uses `P5PE1` (IDT) and a Nextera i7 primer (Illumina) to add the sequencing adapters and **one** sample index. A 0.8× AMPure cleanup follows.

🟡 Beads are made by polymerising droplets that contain an acrydite-modified, photocleavable-linker hydrogel oligo. Two split-and-pool Bst 2.0 extension rounds follow, in 96 and then 384 wells, giving 96 × 384 = 36,864 combinations.

## Table S6 oligos (preprint, verbatim)

| Role | 5′→3′ oligo, spaces as printed between constant arms and barcode |
|---|---|
| Barcode-1 oligo-1 | `AAGGCGTCACAAGCAATCACTC AAACAAAC AGATCGGAAGAGCGTCGTGTAGGGAAAGAG` |
| Barcode-2 oligo-1 | `TCTCTTATACACATCTGACGCTGCCGACGA AAACAAAC AAGGCGTCACAAGCAATCACTC` |

🟢 (in the preprint) Barcode 1 has 24 oligos each of length 8, 9, 10 and 11 nt; barcode 2 has 384 oligos of 8 nt. The self-test re-derives these counts from the table text.

🟡 Derived interlock (computed in `microbe_seq.py`): the barcode-1 3′ arm anneals to the hydrogel oligo, so the bead strand carries `{{= chemdraw.revcomp(microbe_seq.BC1_OLIGO_3P) }}`. The barcode-1 5′ arm is the 22-nt linker that barcode 2 anneals to. The barcode-2 5′ arm copies into `{{= microbe_seq.BEAD_TN5_ARM }}`, which is the Nextera S5 + mosaic-end adapter strand minus its last {{= len(microbe_seq.TN5_COPIED) }} bases. The bead primer therefore primes on the S5-adapter end of tagmented fragments.

## Final library and reads

{{= ' · '.join(s.name for s in microbe_seq.FINAL_LIBRARY) }}

🟢 Published Methods, Sequencing (`source_pdf_1c29fef2fbc25eb3129e.pdf.txt`, lines 1365–1377). Read 1 carries 45 barcode bases in the 100-base run. In the 300-base run it carries the barcode, an intervening adapter interval and 75 genomic bases. Read 2 carries genomic sequence in both runs and i7 is eight bases. The Methods identify Table S8 as the source for the required custom Read 1 primer. Its sequence and landing site remain unverified.

🔴 Not printed in the inspected preprint sources: the initiating hydrogel oligo, `P5PE1`, the custom Read-1 primer, the commercial MDA primers, and any opposite (S7-side) primer in the barcoding droplet. These are open questions, not confirmed absences.

## Model corrections (2026-10-17 bounded pass)

- The earlier model drew a standard dual-index Nextera library: an i5 index, the standard Nextera Read 1 primer, a 16-nt barcode with no linker, and 150 + 150 reads. None of that is in the inspected source. It now follows the preprint: single Nextera i7 index, a bead barcode 1 (8–11 nt) + 22-nt linker + barcode 2 (8 nt) upstream of the Tn5 S5/ME arm, a custom unprinted Read-1 primer, and the 45/8/remaining read configuration.
- The model adds the droplet size filter, emulsion breaking and both AMPure cleanups. Preprint MDA, tagmentation and PCR programs are on the steps.

## Gap filling and barcode copying (2026-12-03 bounded pass)

🟡 Supplementary Methods lines 48–61 and 73–101 give the tagmentation,
bead synthesis, initial hold, droplet PCR and bulk indexing order. The
model shows inferred gap filling and cycling in the same droplet program.
On a representative filled S5/S7 fragment, the Table S6-derived bead
arm has a checked {{= len(microbe_seq.BEAD_TN5_ARM) }}-base landing. Copying
from that end yields the displayed pre-index strand carrying both bead
barcodes. This model leaves the complete bead 5′ end and opposite droplet
priming unassigned. The bulk indexing PCR now shows this unindexed
precursor. Its P5PE1 primer is named in the preprint and remains unplaced.

## Open questions

- Compare the preprint molecular model with the published supplement. The read layout is verified in the final article.
- Hydrogel oligo, P5PE1 and custom Read-1 primer sequences. Klein 2015 and Zilionis 2017 bead methods are cited for bead synthesis and were not followed in this capped pass.
