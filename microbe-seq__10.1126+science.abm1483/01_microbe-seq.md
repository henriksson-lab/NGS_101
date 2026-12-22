# Microbe-seq — research notes

Defining source: Zheng et al., 2022, *High-throughput, single-microbe genomics with strain resolution, applied to a human gut microbiome*, Science, [doi:10.1126/science.abm1483](https://doi.org/10.1126/science.abm1483).

## Sources read

- 🟢 Published *Science* article, [author-lab mirror](https://drive.google.com/uc?export=download&id=1YP9OvFHr0qXfHCGFUQTZCwvKl3sQNU_M), archived as `source_pdf_1c29fef2fbc25eb3129e.pdf`. Materials and methods were read: isolation and lysis, whole-genome amplification, tagmentation, bead synthesis, barcoding, droplet pooling and library preparation, and Illumina sequencing (text lines 1105–1430).
- 🟢 Published Tables S1–S8 (`science.abm1483_tables_s1_to_s8.xlsx`, interactive browser download 2026-12-20). Table S8 prints every custom oligo.
- 🟢 Published Supplementary Materials PDF (`science.abm1483_sm.pdf`). It holds Figs. S1–S13 only; no oligo or protocol text.
- Superseded: bioRxiv 10.1101/2020.12.14.422699 v1. The model no longer uses it. Its Table S6 barcode oligos are identical to published Table S8 (checked by script, 96 and 384 rows).

## Molecular path (published Methods)

🟢 Microbes are encapsulated with prepGEM/lysozyme/lysostaphin lysis reagents (37 °C 30 min, 75 °C 15 min, 95 °C 5 min). MDA-reagent droplets are merged in (phi29, random hexamers with the last two 3′ linkages phosphorothioated; 30 °C 6–8 h, 65 °C 10 min). A second merger adds Nextera TD buffer and TDE1 (55 °C 10 min). A third merger adds Phusion PCR reagents with the RNS primer and one barcoding hydrogel bead. UV (365 nm, 10 min) releases the bead primers. The barcoding program is 72 °C 4 min, 98 °C 30 s, then 10 cycles of 98 °C 7 s / 60 °C 30 s / 72 °C 40 s and 72 °C 5 min.

🟡 The initial 72 °C hold is taken to fill the 9-base Tn5 gaps before the first denaturation, as in standard Nextera PCR. The Methods do not say this.

🟢 Merged droplets are removed with a size-filter device. The emulsion is broken with 20% PFO and the aqueous phase is purified with 1.1× AMPure. A bulk Phusion PCR (5–10 cycles) uses `P5PE1` (Table S8) and a “Nextera i7 primer (Illumina)”. A 0.8× AMPure cleanup follows.

🟢 Beads: droplets of acrylamide and the acrydite, photocleavable hydrogel DNA primer polymerise at 65 °C. Two split-and-pool Bst 2.0 extensions follow, in 96 and then 384 wells, giving 96 × 384 = 36,864 barcode pairs.

## Table S8 oligos (published, verbatim)

| Role | 5′→3′ oligo as printed |
|---|---|
| RNS primer | `GTCTCGTGGGCTCGGAGATGT` |
| Hydrogel DNA primer (“Hydropgel” in the table) | `/5ACryd//iSpPC/CGATGACGTAATACGACTCACTATA GGGACACTCTTTCCCTACACGACGCTCTTCCGATCT` |
| P5PE1 primer | `AATGATACGGCGACCACCGAGATCTACACTCTTTCC CTACACGACGCTCTTCCG*A*T*C*T` (* phosphorothioate) |
| Custom read 1 primer | `ACACTCTTTCCCTACACGACGCTCTTCCGATCT` |
| Barcode-1 oligo-1 | `AAGGCGTCACAAGCAATCACTC AAACAAAC AGATCGGAAGAGCGTCGTGTAGGGAAAGAG` |
| Barcode-2 oligo-1 | `TCTCTTATACACATCTGACGCTGCCGACGA AAACAAAC AAGGCGTCACAAGCAATCACTC` |

🟢 Barcode 1 has 24 oligos each of 8, 9, 10 and 11 nt. Barcode 2 has 384 oligos of 8 nt. The self-test re-derives these counts and the four primers from the table text.

## How the oligos interlock (computed in `microbe_seq.py`)

- 🟡 The barcode-1 3′ arm pairs with the last {{= len(microbe_seq.BC1_OLIGO_3P) }} bases of the hydrogel oligo. Bst extension copies barcode 1 and the 22-nt linker. Barcode 2 pairs with that linker copy and extension adds `{{= microbe_seq.BEAD_TN5_ARM }}`. This is the Nextera S5 + mosaic-end strand minus its last {{= len(microbe_seq.TN5_COPIED) }} bases, so the released bead primer primes on S5 tagmentation ends.
- 🟡 RNS is the first {{= len(microbe_seq.RNS_PRIMER) }} bases of the Nextera S7 adapter strand. With the bead primer it amplifies S5/S7 fragments. S7/S7 fragments can amplify with RNS alone but lack the Read 1 site, so P5PE1 cannot extend them.
- 🟡 The custom Read 1 primer is the last 33 bases of both the hydrogel oligo and P5PE1. It equals the TruSeq Read 1 primer. P5PE1 therefore lands on the copied hydrogel oligo and replaces the T7-promoter stem with P5.
- 🟡 Nextera i7 primer: named in the Methods ("Nextera i7 primer (Illumina)"), sequence not printed (2026-12-20 recheck of the Methods PCR paragraph). The model uses the Illumina N7xx structure (`P7 + i7 + S7`) from the Illumina adapter document. Its 3′ S7 matches the RNS-derived end, and the eight-base index matches the reported Index 1 length. The selected index is not stated.

## Final library and reads

{{= ' · '.join(s.name for s in microbe_seq.FINAL_LIBRARY) }}

🟢 Published Methods, Illumina sequencing (`source_pdf_1c29fef2fbc25eb3129e.pdf.txt`, lines 1365–1377). A custom Read 1 primer (Table S8) is required. In the 100-base run Read 1 is 45 bases of barcode, Index 1 is 8 bases and Read 2 is the remainder, microbial sequence. In the 300-base run Read 1 is 150 bases: 45 barcode bases, an adapter interval and 75 microbial bases.

🟡 Read 1 covers barcode 1 (8–11), the 22-nt linker and barcode 2 (8): 38–41 bases, then the start of the S5/mosaic-end arm. The Index 1 and Read 2 primers are not named. They are drawn as the standard Nextera sites, which the S7/mosaic-end library carries.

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

## Published model (2026-12-20 pass)

The model moved from the preprint to the published Methods and Table S8. The bead primer, droplet RNS primer, P5PE1 and custom Read 1 primer are now verbatim. Both PCRs have checked primer sites. The final library has a P5PE1 end and an inferred Nextera i7 end.

## Open questions

- The selected Nextera i7 index(es) and the exact Illumina i7 primer stock.
- Klein 2015 and Zilionis 2017 are cited for the bead-synthesis method. They were not followed. Table S8 and the Methods already give the bead oligos and both extensions.
