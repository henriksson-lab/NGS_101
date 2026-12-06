# Oxford Nanopore Direct cDNA Sequencing (SQK-DCS109)

The historical Oxford Nanopore kit converts poly(A) RNA into strand-switched, PCR-free duplex cDNA. It end-repairs and dA-tails the cDNA, then ligates a dT-overhang sequencing adapter.

## Sources and revision

- 🟢 Oxford Nanopore, [*Direct cDNA Sequencing (SQK-DCS109)*](https://content.protocols.io/files/c2egbafcf.pdf), DCS_9090_v109_revL_14Aug2019, last update 22 December 2020, pp. 1–6. This bench protocol defines the unbarcoded route shown.
- 🟢 Oxford Nanopore, [*Chemistry Technical Document*](https://nanoporetech.com/document/chemistry-technical-document), CHTD_500_v1_revAV_24July2026, historical “Direct cDNA Sequencing Kit” section, lines 1072–1074. It describes the intended dA:dT ligation interface. The general current-kit adapter sequence table does not assign an adapter sequence to SQK-DCS109.
- 🟢 Begik et al., [doi:10.1038/s41592-022-01714-w](https://doi.org/10.1038/s41592-022-01714-w), published Methods “Annealing-based dcDNA-seq library preparation with TGIRT,” PMC9834059 JATS lines 245–247. This separate DCS109 adaptation prints the VNP sequence used there and uses TGIRT plus an in-house complementary oligo. Only the VNP sequence informs the conditional drawing.
- 🟢 The earlier [Oxford Nanopore product brochure](https://store.nanoporetech.jp/sites/default/files/s3/literature/product-brochure.pdf), BR_1009(EN)_V5_30Nov2020, “Which RNA kit?” table, printed p. 15, lists this PCR-free kit, 100 ng poly(A) RNA input and optional Native Barcoding Expansion multiplexing.

## Reaction order

1. 🟢 Mix 100 ng poly(A) RNA, VNP and dNTPs. Incubate at 65 °C for 5 min, then snap-cool.
2. 🟢 Add the RT buffer, RNaseOUT and SSP strand-switching primer. Incubate for 2 min at 42 °C, add Maxima H Minus RT, then incubate 90 min at 42 °C and heat-inactivate for 5 min at 85 °C.
3. 🟢 Digest the RNA template with RiboShredder or RNase Cocktail Enzyme Mix at 37 °C for 10 min. Purify with 17 µL AMPure XP and two 70% ethanol washes, and elute in 20 µL water.
4. 🟢 Add PR2 and LongAmp Taq 2× Master Mix for one second-strand reaction. Incubate for 1 min at 94 °C, 1 min at 50 °C and 15 min at 65 °C. Purify with 40 µL AMPure XP and two 70% ethanol washes, and elute in 21 µL water.
5. 🟢 End-repair and dA-tail with NEBNext Ultra II End Prep for 5 min at 20 °C then 5 min at 65 °C. Purify with 60 µL AMPure XP and two 70% ethanol washes, and elute in 30 µL water. The manual also allows a separate start with 70–200 ng of prepared cDNA at this step.
6. 🟢 Add SQK-DCS109 Adapter Mix and NEB Blunt/TA Ligase Master Mix. Incubate for 10 min at room temperature. Purify with 40 µL AMPure XP, wash twice with Wash Buffer and elute in 25 µL Elution Buffer. The motor-loaded adapter end enters the nanopore first.
7. 🟢 For the [Rev L PromethION loading route](https://content.protocols.io/files/c2egbafcf.pdf#page=6), take 24 µL of eluate into 75 µL Sequencing Buffer and 51 µL Loading Beads. Load the 150 µL mixture through the inlet port of a primed flow cell.

## Sequence evidence

🟡 The vendor Rev L manual names VNP, SSP and PR2. Begik et al. print the 5′-phosphorylated VNP as {{= direct_cdna.vnp_sequence() }} in their DCS109-derived annealing method. The schematic uses that sequence as an inferred assignment to the Rev L VNP to show the oligo(dT):poly(A) duplex and the VNP-derived first-strand region. The complete input RNA and the VN-anchor pairing positions remain variable.

The kit-specific SSP, PR2 and motor-adapter bases remain unassigned. The successor SQK-LSK114 V14 direct cDNA protocol lists its own user-supplied oligos. The R10 branch in GEO GSM8641324 also explicitly identifies its oligos for that distinct chemistry. Neither provides an independent assignment to packaged SQK-DCS109 Rev L reagents.

The second-strand reaction shows denaturation and annealing before PR2 extension. The recovered first cDNA, PR2 and LongAmp mix remain in the same reaction. The native PR2 footprint is unassigned.
