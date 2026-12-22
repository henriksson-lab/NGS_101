# Epi-Decoder: HO/KanMX barcode input and TAP-ChIP libraries

Published defining paper: [PLOS Biology 2018](https://doi.org/10.1371/journal.pbio.2005542).

## Inspected sources and scope

🟢 Published main PMC6059479 Results55/Fig1caption62, Methods170/174/178; actual original Fig1 PDF page3. Published S7 Table s012 original XLSX cells (six library/custom-read orders). Published S1 Figure s001 actual TIFF (the standard source manifest stores this valid TIFF as file.html). Mandatory whole-bundle scraper:40 hits in2files; pointers verified against originals, not accepted as facts themselves.

Selected preparation is pooled yeast HO/KanMX reporter strains, input and IgG-Sepharose TAP-ChIP, separate UP/DN PCRs and their indexed sequencing pool. ADE2 capture, construct engineering, qPCR and alternative sonication times remain outside this graph. This capped three-original pass is not a complete source or absence audit.

## Molecular identities

🟢 Each clone has paired genomic reporter barcodes and an endogenous TAP-tagged protein. BC_UP and BC_DN report clone-linked protein binding at the HO locus; they are neither single-cell identifiers nor deduplication UMIs. The selected HO computational extraction uses20barcode bases and a six-base sample index. Selected actual barcode and index values, genomic alleles and complete occupied primer geometry are unassembled; S1 Table barcode lookup was not read within the cap.

🟢 Whole source orders, computed directly from the module:

{{scene: chem.oligo('2B_UP_Fw')}}
{{scene: chem.oligo('2B_UP_Rv_all')}}
{{scene: chem.oligo('2B_DN_Fw')}}
{{scene: chem.oligo('2B_DN_Rv_all')}}
{{scene: chem.oligo('2B_UP_Seq')}}
{{scene: chem.oligo('2B_DN_Seq')}}

S1 Figure explicitly places P5–seq–U1/D1 forward primers and P7–index–U2/D2 reverse primers on the two genomic reporter regions. Custom read primers are suffixes of the corresponding whole forward order. This does not resolve a selected complete genomic amplicon or authorize importing another yeast-library construct.

## Physical preparation

🟢 Log culture OD660~0.4 is fixed20min with one-tenth culture volume freshly prepared FixSolution, printed as1%formaldehyde/50mMHEPES/100mMNaCl/1mMEDTA. The graph preserves this stock and ratio wording; the source final-concentration convention is unassigned. Glycine125mM final quenches5min. Washed cells are frozen; ~1.5e9 cells are bead-beaten in200µl breaking buffer, washed into FA and sonicated10min at30s intervals, then clarified.

🟢 Allocate100µl chromatin as INPUT and1ml separately for IgG-Sepharose IP, retaining untransferred stock. Beads are washed with PBS containing5mg/mlBSA; IP incubates6h4°C, followed by FA/high-salt/RIPA/TE washes and100µl SDS eluate65°C10min. Input and IP remain separate through RNaseA/ProteinaseK, reverse crosslink and QIAquick purification.

🟢 Each purified fraction supplies independent UP and DN PCR allocations: four assay categories, not invented technical replicates. Exact primer bodies are declared; polymerase identity, PCR formulation and occupied allele geometry remain unassembled. Equimolar contributions are selected from all four PCR stocks, leaving remainders, pooled and100–150bp agarose-selected. Indexed sample-pool contributions enter a sequencing masterpool; a final loading aliquot is separate from the untransferred masterpool.

🟢 Single-end sequencing >50bp on HiSeq2500/MiSeq uses custom UP/DN primers, one or a mixture. No exact integer run length or index-cycle allocation is invented. Computational constant-region search, barcode counting and ChIP/input normalization are not physical DNA processing.

## Open boundaries

The full genomic reporter and selected index/barcode lookup require S1 Table and applicable strain/construct sources. Historical PCR formulation and exact run landing are unassembled, not confirmed absent. No predecessor/vendor recipe is inherited. The public source-qualified page retains these limits; its typed publication gate accounts for reviewed operations and material fates without asserting complete molecular validation.


## Visible molecular walkthrough — 16 November 2026

🟢 Re-read published Epi-Decoder Methods and barcode counting/preprocessing. The page now follows shared chromatin into separate INPUT/IP recoveries, four UP/DN PCRs, actual equimolar pooling and single-read sequencing. HO/KanMX remains separate from ADE2.

🟡 New intended PCR-reference views compute reverse complements and custom-read primer binding from the exact S7 orders. The source custom read primer is a complete suffix of its forward PCR primer. Reporter features cover the 20-base barcode role only, with unknown optional flanks separate; they do not absorb a whole unassembled interval. Selected genomic alleles and six-base index members remain unassigned, so no full cycle/landing map is claimed. This bounded presentation pass does not complete molecular/source review.

The open production route now shows the two primer-derived ends on the
UP and DN PCR products, the equimolar pool, and the gel-selected DNA
carried into loading. The same two product classes appear in the readout
with their respective custom sequencing primers. Published S1 Fig. shows
the opposite orientation of the UP and DN assays on the reporter, so
each amplicon is drawn from its own forward primer. The 20-base reporter
and six-base sample index have distinct roles. Input and TAP-ChIP use
separate index allocations with members left open.

🟡 Each separate UP or DN reaction now shows the corresponding reverse genomic foot paired to a representative barcode-bearing fragment. The forward side remains a regional contact. The six-base sample index is part of the reverse primer tail and is absent from the incoming genomic template. The selected allele, intervening flanks and native forward register remain unresolved.

### Input and immunoprecipitate workup

The Methods specify joint RNase A and Proteinase K treatment,
followed by overnight crosslink reversal and column purification.
The schematic follows both the input DNA and immunoprecipitate
through those separate stages. The source reports a single read
longer than 50 bases and leaves the exact cycle count open.
[Published ChIP and sequencing methods](https://doi.org/10.1371/journal.pbio.2005542)


The published ChIP Methods specify custom sequencing primer supply for single-end acquisition on HiSeq 2500 or MiSeq. The mixed UP/DN reference shows the selected pool supplied alongside both relevant primer classes. Native occupied primer contacts and index-read assignment remain unresolved.
