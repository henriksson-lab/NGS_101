# LABS — selected extracted-cfDNA preparation

Defining paper: [LABS: linear amplification-based bisulfite sequencing for ultrasensitive cancer detection from cell-free DNA](https://doi.org/10.1186/s13059-024-03262-2), 2024.

Private incomplete source-qualified model. The bounded pass inspected published main129/211–237, SI FigS1caption and TableS1 sequencing-information workbook including cfDNA-comparison rows. Three originals read; no complete linked-source/missing-information review. Historical kit internals remain unassembled.

🟢 The chosen input is already extracted cfDNA. Main215 describes plasma workup and QIAamp circulating-nucleic-acid extraction from0.3–2mlplasma, but these are outside the selected graph start. The150–400bp gDNA preparation from MethylC-seq comparison is not imposed on native cfDNA.

🟢 Main219 gives the complete long-strand ordering and blocked helper:

```
/5Phos/iMe-dC/iMe-dC/iMe-dC/TATAGTGAGT/iMe-dC/GTATTAATTT/iMe-dC/G/iMe-dC/GGGG/iMe-dC/T
CGACTCACTATAGGGT/3Phos/
```

All literal long-strand cytosines are5mC; the helper's3′phosphate is a distinct block. Do not methylate the unmodified helper by analogy. Equimolar50µM oligos are annealed95°C5min, cooled−0.25°C/min to4°C, diluted15µM and stored−20°C. Preannealed adapter is a produced reagent consumed at ligation, not an extra later stock addition. Exact whole cfDNA/adapter junction geometry is unassembled.

🟢 KAPAHyperPrepKK8504 endrepair/A-tailing acts20°C30min→65°C30min. Source ligation alternatives are20°C4h or4°Covernight; the selected route is20°C4h. Postligation1.4×AMPure cleanup precedes MethylCodeMECOV50 bisulfite conversion, producing9–20µl eluate. Unmodified DNA C is converted to chemical U while5mC is protected; damaged/nicked/incompletely converted classes remain possible. This is distinct from the eventual DNA T readout.

🟢 EpiMarkHotStartTaqM0490S extends with the complete T7 primer:

```
AGCCCCGCGAAATTAATACGACTCACTATAGGG
```

No extension thermal programme is assigned by this selected source pass. Qiagenprotease50°C2h→75°C30min follows extension. No invented intermediate physical cleanup removes the protease reaction before HiScribeT7HighYieldE2040S/SUPERaseIn transcription37°C12–16h.

🟢 DNaseI37°C10min cleaves DNA templates; RNA CleanandConcentratorR1013 is the subsequent physical cleanup. QubitRNAHS material is separate from production. At most100ngRNA is allocated to KAPARNAHyperPrepKK8541; any remainder has an unresolved fate. Source overview129 explicitly includes reverse transcription, second-strand synthesis, adapter ligation and amplification. They remain one source-specific compound boundary because exact historical enzyme additions, oligos and substrate/geometry are not assembled; another KAPA/Illumina recipe is not substituted.

🟢 Published TableS1 marks the cfDNA comparison librariesSE75. This is kept separate from the main227/231 NextSeq500 SR80 descriptions of the MethylC/EpiGnome comparators. Instrument, index geometry and complete primer/read landing are not filled from those comparators. Computational methylation calls and tissue classification do not physically select or remove molecules.

No documented parent is asserted merely from shared T7/linear-amplification concepts. Cited prior methods and historical vendor guides remain unreviewed targets, not confirmed absent information.


## RNA HyperPrep finishing and PCR input

The published LABS Methods delegate cDNA library construction to KAPA RNA
HyperPrep KK8541. The [Roche technical data sheet, June 2023](https://elabdoc-prod.roche.com/eLD/api/downloads/2a2eea83-3e52-ee11-1f91-005056a772fd?countryIsoCode=us)
supports random-primed first-strand synthesis, a combined dUTP-marking and
A-tailing step, and ligation of adapters with a 3′ dT. The graph shows the two
post-ligation cleanups and carries that adapter-ligated duplex into PCR. The
vendor polymerase suppresses copying of the dUTP-marked second strand.

KK8541 supplies the amplification mix and supports different adapter and
primer choices. The LABS paper does not identify which adapters and indexes
were ordered, their binding footprints, or the PCR cycle count for the selected
preparation. The model leaves those values open and separates the kit's final
bead cleanup from amplification.

The selected PCR product is a paired, unmarked duplex derived from
first-strand cDNA. It remains visible through the final bead cleanup and
sequencing handoff. Original molecules remain possible reaction companions.
The source-specific primer contacts, adapter orders and acquisition
configuration remain open.

### RNA yield and allocation to KAPA

The published LABS Methods measure purified IVT RNA yield with Qubit
RNA HS (Q32855) before allocating up to 100 ng to KAPA RNA HyperPrep.
The graph separates the analytical sample from the retained RNA and uses
the measurement to guide input allocation. The actual aliquot volume and
unused RNA mass remain unassigned.

## Retained cDNA ends at RNA-library adapter ligation

The conditional KAPA RNA HyperPrep view now carries both cDNA strands
and their terminal dA bases into the adapter-bearing duplex. The
kit-compatible dT contacts are paired at opposite ends. The LABS
adapter orders and index assignment remain open.

## Selected molecular route and readout

The methylated T7 long strand keeps its source sequence through conversion.
The printed 33-base T7 primer is its full reverse complement. On the
represented intact converted template, extension gives a duplex promoter
and copies the adjacent converted genomic region. The inferred RNA view
preserves the copied junction and the genomic interval. It leaves the
transcription start and transcript length open. The selected RNA survives
template digestion and cleanup, and the same genomic interval remains
traceable through cDNA synthesis and PCR. [Published Figure 1A and Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11177480/)

Supplementary Table S1 specifies a single 75-base read for the human cfDNA
comparison. The separate clinical sample H01 was sequenced on NextSeq 500.
The SRA experiment reports one fixed 83-base stored read per spot for SRR24725545.
The H01 acquisition program and study-specific primer and index positions remain
open. [H01 GEO record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM7426135)
[H01 SRA experiment](https://www.ncbi.nlm.nih.gov/sra/SRX20503525)

## Hold review and standard KAPA finishing (2026-12-21)

The earlier pass held the KK8504, MECOV50, M0490S and E2040S guides and
the RNA-library adapter, primers and cycle count. This pass reread the
published Methods (lines 211–237), Figure 1A and Supplementary Table S1.
The Methods print each delegated reaction's components and conditions.
The vendor guides for these standard enzyme kits (end prep and
A-tailing, bisulfite conversion, hot-start Taq extension, T7
transcription) add no sequence or geometry to the drawing.

🟡 KK8541 is sold without adapters, and LABS names none. Under the
2026-12-20 standard-chemistry rule, the schematic draws a KAPA
single-indexed TruSeq-type Y adapter (dT overhang, 6-base i7) and the
KAPA Library Amplification Primer Mix (P5/P7 tracts), both marked
inferred. The P7 primer pairs with the indexed arm on the first cDNA
strand. The ReadyMix polymerase does not copy the dUTP-marked strand,
so the library is in first-strand orientation, and Read 1 reads the
first cDNA strand.

🟡 The T7 transcript is now drawn from the promoter's terminal GGG,
where T7 RNA polymerase initiates. It continues through the copied
junction U into the converted insert. The representative KAPA fragment
is the 5′-terminal one, which keeps this junction. The index member,
the PCR cycle count and the run cycle mask remain open.
