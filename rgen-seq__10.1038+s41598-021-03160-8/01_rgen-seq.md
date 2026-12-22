# RGEN-seq

Kuzin et al., [RGEN-seq for highly sensitive amplification-free screen of off-target sites of gene editors](https://doi.org/10.1038/s41598-021-03160-8), Scientific Reports (2021).

## Sources read

Three published originals, all on disk and read: the defining article PMC8654851 (Methods, Results, Fig. 1 legend), the Supplementary Protocol (MOESM2, steps 0 to H with its adapter table) and Supplementary Table S1 (MOESM3, the whole adapter and guide orders). The mandatory bundle scraper was run on the source directory and its hits were followed to these originals. No preprint recipe is used. Supplementary Information 1 (figure legends, including Supplementary Fig. s1 and s6) and the remaining workbooks were not needed for the route drawn.

## Route drawn

🟢 The page follows the Supplementary Protocol's enzymatic-fragmentation reaction on human genomic DNA with the CD151 guide, using one representative molecule: the genomic fragment to the left of a Cas9 cut.

1. 🟢 SpCas9 is loaded with the 100-base sgRNA (sgRNA:Cas9 1.5:1, 10 min at room temperature) and cuts the genomic DNA (37 °C, 1 h). The guide's 20-base targeting region is printed in Table S1 (`GCTGATGTAGTCACTCTTGA`); the rest of the 100 b guide is not printed and is drawn as a placeholder.
2. 🟡 The genomic site is drawn as the guide's protospacer followed by an NGG PAM, cut after protospacer base 17 (Results: pileups terminate "~3 nucleotides proximal to the PAM"). The flanking genomic bases are unknown.
3. 🟢 Heat at 65 °C, RNase cocktail, Proteinase K and a 0.7× SPRIselect clean-up remove the guide and Cas9.
4. 🟢 Klenow fragment (3'→5' exo−) with dNTPs ("dA-tailing") leaves a 3' dA overhang. 🟡 The drawn overhang is A; the source names the reaction dA-tailing and gives a four-nucleotide mix.
5. 🟢 The p7L adapter (`p7_index` with 5' phosphate and 3' amino modifier, annealed to `rc_p7` with a phosphorothioate-protected 3' T) is ligated. The T:A pair joins the adapter to the cut end. SPRIselect removes free adapter.
6. 🟢 NEBNext Ultra II FS enzyme mix fragments the DNA and end-repairs and dA-tails the new end. The p7L-bearing end is already sealed.
7. 🟢 The p5L adapter (`p5_index` annealed to the dephosphorylated `rc_p5`) is ligated to the new end with Ultra II Ligation Master Mix and enhancer. Because `rc_p5` has a 5'-OH, only the `p5_index` strand is sealed and a nick remains next to the genomic 3' dA.
8. 🟢 A final 0.7× SPRIselect clean-up, Bioanalyzer sizing and qPCR (analytical only; there is no PCR amplification of the library), then sequencing.

Fragments carrying p5L on both ends or no adapter lack P7 and do not cluster (Results). The p5L adapter lacks the P7 site and the p7L adapter lacks the P5 site; both are Y-type with single-stranded arms, so this library is Y-shaped until it is clustered.

## Adapter orders (Table S1, verbatim, checked in the self-test)

- `rc_p7`: `GCTCTTCCGATC*T`
- `p7_index`: `/5Phos/GATCGGAAGAGCACACGTCTGAACTCCAGTCACNNNNNNCGATGTATCTCGTATGCCGTCTTCTGCTTG/3AmMO/`
- `rc_p5`: `GATCGGAAGAGCGTCGTG` (dephosphorylated 5' end in Fig. 1)
- `p5_index`: `AATGATACGGCGACCACCGAGATCTACACNNNNNNNNACACTCTTTCCCTACACGACGCTCTTCCGATC*T`

🔴 The `p7_index` order prints an `N6` window and then the fixed bases `CGATGT` before the P7 sequence, whereas the generic `rc_p7_index` order in the same table carries only an `N6` window. The Methods call the adapter "indexed", so the model keeps the printed bases, labels the N6 window as an unassigned sample-index window (not a UMI) and draws `CGATGT` as printed. Which bases identify a sample, and the study's index values, are not reported. The `N8` window of `p5_index` is treated the same way.

## Optional blocking and the Covaris variant

🟢 Step 0 (Quick CIP, terminal transferase and ddATP, then SPRIselect) is optional and recommended only for degraded DNA. The Results (Fig. 2a) report that end-blocking as a pre-treatment was abandoned because extra clean-ups lowered the productive-read fraction. It acts on pre-existing ends, not on the Cas9 cut end followed here, so it is not on the retained molecule's route. The Supplementary Protocol's alternative Covaris S220 shearing route (Zymo Select-a-Size clean-ups and the Ultra II End Prep module) names a "tua-s" and an "rc-tua_noP7" oligo for its second adapter that Table S1 does not list; that route is not drawn and its adapter is not assigned.

## Sequencing

🟢 Main Methods: paired-end sequencing with R1 × 26 and R2 × 151 on iSeq100, NextSeq 550 or NextSeq 2000. R2 reads are mapped to hg38; R1 is optional and mainly generates clusters. 🟢 Supplementary Protocol H: 25 cycles for R1 and 100–300 for R2. The two statements are kept apart (declared as a source discrepancy on the page). The graph declares the main-Methods setting. The archived HEK293 run SRR15018816 is labelled single-end in SRA; its exact field direction was not resolved and no reads were sampled.

🟡 Library read geometry: Read 1 primes on the TruSeq Read 1 site on the p5L side. Read 2 primes on the TruSeq Read 2 site on the p7L side and so reads the genomic DNA from the Cas9 cut end. Illumina adapters are standard vendor chemistry; the TruSeq sites are drawn from the canonical sequences. No index read is reported.

## Open items

- Whole sgRNA scaffold, the actual genomic flanking sequence and off-target ends are not assembled.
- Quantities (3 µg versus 1–4 µg gDNA; 37 µl of the 39 µl eluate carried into the optional-blocking route) are in the protocol and not modelled as molecular state.
- Supplementary Fig. s6 (p7 duplex versus p7L adapter, Supplementary Information 1) was only skimmed; it does not change the drawn route.
