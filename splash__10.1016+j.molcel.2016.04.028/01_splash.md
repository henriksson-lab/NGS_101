# SPLASH — research notes

Defining source: Aw *et al.*, [10.1016/j.molcel.2016.04.028](https://doi.org/10.1016/j.molcel.2016.04.028). Detailed protocol: [10.3791/55255](https://doi.org/10.3791/55255).

The defining article was read on 2026-10-17 from the publisher's combined article-plus-supplement PDF `1-s2.0-S1097276516301046-mmc7.pdf` (Molecular Cell 62, 603–617; printed DOI 10.1016/j.molcel.2016.04.028; 43 pages; hand-placed in the source bundle). Sections read: Results “Development of SPLASH” (text lines 199–262), Experimental Procedures (1923–1979, 2176–2205) and Supplemental Experimental Procedures oligos (5089–5110).

## Evidence used

- 🟢 SPLASH expands to Sequencing of Psoralen crosslinked, Ligated, and Selected Hybrids.
- 🟢 A biotinylated psoralen crosslinks paired RNA; streptavidin enrichment selects those duplexes before proximity ligation.
- 🟢 The crosslink is reversed after ligation and the joined RNA partners are converted into a sequencing library.
- 🟢 The author protocol prints the activated 3′ adapter as `/5rApp/CTGTAGGCACCATCAAT/3ddC/`.
- 🟢 It prints the 96-nt RT primer as `AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGC/iSp18/CACTCA/iSp18/TTCAGACGTGTGCTCTTCCGATCTATTGATGGTGCCTACAG`. The 3′ terminal 17 nt are complementary to the adapter.
- 🟢 After RT, the source gel-selects a product 96 bases longer than the ligated RNA, circularizes the single-stranded cDNA, and amplifies with reagents called “Universal PCR Primer” and “Index (X) Primer”. It specifies paired-end 150-base sequencing.
- 🟢 JoVE section 5 treats crosslinked RNA ends with T4 PNK to convert 3′ cyclic phosphate to 3′-OH and then 5′-OH to 5′ phosphate before proximity ligation. After photoreversal, section 7 ligates the 5′-activated, 3′-blocked RNA linker, reverse-transcribes, and circularizes first-strand cDNA with CircLigase II before PCR. The graph now declares these operations in that order.
- 🟢 The JoVE materials list identifies NEB E7335L as its universal and indexed PCR primer kit. The available [NEB E7335 manual](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7335_e7500_-e7710_e7730.pdf), revision 8.0 from June 2024, prints the universal and Index 1 primer sequences, including each 3′ phosphorothioate-linked terminal T (Set 1 table). The schematic shows those published family members as examples; the 2017 lot revision and selected index are unverified.
- 🟢 The modified adapter, full RT primer and kit identifier are in the official JoVE HTML *Materials* table; its downloadable PDF text names these reagents but omits their Materials-table bases. The recovered original 2016 Molecular Cell supplement independently prints the same 17-base adapter and full two-spacer RT primer (Supplemental Experimental Procedures, PDF p.17 / text2715–2735). The adapter string there does not annotate activation/blocking groups; those modifications come from the later author protocol.
- 🟢 The original 2016 supplement Figure S2F (PDF p.3 / text283–305), inspected visually, labels the RT-primer-derived end of first-strand cDNA `5′P`, shows RNA hydrolysis with NaOH and cDNA circularization, and depicts PCR across the circular product. Its Figure S2G legend specifies paired-end 150-base reads. The 5′ phosphate is therefore source-supported even though the separately printed primer string does not mark it.
- 🟢 2026-10-17 bounded pass (JoVE PDF sections 5–9, text lines 176–292; official HTML Materials lines 905–963): after RT with SuperScript III First-Strand Synthesis SuperMix (50 °C, 30 min; step 7.12), the RNA is hydrolysed with 1 N NaOH at 98 °C for 20 min (7.13), and the cDNA is gel-excised at 200–240 nt from a 6% TBE-urea gel (7.16–7.17) before CircLigase II circularization (7.21). Library PCR uses Phusion High-Fidelity PCR Master Mix with HF Buffer and NEB E7335L primers. The linker ligase is T4 RNA ligase 2, truncated KQ (M0373L); the proximity ligase is T4 RNA ligase 1 (M0204L). The graph now declares the NaOH step and cDNA gel selection and names these reagents.
- 🟢 Published discrepancy inside the 2017 author protocol: section 6.1 photoreverses at UV 254 nm for 5 min on ice, while the Figure 1 legend says 265 nm. The graph uses 254 nm; the defining 2016 Experimental Procedures (“Proximity Ligation and Reverse Crosslinking”) also irradiate at UV 254 nm for 5 min on ice. The schematic page shows this discrepancy.
- 🟢 2016 Experimental Procedures (text 1940–1979): 20 µg RNA fragmented in 9 mM MgCl2/225 mM KCl/150 mM Tris pH 8.3 at 95 °C for 5 min and gel-selected at 90–110 nt; 1.5 µg bound to MyOne C1 streptavidin beads; T4 PNK (4 h, then fresh 1 mM ATP and PNK 1 h); T4 RNA ligase I 2.5 U/µL overnight at 16 °C; elution, TRIzol/RNeasy, UV 254 nm reversal; 6 µM 3′ adaptor ligated with T4 RNA ligase 2 KQ at 25 °C for 2.5 h, gel 110–130 nt; RT with 208 nM RT primer and SuperScript III at 50 °C for 30 min; RNA hydrolysis in 100 mM NaOH at 98 °C for 20 min; cDNA gel 200–220 nt; CircLigase II; 9–12 PCR cycles with NEB Primers Set 1 and Q5 DNA polymerase; 3% agarose selection of 200–300 bases; NextSeq 500 (text 2176–2179). SRA SRP073550, BioProject PRJNA318958 (2203–2205).
- 🟢 Differences from the 2017 author protocol, shown on the page as source notices: linker-ligated RNA gel 110–130 nt (2016) versus 110–140 nt (JoVE 7.9); cDNA gel 200–220 nt (2016) versus 200–240 nt (JoVE 7.17); Q5 polymerase (2016) versus Phusion HF master mix (JoVE Materials). The graph uses the defining 2016 values; both use the NEB Index Primers Set 1 family.
- 🟢 The native migration now draws 90–110 nt fragment selection, 110–130 nt linker-ligated RNA selection and 200–300 bp final PCR-product selection as separate physical recovery steps.
- 🟡 Figure S2F and the April 2016 NEB Set 1 primer orders support the inferred two-ended amplicon. The exact stock, selected index and loaded sequencing oligos remain open.

## Protocol boundary

The biotin–streptavidin enrichment is the defining distinction from the 2D-gel selection in PARIS and RNase R enrichment in LIGR-seq.

The schematic shows both disclosed custom oligos and the documented April 2016 NEB Set 1 primer family. The inferred amplicon uses Index 1 as a worked example.


## Native graph migration (2026-10-18, batch06)

Selected the defining2016 route. Reread the original article ExperimentalProcedures
and embedded originalSI in publisher mmc7, plus the official2017JoVE HTML Materials,
PCR recovery and PE150 reference. Three original documents in two containers;
mandatory bundle scraper contexts checked. No absence audit accepted.

The native graph now includes fragmentation90–110ntPAGE, streptavidin-bound reaction
and elution/TRIzol/RNeasy recovery, linkedRNA110–130ntPAGE, actual two-iSp18 RT primer
and ss-cDNA beside independentRNA, alkaline hydrolysis and200–220ntcDNA PAGE/ethanol,
CircLigaseII/DCC5, actualcircle-inputPCR and final200–300bpgel/QIAGEN recovery.
Hydrolysis is not physical removal. The existing FigureS2F5′P interpretation and
FigureS2GPE150 record remain explicitly inherited historical readings, not newly
reread graphical claims. The reread2017material independently confirms the primer
sequence/spacers and adapter5rApp/3ddC; itsPE150 is a later reference.

The laterNEBRev8 reference primers do not establish the historical executed lot,
selected index or complete native circle-derived amplicon. Native ends/indexwidths
remain roles, with source-limited actualcircle PCR geometry. Ordinary2016/2017
polymerase and gel-window differences are version choices, not asserted publication
errors. The internally conflicting2017 photoreversal wavelength notice remains.

Native modified circle templates and off-target PCR species remain an explicit unresolved molecular class through final gel recovery. PCR amplification is not a physical removal mechanism for the original circles.

## Period primer reference and conditional contacts

The NEB E7335S/L manual version 3.1, dated April 2016, prints Set 1's
universal and indexed primers in pp. 7–9. The Universal and Index 1 base
sequences and phosphorothioate-linked terminal T agree with the later Rev
8.0 reference. The study's selected index and experimental lot remain
unresolved. [NEB E7335S/L v3.1 manual](https://manualzz.com/doc/23807359/new-england-biolabs-nebnext-multiplex-oligos-for-illumina...)

The universal primer reference pairs on the 49-base 5′ RT arm. Its copy follows the DNA arc through the CircLigase junction and the chimera, reaching the other RT arm without crossing either non-nucleotide spacer. The indexed primer pairs to 24 bases of this copied arm. Reciprocal amplification produces both full library termini, and gel recovery retains the indexed duplex. Figure S2F shows the paired part of the amplicon, beginning at the 49-base overlap. The period vendor order supplies the nine additional bases at the universal primer’s 5′ end. [Defining Figure S2F](https://ars.els-cdn.com/content/image/1-s2.0-S1097276516301046-mmc7.pdf)

In the inferred library, Read 1 enters the chimera cDNA. Read 2 first encounters the 17-base linker-derived interval and then the cDNA. Index 1 is the illustrated primer member. The authors report paired 150-base sequencing and identity from split alignments after trimming and merging.

The [author data page](https://csb5.github.io/splash/) says that it deposited successfully merged, adapter-trimmed reads. For the biotinylated GM12892 replicates SRR3404931 and SRR3404929, a bounded check of the first 4,096 records each found one sequence per spot, lengths of 30–133 bases, and no exact linker or P5/P7 reverse-complement motifs. The archive cannot verify either original mate's entry or the loaded primer orders.

The original Experimental Procedures distinguish biotinylated psoralen
from the irradiation condition and specify fresh ATP and T4 PNK after
the first end-repair incubation. The graph now shows the crosslinker
as a molecular input and ATP as the phosphate donor for the later 5′
phosphorylation. [Defining Experimental Procedures](https://ars.els-cdn.com/content/image/1-s2.0-S1097276516301046-mmc7.pdf)
