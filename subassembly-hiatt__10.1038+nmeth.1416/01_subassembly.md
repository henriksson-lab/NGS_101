# Subassembly (Hiatt) — native end tags and nested sublibraries

Hiatt et al. (2010), *Parallel, tag-directed assembly of locally derived short sequence reads*, [10.1038/nmeth.1416](https://doi.org/10.1038/nmeth.1416), Nature Methods 7:119–122.

## Sources and version boundary

The authoritative preparation source in this pass is the **published publisher supplementary PDF**, `nmeth.1416_41592_2010_BFnmeth1416_MOESM439_ESM.pdf`, manifest MD5 `26bb14af6e4c525034e9b54afa9cb32a`. Inspected: Supplementary Protocols 1–3, the metagenomic route in detailed Protocol 2, and Table 4. The rendered original Table 4, printed p. 11 / PDF p. 12, was inspected to resolve row assignment, line wraps, 5′ phosphates and the terminal phosphorothioate bond. The standard source fetcher and full-bundle oligo scraper were run; Table 4 establishes the sequences and modifications.

PMC2848820 is an **accepted author manuscript**, not the final published article. Its Introduction/native-tag explanation and Methods overview were read as version-qualified orientation. The published SI supplies the actual modeled operations and oligos; no complete equivalence of the two article versions is claimed. The follow-up below records the scoped final published Methods review. The PMC manuscript supplement download is gated, while the publisher SI is available; their complete equivalence has not been established from a filename.

The initial two-original pass and the follow-up cover selected procedural sections. Full linked-source review remains open. The private graph follows the **published SI metagenomic route**, with its separate merging-library output. The P. aeruginosa branch has different initial/final size ranges and omits metagenomic-specific resizing; it is not silently mixed into this instance.

## What identifies a molecule

🟢 Subassembly uses short reads from the native ends of source fragments as tags. The author-manuscript explanation makes this explicit; the published SI's fixed tag-adjacent adapters and 20-base tag read are consistent with that native-end strategy. The model does **not** turn this into an added random 20-base UMI. Tag collisions and repeated genomic sequences remain possible. Genomic end sequences are unassigned; the displayed N20 component stands for the source tag-read span, not a synthesized oligo.

🟢 Complexity is restricted before PCR. Many copies of the retained fragment population are blunt-ligated into concatemers and sheared. An original fragment end remains accessible through its tag-adjacent adapter while a second read samples different shearing breakpoints. Computational grouping and local assembly generate a synthetic long sequence; they do not produce a physically joined long molecule.

## Published metagenomic operations

1. 🟢 Fragment metagenomic DNA with Bioruptor, purify by QIAquick, End-It end-repair and purify again. Select 400–500 bp by 6% TBE electrophoresis and ethanol recovery. Add terminal 3′ A with the source Taq/dATP reaction at 70°C for 20 min and purify.
2. 🟢 Anneal Ad1/Ad1_rc and Ad2/Ad2_rc separately; ligate the source T-tailed adapters with Quick Ligase. Select 400–800 bp to remove free adapters. A Scene reconstructs each source-written duplex, its terminal 3′ T and phosphorylated bottom strand. Full insert/adaptor product geometry remains unassembled.
3. 🟢 Serial dilution followed by real-time PCR imposes a complexity bottleneck. Both amplification primers are physically 5′ phosphorylated. Stop amplification before the end of log phase. Purify; the metagenomic route additionally selects 500–600 bp and repeats amplification. Step 8c divides material among eight reactions, then pools and purifies products. Neither the dilution choice nor the amplification kinetics is replaced with a universal fixed cycle count.
4. 🟢 A separate metagenomic aliquot enters **Step 8d merging-library PCR** with Illum_amp_f_Ad1 and Illum_amp_r_Ad2, using iProof HF. Published SI specifies independent 36×36 paired-end sequencing with Ad1_seq and Ad2_seq. This library pairs native tags from opposite ends computationally. It is not the product of the main breakpoint-adapter workflow and is not physically pooled into that workflow by assumption. The author-manuscript Results reports a different trimmed/read description; the model uses published SI's specified acquisition without treating version differences as a publication error.
5. 🟢 The main aliquot undergoes blunt intermolecular ligation of phosphorylated PCR products into high-molecular-weight concatemers. The **existing molecular population supplies both partners**; no new Ad1 amplification primer is pipetted into this ligation. Bioruptor re-fragmentation, QIAquick cleanup, End-It repair/cleanup, Taq A-tailing/cleanup follow.
6. 🟢 Anneal and ligate Illum_rev/Illum_rev_rc as the breakpoint-adjacent adapter; purify. Its source top strand carries a phosphorothioate bond immediately before the terminal T and its bottom strand a 5′ phosphate. These modifications belong to the physical input oligos, not every polymerase-made copy.
7. 🟢 Physically separate aliquots enter Ad1-specific and Ad2-specific PCRs, each paired with Illum_amp_r. Purify, select the metagenomic 300–450 bp range, perform the final material-generation PCR and QIAquick cleanup. Published SI specifies **Read 1 = 20-base tag, Read 2 = 76-base breakpoint**, with Ad1_seq or Ad2_seq and Illum_seq_r. Complete final product/run-primer geometry remains unassembled.

The model preserves physical fractions and untransferred aliquots. Soluble reaction products persist until physical purification. It does not claim perfect ligation, clonal purity, unbiased size recovery, collision-free tags or a completely assembled final library.

## Source oligos

| Source input | Verbatim or model-derived source ordering string |
|---|---|
| Ad1 | `{{= chem.AD1 }}` |
| Ad1_rc | `/5Phos/{{= chem.revcomp(chem.AD1[:-1]) }}` |
| Ad2 | `{{= chem.AD2 }}` |
| Ad2_rc | `/5Phos/{{= chem.revcomp(chem.AD2[:-1]) }}` |
| Ad1_amp | `{{= chem.OLIGOS['ad1amp'].ordering() }}` |
| Ad2_amp | `{{= chem.OLIGOS['ad2amp'].ordering() }}` |
| Illum_amp_f_Ad1 | `{{= chem.F1 }}` |
| Illum_amp_f_Ad2 | `{{= chem.F2 }}` |
| Illum_amp_r | `{{= chem.RBP }}` |
| Merging reverse | `{{= chem.MERGE_R }}` |
| Illum_rev | `{{= chem.BP[:-1] }}*{{= chem.BP[-1] }}` |
| Illum_rev_rc | `/5Phos/{{= chem.revcomp(chem.BP[:-1]) }}` |
| Ad1_seq / Ad2_seq | `{{= chem.SEQ1 }}` / `{{= chem.SEQ2 }}` |
| Illum_seq_r | `{{= chem.SEQBP }}` |

The source `*` denotes a phosphorothioate **bond** and `/5Phos/` a non-nucleotide terminal phosphate. Canonical matching P5/P7 regions are imported; the other fixed flanks are not assigned undocumented sample-index functions.

## Lineage and remaining scope

BAsE-Seq's Introduction cites and describes Hiatt's earlier preparation, but that paragraph alone does not assert direct adaptation of a molecular component. Similar tag-directed assembly goals do not establish shared reaction chemistry or justify importing BAsE/Loop constructors.

Deferred: final published main article/Methods, the gated manuscript SI's exact identity relative to the publisher SI, uninspected SI figures/results, complete native-DNA/concatemer/breakpoint/read geometry, exact physically retained primer modifications through copying, historical source kit documentation where relevant, remaining linked-source review and independent review. No missing-information claim is accepted; the preview remains private.


## Bounded publication adjudication — 2026-10-30, batch 13

🟢 Published SI defines a complete metagenomic preparation with two T-tailed tag-adjacent adapter duplexes, phosphorylated source bottleneck primers, physical bottleneck and repeated amplification, concatemer formation/reshearing, breakpoint-adjacent adapter and two separate endpoint PCRs/readouts. Main native20nt fragment-end read is a tag directing computational assembly, not an added random dedup UMI. Optional8d36x36 merging library remains physically independent of main20x76 endpoint libraries.

🟡 Original required unassembled_source remains uncovered: Full molecular/read geometry and remaining original scope. Its source LIMIT explicitly includes heterogeneous source DNA, concatemer/breakpoint and final run-primer geometry, which the model has not assembled. Three endpoint K.MOLECULAR problems are not the only barriers. Source inventory is currently runtime enumeration of graph nodes, not independently reviewed literal inventory. The main article body on disk is explicitly associated accepted manuscript, while published SI independently supports this selected recipe; no final-main equivalence is asserted.

Inspected sources: Published publisher SI MOESM439 PDF: Actual Table4 originalPDFp12/printedp11 all modified rows; Protocol1 overview of native-tag/concatemer/breakpoint route; Protocol2 metagenomic finalPCR/size-selection/readout1310–1436; optional8d scope pointers; no full result-figure audit; Associated accepted manuscript PMC2848820 JATS: Actual version metadata header and introduction/native-fragment tag overview, unequal20+76nt paired reads; no whole final comparison.

Remaining actual source/model obligations: Document original model/source hold, no exclusions or semantic narrowing. Replace current graph-enumerating source coverage with literal independently reviewed actual recipe inventory; do not imply that syntax-only replacement establishes missing geometry. Expose actual dATP/dNTP/SYBR supplies separately from enzyme catalyst labels; sonication is a physical condition, not a catalyst. Preserve known5P/PS input orders as physical modifications, not modified residues copied automatically into all products. Actual8reaction source reamplification collection, aliquots/QC/cleanup/concentration and separate endpoint loading remainders need explicit stock allocations; no single finished product is cloned to generate unrelated library members. Do not attach sequencing directly to optional merging PCR reaction mixture without its physical source workup/readout scope. Type finished libraries only where actual corresponding preparation/QC is represented. Retain unknown native/concatemer/genomic junction and run-primer geometry; full final article comparison/cited historical kit originals remain separate actual obligations, not claims that material is absent.

No module changes are made in this adjudication. Fixing the terminal type or changing generic operations to opaque transformations would not establish the original required molecular scope. A future model pass must use an independently reviewed literal source inventory, rather than treating existing runtime enumeration of graph nodes as source evidence. The broad required item remains uncovered; unknown components are not renamed, excluded or covered by a library label. Genuine linked originals and full geometry remain unreviewed/unassembled, not confirmed absent. No sources were acquired and no architecture expansion was undertaken. Existing private builders and normal publication holds remain intact.

## Bounded library preparation review — 2026-12-03

The final published Online Methods confirm the generic end-preparation,
bottleneck PCR, concatemer fragmentation and breakpoint-adapter order.
Its Illumina sequencing paragraph confirms the main 20×76 acquisition and
a separate 36×36 tag-pairing run. The updated graph uses the detailed
publisher supplement for per-reaction scope. [Final published article, author-lab copy](https://shendure-web.gs.washington.edu/documents/hiatt_nature_methods_2010.pdf#page=5)

Supplementary Protocol 2, Steps 8c and 14, specifies eight bulk
reamplifications and four endpoint PCR reactions per Ad1 or Ad2 primer
combination. Each modeled reaction consumes an independent aliquot before
the corresponding branch workup. Step 8c specifies pooling before
purification. Grouping the Step 14 reactions within each branch at the
depicted stage is an inference. The added dNTPs, SYBR Green and buffer
contributions are separate from catalyst roles. The two final endpoint
DNA libraries are typed after the source QIAquick purification.

For optional Step 8d, the supplement documents PAGE assessment and the
sequencing handoff. The intervening preparation for flow-cell loading
remains unresolved. Full concatemer, breakpoint and run-primer geometry
and related historical kit documentation also remain open. No reads were
sampled in this pass.

Published Supplementary Protocol 2, Steps 8d, 9 and 13, assigns
separate contributions from the bulk metagenomic stock to tag pairing
and concatemerization. The private graph records those allocations.
It also separates Qubit measurement of the recovered A-tailed DNA
from the measured stock entering breakpoint-adapter ligation.
Untransferred stock remains open.


The two metagenomic sequencing branches show their distinct Table 4 tag-read oligos and the shared breakpoint-read oligo as separate inputs. Supplementary Protocol 2 step 16 assigns them to the reported paired-end run. The graph leaves occupied primer contacts on the native library unresolved. [Published article and supplement](https://doi.org/10.1038/nmeth.1416)

The breakpoint view preserves a duplex with unknown sequence through blunt end repair and 3′ dA tailing at opposite ends. The selected downstream adapter panel shows the supported local bond and leaves the opposing seal open. Readout for the physically separate tag-pairing assay is 36 bases on each mate. [Published Supplementary Protocol 2, Steps 8d and 11–13](https://doi.org/10.1038/nmeth.1416)

The official SRA010316 package identifies the lake-sediment subassembly run as SRR032417 and the independent pairing run as SRR032416. Stored mates are fixed at 20/76 and 36/36 bases respectively, both on Illumina Genome Analyzer II. The subassembly run record leaves Ad1 and Ad2 allocations open. [Subassembly run](https://www.ncbi.nlm.nih.gov/sra/SRR032417) [Tag-pairing run](https://www.ncbi.nlm.nih.gov/sra/SRR032416)

## Final libraries (2026-12-21 review)

🟡 The final libraries follow from the published Supplementary Table 4
orders. Illum_amp_f_Ad1 and Illum_amp_f_Ad2 are the P5 flow-cell arm
followed by the full Ad1_seq or Ad2_seq sequencing oligo; Illum_amp_r is
the P7 arm followed by Illum_seq_r. Illum_seq_r ends in the Illum_rev
sequence, whose 3′ T pairs with the breakpoint dA, so Read 2 starts at
the first genomic base after the new breakpoint. Ad1_seq ends with the
Ad1 3′ T, so Read 1 (20 bases) starts at the native fragment end (the
tag). The Step 15 reamplification with the same primer pair is modelled
as an exact PCR on that amplicon; it is inferred because the paper prints
only the primers. The Ad2 branch is the same with Ad2_seq.

🟡 The Step 8d tag-pairing library uses Illum_amp_f_Ad1 with
Illum_amp_r_Ad2 (P7 + Ad2_seq), so only fragments with Ad1 at one end and
Ad2 at the other are amplified; Ad1_seq and Ad2_seq read 36 bases of the
two native ends.

🟡 The concatemer and breakpoint views follow one Ad1-started PCR product
(Ad1_amp copies carry the 5′ phosphate needed for blunt joining). The
neighbouring product end, insert lengths and the Ad1/Ad2 orientation mix
are placeholders. The PMC NIHMS copy of the SI is not needed because the
published SI (MOESM439) was read. Kits in Protocol 2 are standard
reagents without sequence content.
