# Repair-seq (neuronal synthesis)

[Reid et al., defining Science article](https://doi.org/10.1126/science.abb9032), *Incorporation of a nucleoside analog maps genome repair sites in postmitotic human neurons* (2021).

🟢 Actual received source: associated author manuscript NIHMS1747554/PMC9179101, main89 and Figure1 caption270. It is not a claimed final-equivalent body. The manuscript delegates Materials and Methods to supplementary material at193. The actual named FigsS1–S20/MatMeth/References PDF is gated/TDM and was not acquired. The standard fetch also downloaded a superseded preprint; it was not read or used as chemistry authority. Mandatory scraper on the whole bundle returned zero sequence hits, not a claim that the full method lacks primers.

## Positive preparation scope

🟢 The associated manuscript says human embryonic stem cell-induced neurons (ESC-iNs) were labeled with EdU for24h. Figure1 caption specifies: culture neurons with EdU24h, isolate their genomes, fragment by sonication, perform a click reaction adding biotin to EdU, enrich biotin-DNA fragments on streptavidin beads, and subsequently amplify. This is a positive preparation sequence beyond the abstract, but supplies neither a complete recipe nor all molecular classes.

🟡 The graph starts from prepared ESC-iNs. Cellular uptake/metabolic conversion of EdU and nonreplicative incorporation are opaque; no fresh in-vitro EdUTP addition is invented. The click-biotin reagent contributes matter, rather than only a condition. No particular azide linker, catalyst formulation, concentration, DNA extraction kit, adapter orientation, primer ordering, PCR cycle count, sequencer or run mask is borrowed. Source-bound retained/flowthrough fractions are distinct, with capture specificity and yields unassigned. A prepared amplification/library stock remains opaque because actual chemistry is delegated to the gated MatMeth supplement.

## Limits

One associated manuscript original was read in this pass, including source identity, main89, Figure1caption270 and MatMeth delegation193. This supports a coarse private model only. Exact supplement: `NIHMS1747554-supplement-Figs__S1-S20___Mat___Meth__Refs_.pdf` at the PMC manifest URL. Other study RNA/ATAC/ChIP/Hi-C libraries are comparators, not steps in Repair-seq. The CRISPR perturbation-outcome method with the same name is a separate molecular preparation. The concurrently noted Wu et al. study is not split into another protocol here without a demonstrated boundary. No missing-information claim passed an absence audit.

## Bounded library handoff — 2026-12-03

Reid and Gage’s 2021 author-posted “Repair-Seq” protocol explicitly cites the defining *Science* paper. Steps 24–44 place preparation of the adapter-bearing DNA with Swift Accel-NGS 2S before biotin pull-down. Step 45 combines same-sample preparations after the pre-capture cleanup. The revised private graph shows adapter preparation before streptavidin selection, retention of the washed bead fraction for amplification, and recovery of the amplified library eluate. These source-positive transitions refine the associated article’s condensed Figure 1A caption. [Author protocol](https://bio-protocol.org/exchange/preprintdetail?id=1011&type=3)

The author protocol identifies beads as the template in step 53 and in the “Sample (T1 beads)” table entry. The same subsection describes an eluted library and gives 10 µL and 20 µL bead inputs in different locations. The private model follows the physical bead-associated precursor and leaves the exact indexing aliquot unresolved. The publisher-listed `abb9032_reid_sm.pdf` returned HTTP 403 through the source tool. Exact kit revision, primer bodies, amplification volumes and sequencing read geometry remain open.

The indexed PCR now tracks the separate Index D50X and Index D7XX
primers from step 54 and the R2, R3 and R4 contributions from step 55.
The geometry shows the bead-associated template with two adapter
regions. Exact primer members and landing positions remain open.
[Author protocol, steps 53–55](https://bio-protocol.org/exchange/preprintdetail?id=1011&type=3)

## Swift preparation before streptavidin enrichment

The author protocol steps 24–44 specify two Swift repair reactions and
two adapter ligations, with separate physical recoveries. Ligation I uses
the Y2 truncated-adapter contribution and Ligation II uses the B2
non-indexed adapter contribution. Step 45 pools eluates from the same
sample before streptavidin capture. The graph now follows one preparation
and the other same-sample contributions into that pool. Historical
adapter strand orders and occupied junctions remain unverified.
[Author-posted Repair-seq protocol](https://bio-protocol.org/exchange/preprintdetail?id=1011&type=3)

## Published sequencing endpoint

The Science Supplementary Materials, Repair-Seq section, pp. 4–5, identifies
the selected library as dual-indexed and sequenced as paired-end reads on an
Illumina NextSeq 500 after pooling. The study-specific cycle counts and occupied
primer contacts remain open. [Published Supplementary Materials](https://www.science.org/doi/suppl/10.1126/science.abb9032/suppl_file/abb9032_reid_sm.pdf)
