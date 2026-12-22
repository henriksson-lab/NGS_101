# ACT-seq: antibody complex precedes chromatin targeting

Carter et al. (2019), [Mapping histone modifications in low cell number and single cells using antibody-guided chromatin tagmentation (ACT-seq)](https://doi.org/10.1038/s41467-019-11559-1).

## Sources and corrected identity

One reader,28October2026; three originals: published PMC6702168 JATS (Results and all preparation/library/sequencing Methods); corrected publisher Supplementary Data2 workbook, file41467_2019_11559_MOESM3_ESM.xlsx (Sheet1, all named bulk and single-cell oligo rows); [2020 Author Correction](https://doi.org/10.1038/s41467-020-18309-8), full notice. Mandatory oligo scraper run; hits/modifications verified in corrected workbook. No preprint chemistry adopted. Capped pass, not a completed review or missing-information audit.

🟢 **Published correction matters:** the original Supplementary Data2 duplicated Data1. The current publisher workbook (md5 faf90e8f9fa86272817fa1c3ccda94d7) contains the oligo list. The locally fetched PMC-named workbook (md5 7bc556f080952a6bdd587304ace63fef) instead contains mapping-statistics sheets. This is a correction and stale mirror, not conflicting oligo values. Use the corrected publisher workbook; retain both document identities. No adapter architecture may be inferred from the stale workbook.

## Scope

🟢 ProteinA is fused to the N terminus of Tn5. Adapter-loaded PA-Tnp is incubated with the selected antibody *before* exposure to permeabilized cells. Binding and washing precede Mg activation. Unlike the source-owned CUT&Tag sequence of separate chromatin antibody recruitment, ACT specifies a preassembled antibody/transposase complex. Similar final adapters do not authorize importing its recipe.

The schematic represents the published bulk method and its printed example index pair. iACT is retained as a source-described branch in these notes, not silently equated with the bulk endpoint.

## Corrected source oligos, verbatim 5′→3′

| Workbook name | Sequence |
|---|---|
| pMENTS, annealed to all complex barcodes | 5′Phos-CTGTCTCTTATACACATCT |
| Bulk-cell5′ Complex Barcode | TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG |
| Bulk-cell3′ Complex Barcode | GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG |
| Bulk-cell5′ Library Barcode | AATGATACGGCGACCACCGAGATCTACAC TAGATCGCTCGTCGGCAGCGTCAGATGTGTATAAGAGACAG |
| Bulk-cell3′ Library Barcode | CAAGCAGAAGACGGCATACGAGAT CATGCCTAGTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG |
| Single-cell5′ Complex Barcode#1 | ACACTCTTTCCCTACACGACGCTCTTCCGATCTCATTGGTAGATGTGTATAAGAGACAG |
| Single-cell3′ Complex Barcode#1 | GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCTCGTAATAGGAGAGATGTGTATAAGAGACAG |
| Single-cell Universal5′ Library Barcode | AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT |
| Single-cell Unique Library Barcode#1 | CAAGCAGAAGACGGCATACGAGATCGTGATGTGACTGGAGTTCAGACGTGTGCTCTTCCGATC*T |

Spaces within bulk PCR rows preserve source index grouping. Workbook calls `*` phosphothiolate bonds; the molecular modification is represented as the printed terminal phosphorothioate bond, without changing the source spelling. The single-cell workbook has16 first-arm variants,12 second-arm variants and96 second-round index primers; those are distinct component families, not192 or96 additional protocols.

## Bulk reaction order

1. 🟢 PA-Tnp loads the5′/3′ complex adapters (each annealed to phosphorylated pMENTS); 10min25°C in complex formation buffer, then antibody60min25°C.
2. 🟢 Permeabilize HEK293T cells10min on ice in complex buffer (Tris,150mMNaCl,0.05%Triton,12.5%glycerol). Prepare1000-cell aliquots, bind antibody-bound PA-Tnp60min at room temperature, three washes and rinse.
3. 🟢 Activate with10mMMgCl2,30min37°C. Stop with EDTA/SDS/ProteinaseK60min55°C. Phenol/chloroform and ethanol precipitation recover DNA.
4. 🟢 Phusion PCR begins72°C5min, then15cycles98°C10s/65°C30s/72°C15s, final72°C5min. Initial extension is represented separately from PCR amplification. Gel-excise desired fragments and QIAquick purify; source assigns no universal fragment-size range in this section.
5. 🟢 HiSeq2500 paired-end sequencing. Exact cycle lengths and loaded sequencing-primer oligos are unassigned in this capped model. Printed PCR and loaded adapter sequences establish their own binding relationships; run primers are not automatically the PCR primers.

🟡 A/B, A/A and B/B end classes follow from the two loaded adapter identities. Their frequencies, actual Tn5 dimer composition and same-end physical fates are not established by the source. Draw the inferred productive A/B branch without calling all molecules dual-index libraries. Derive endpoint and index orientation from PCR primers, not colour or side labels.

## iACT branch and caveats

🟢 Results describe5000cells/well, whereas Methods “Single-cell chromatin binding” describes10000cells/well. Both use a first indexed96-well complex-binding plate, pooled cells then FACS18cells/well into a second96-well plate. Mg transposition occurs *after* redistribution. Second-round universal5′ and distinct3′ index PCR uses18cycles, followed by pooled MinElute and gel cleanup. The difference in first-well density is retained as a published discrepancy and not resolved by borrowing bulk settings. Exact barcode-subset/well pairing and single-cell read-cycle assignment are deferred.

## Ancestry and deferred sources

🟢 Article Results explicitly calls iACT barcode multiplexing similar to references14/15 (Rosenberg2018 SPLiT-seq; Cusanovich2015 combinatorial indexing). This supports conceptual combinatorial-index ancestry, not inheritance of their adapter sequences or target chemistry. Article Methods points to the Illumina Adapter Sequences document only for design background. Exact oligos are independently supplied by corrected Data2. Linked ProtocolExchange DOI10.1038/protex.2019.026 and source-linked Addgene121137 are deferred within the three-original cap; no chemistry-completeness claim depends on unread versions. Other single-cell-family members, detailed run masks and second independent reader remain open; no absence claim accepted.

## Bulk PCR material handoff

The bulk Methods add both indexing primers and the Phusion master mix to the extracted DNA before the initial extension. The model now represents that single reaction and carries its components into the cycling stage. Both exact primer footprints are checked on the conditional filled A/B molecule. The manufacturer’s M0531S specification identifies polymerase, dNTPs and HF buffer as components of the same stock. The study lot and native gap occupancy remain unresolved. [Published bulk Methods](https://doi.org/10.1038/s41467-019-11559-1), [NEB M0531S specification](https://www.neb.com/en-us/-/media/catalog/certificates-of-analysis/m/0/m0531s_v2_10289559.pdf)

## Bulk transposition stop and extraction

The published bulk Methods place the EDTA, SDS and Proteinase K treatment
before phenol/chloroform extraction, ethanol precipitation and pellet
resuspension. The graph now shows the three reagent roles in the single
stop incubation and carries the aqueous DNA through precipitation into PCR.
The recovered DNA ends remain unresolved before the initial extension.

The [cited Protocol Exchange DOI](https://doi.org/10.1038/protex.2019.026)
did not expose its full text in this pass. The author-linked Research
Square copy identifies itself as v1 and links to that version of record.
Its steps 18–21 agree on the separate stop incubation but specify column
cleanup, 18 PCR cycles and a stated gel range. Those settings remain scoped
to that source. The selected workflow uses the article's extraction, 15
cycles and unspecified gel range.
[Research Square v1, pp. 5–6](https://www.researchsquare.com/article/nprot-7399/latest.pdf)

## Identity of the retained transposase

The article specifies pET15bpATnp as the expression vector and nickel-bead
purification of the resulting fusion. The original Addgene 121137 record
identifies the deposited insert as His₆-tagged Protein A–Tn5. The graph
now traces the catalytic function through the loaded fusion and washed
chromatin into Mg-activated tagmentation. The two views of the retained
complex represent the substrate and its associated catalyst.
[Addgene 121137 depositor record](https://www.addgene.org/121137/)

## Bulk gel recovery

The published bulk Methods place agarose excision before QIAquick Gel
Extraction Kit 28506. The graph preserves the selected library duplex
through the excised gel, then into the recovered fraction. The source
leaves the selected size interval unassigned.
[Published ACT-seq Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6702168/)

### Checkpoint 3920 source follow-up

Published bulk Methods print QIAquick Gel Extraction Kit catalog #28506. The July 2002 QIAGEN handbook lists 28704/28706 for that product family. Both handbook extraction routes dissolve excised agarose before separating DNA on silica. The study stock and extraction variant are unconfirmed. The conditional workflow makes the dissolved gel and eluted library separate states. It leaves the precise catalog identity, buffer recipe and column handling open. [Published bulk ACT-seq Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6702168/) [QIAGEN handbook](https://kirschner.med.harvard.edu/files/protocols/QIAGEN_QIAquickSpin_EN.pdf)

### Unresolved-primer round (20 December 2026)

- 🟡 Sequencing primers: the bulk Methods (PMC6702168 Sequencing and data analysis,
  `.pdf.txt` lines 863–866) report HiSeq 2500 paired-end reads without read lengths or
  index acquisition; the GEO deposit GSE125971 was not sampled this round. The page now
  declares the standard Illumina Nextera Read 1/Read 2 (and candidate index) primers,
  inferred under the 2026-12-20 standard-vendor-chemistry rule: the printed A and B arms
  in corrected Data2 are exactly Nextera S5+ME and S7+ME, so the standard primers land on
  them by computation. Index acquisition stays a stated source limit (not reported).
- 🟡 Same-end classes: A/A and B/B fragments carry one printed arm at both ends; only one
  of the two bulk library primers can amplify them, so their products lack either P5 or
  P7 and cannot yield paired reads. Their proportion is not reported by the source.
