# TCP-seq — applied footprint frontend and PDD probes

[Translation complex profile sequencing](https://doi.org/10.1038/nature18647), Nature 2016. The published Methods were recovered in a [mirror of the publisher article](https://www.academia.edu/84030129/Dynamics_of_ribosome_scanning_and_recycling_revealed_by_translation_complex_profiling). The source review also records the 2016 Supplementary Discussion and Table 3, and the scoped use of the authors’ 2017 detailed protocol.

## Actual preparation boundary

🟢 SupplementaryDiscussion2a286–340 describes the authors' applied preparation, rather than only a proposed inventory. They elected in-vivo formaldehyde crosslinking to immobilize initiating SSU on mRNA. Their first ultracentrifugation sediments mRNAs carrying at least one translating ribosome; completely untranslated mRNAs, even with SSU, are excluded from this initial population. This physical population filter is a specific TCP frontend and cannot be inferred from an ordinary Ribo-seq endpoint.

🟢 The same sample yields SSU-associated and ribosome-associated footprint populations. The private graph selects the SSU branch and retains the other fraction as unresolved. It represents the initial fixation/sedimentation explicitly, followed by an opaque footprint-generation/fractionation boundary. The exact fixation dose/time, quench, lysis, nuclease, gradient setup, fraction cuts and footprint end chemistry are unassembled in the selected source scope. The cited prior report's1–3% formaldehyde is not treated as an executed TCP concentration.

🟢 The authors intentionally did not impose stringent footprint size selection or remove rRNA at the RNA level in this applied route. Instead they used cDNA-based probe-directed degradation(PDD), references34/35. Observed scanning footprints approximately19–75nt describe results, not a supplied gel-selection window. Low PCR duplication is reported; whole PCR primers/cycles and ordering of finishing steps remain unassembled. These are limited source-positive statements about this selected discussion, not accepted claims that other source material omits a detail.

## Regional probe binding

The visible depletion workflow shows the source Table 3 probe 18S-1 annealed to an inferred complementary cDNA interval. The cited 2014 PDD original (Figure 1C and Methods) places probe annealing before duplex-directed digestion. The defining Methods identify Evrogen duplex-specific nuclease. Exact occupied TCP-seq substrates and cleavage positions remain unresolved. Review of the cited 2015 detailed PDD protocol remains open.

## Source DNA probes

🟢 The workbook's internal sheet name says “SI Table1 - RNA fragment reads”, but its printed heading is **Supplementary Information Data - Table3** and it identifies the listed strands as5′→3′ DNA probes used to deplete rRNA-containing library cDNA by PDD. Every sequence cell A4:D53 was independently compared with original ZIP/XML orderings; no chemical-modification token occurs in these sequence cells. No whole target cDNA strand, primer landing or PDD nuclease recipe is inferred solely from these probe sequences.

The final row is named **5S-1** but its source target column says **5.8S rRNA**, whereas the preceding5.8S-1 row also names5.8S. Both literal labels are retained; actual target assignment is not silently repaired.

| Source name | Verbatim DNA ordering5′→3′ |
|---|---|
| 18S-1 | `CTGGTTGATCCTGCCAGTAGTCATATGCTTGTC` |
| 18S-2 | `CAAAGATTAAGCCATGCATGTCTAAGTATAAGC` |
| 18S-3 | `CAGTGAAACTGCGAATGGCTCATTAAATCAG` |
| 18S-4 | `CATGGTATAACTGTGGTAATTCTAGAGCTAATACATGC` |
| 18S-5 | `TGGAAGAGATGTATTTATTAGAT` |
| 18S-6 | `TGATGATTCATAATAACTTTTCGAATCGCATGGC` |
| 18S-7 | `TGGCGATGGTTCATTCAAATTTCTGCCCTATCAACTT` |
| 18S-8 | `TCCTAATTCAGGGAGGTAGTGACAATAAATAACGA` |
| 18S-9 | `TACCTTAACGAGGAACAATTGGAGGGCAAGTC` |
| 18S-10 | `GGGCAAGTCTGGTGCCAGCAGCCGCGGTAATTCCAGCTCC` |
| 18S-11 | `TTCCAACGGGGCCTTT` |
| 18S-12 | `TTGAAAAAATTAGAGTGTTCAAAGCAGGCGT` |
| 18S-13 | `TTGCTCGAATATATTAGCATGGAATAATAGAAT` |
| 18S-14 | `ATGATTAATAGGGACGGTCGGGGGCAT` |
| 18S-15 | `TGCCAAGGACGTTTTCATTAATCAAGAACGA` |
| 18S-16 | `ACTATGCCGACTAGGGATCGGGTGGTGTT` |
| 18S-17 | `CCCACTCGGCACCTTACGAGAAATCAAAGTCTT` |
| 18S-18 | `AGGTCCAGACACAATAAGGATTGACAGAT` |
| 18S-19 | `AGTTGGTGGAGTGATTTGT` |
| 18S-20 | `CGCTACACTGACGGAGCCAGCGAGT` |
| 18S-21 | `GATTGAATGGCTTAGTGAGGCCTCAGGATC` |
| 18S-22 | `AGCGGAGAATTTGGACAAACTTGGTCATT` |
| 18S-23 | `ACCTGCGGAAGGATCATTA` |
| 18S-24 | `ACCTGCGGAAGGATCATTAAAAAAA` |
| 25S-1 | `GACCTCAAATCAGGTAGGAGTACCCGCTGAACT` |
| 25S-2 | `GGAAAAGAAACCAACCGGGATTGCCTTAG` |
| 25S-3 | `CTTGGAACAGGACGTCATAGAGGGTGAGAATC` |
| 25S-4 | `AGAGTCGAGTTGTTTGGGAATGCAGCTCTAAGT` |
| 25S-5 | `CAGTGATGGAAAGATGAAAAGAACTTTGAAAAG` |
| 25S-6 | `GCCAGCATCAGTTTTGGTGGCAGGAT` |
| 25S-7 | `AATACTGCCAGCTGGGACTGAGGACTG` |
| 25S-8 | `TCTAACGTCTATGCGAGTGTTTGGGTGTAAAAC` |
| 25S-9 | `CAAGAGGTGCACAATCGACCGATCCTGA` |
| 25S-10 | `ATCGAACCATCTAGTAGCTGGTTCCTGCCGAAGT` |
| 25S-11 | `ACGTAGAGTTAAGGTGCCGGAATACACGCTC` |
| 25S-12 | `GGACGTGGGTTAGTCGATC` |
| 25S-13 | `GGATTCTTCACGGTAACGTAACTGAATG` |
| 25S-14 | `CAGCTTATCACCCCGGAATTGGTTTA` |
| 25S-15 | `CCGGAGATGGGGTCTT` |
| 25S-16 | `GCTTGTGACGGCCCGTGAAAATCCACAGGAAGG` |
| 25S-17 | `TCCACAGGAAGGAATAGTTTTCATGCCAGGTCGTAC` |
| 25S-18 | `TCAAAGTGAAGAAATTCAACCAAGCGCGGGTAA` |
| 25S-19 | `GAGGGTGTAGAATAAGTGGGAGCTTCGGCGC` |
| 25S-20 | `CACGTTCTAGCATTCAAGGTCCC` |
| 25S-21 | `ATACCGAAGCAGAATTCGGTAAGCGTTGGATTGT` |
| 25S-22 | `GATGGATACGAATAAGGCGTC` |
| 25S-23 | `TGCTGGCGAATTGCAATGTC` |
| 25S-24 | `AATCATTTGTATACGACTTAGATGTACAACGGG` |
| 5.8S-1 | `GGGCATGCCTGTTTGAGCGTCATT` |
| 5S-1 | `ACGCGAAACTCAGGTGCTGCAATCT` |

## Model limits and remaining sources

The private graph includes every listed source probe as an actual PDD contributor, with whole single-stranded Scene states. An opaque cDNA-library boundary precedes PDD; it does not substitute an unverified standard ribosome-profiling library recipe. Physical first-sedimentation and SSU/ribosome fractions, loading allocation and untransferred stock remain explicit. PDD reaction product fragments/yield, whole cDNA/end geometry, occupied adapter/RT/PCR geometry remains unassembled.

At the initial capped pass, the defining Methods were inaccessible. The review now includes the indexed mirror. Some source-linked datasets and Extended Data originals remain unread. An uninspected or unavailable source does not establish absence. The source-review record preserves a late recording of the initial SI identity-header read; total unique originals stayed within three. This capped pass is not a full source or missing-information audit.

## Source-qualified preparation page

The public page now uses a validated protocol graph with explicit reviewed source inventories and physical-fate typing. Its full workflow and unresolved chemistry remain visible in an expandable section. Whole experimental molecules and source-unassigned read geometry are not supplied by defaults. The applied2016supplementary workflow is retained without substituting the later2017recipe.

### Footprint digestion and fractionation

The original Supplementary Discussion describes RNase digestion before
the sedimentation-velocity separation of SSU-associated protected RNA.
The schematic now shows digestion and physical fractionation as distinct
steps before the selected SSU library workflow. The nuclease identity,
digestion conditions and exact fraction boundaries remain open.
[Published supplementary discussion](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnature18647/MediaObjects/41586_2016_BFnature18647_MOESM91_ESM.pdf)

The original Supplementary Discussion specifies cDNA-based
probe-directed degradation. The graph now identifies this operation
as digestion following DNA probe hybridization. The treated mixture
continues into library finishing, with the exact digestion recipe
and physical recovery of its products unassigned.
[Published supplementary discussion](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnature18647/MediaObjects/41586_2016_BFnature18647_MOESM91_ESM.pdf)

### Recovery after probe-directed degradation

The 2016 Methods describe EDTA quenching after duplex-specific nuclease treatment,
then phenol–chloroform extraction and Micro Bio-Spin P-6 gel filtration. The
recovered cDNA is the template for indexed PCR. The original specifies a broad
post-PCR gel selection of 10–250 nt for the insert. The occupied historical
primer contacts remain unassembled. [Defining Methods](https://www.academia.edu/84030129/Dynamics_of_ribosome_scanning_and_recycling_revealed_by_translation_complex_profiling)

## Acquisition and processing

The authors report 150 nt single-end reads on HiSeq 2500. Quality trimming and
adapter trimming precede insert filtering and mapping. The article labels
SRP074093 as the read collection with poly(A) tracts and separately links the
mapped dataset. Exact index acquisition and whole-library primer landing are
still unresolved. [Defining Methods and data availability](https://www.academia.edu/84030129/Dynamics_of_ribosome_scanning_and_recycling_revealed_by_translation_complex_profiling)

### Footprint RNA preparation before cDNA

The authors’ 2017 detailed protocol (steps 63–86) describes
deblocking and recovering the isolated footprint RNA, preparing
its ends with T4 PNK, adding a 3′ poly(A) tail, and recovering
the tailed RNA by phase transfer and gel filtration. The
schematic shows these as inferred stages after the selected
SSU fraction. The defining 2016 paper reports sequencing reads
with poly(A) tracts. That observation does not assign the detailed
reagents or the historical cDNA primer and closure geometry.
[2016 article](https://www.nature.com/articles/nature18647)
· [2017 detailed protocol](https://doi.org/10.1038/nprot.2016.189)

## Split-adaptor reverse transcription reference

The authors' 2017 detailed protocol uses the oligo(dT) portion of a
split-adaptor primer to anneal to added poly(A). SuperScript III extends
that primer into the footprint. The schematic shows a representative
pairing window and keeps the PCR arm and internal spacer outside it.
The 2016 Methods print a phosphorylated split-adaptor primer. After copying,
exonuclease I digests excess primer and AMPure recovers cDNA. RNase A/T
treatment precedes intramolecular CircLigase II closure. The closure
reaction is quenched, and a second AMPure recovery supplies circular cDNA
for PDD. The schematic leaves the exact insert-dependent closure bases open.
[2016 Methods](https://www.academia.edu/84030129/Dynamics_of_ribosome_scanning_and_recycling_revealed_by_translation_complex_profiling)

[Detailed protocol, steps 87–94](https://openresearch-repository.anu.edu.au/server/api/core/bitstreams/553b8c83-68c0-4fa5-8fa2-f767092174bc/content)

The cDNA-based depletion step and its quench now show both the
probe-paired digestion-product class and the residual library cDNA
class. The subsequent workup carries the recovered preparation into
PCR. The source does not assign individual digest fragments or their
recovery.
