# TCP-seq — applied footprint frontend and PDD probes

[Translation complex profile sequencing](https://doi.org/10.1038/nature18647), Nature 2016. The source review records the publisher Methods, the 2016 Supplementary Discussion and Table 3, and the scoped use of the authors’ 2017 detailed protocol. [Publisher PDF](https://link.springer.com/content/pdf/10.1038/nature18647.pdf)

## Actual preparation boundary

🟢 SupplementaryDiscussion2a286–340 describes the authors' applied preparation, rather than only a proposed inventory. They elected in-vivo formaldehyde crosslinking to immobilize initiating SSU on mRNA. Their first ultracentrifugation sediments mRNAs carrying at least one translating ribosome; completely untranslated mRNAs, even with SSU, are excluded from this initial population. This physical population filter is a specific TCP frontend and cannot be inferred from an ordinary Ribo-seq endpoint.

🟢 The published yeast Methods give a paraformaldehyde addition followed by glycine quenching, cryogenic lysis and clarification, retention of the first gradient pellet at 80S or faster, E. coli RNase I digestion and separation on a 7.5–30% sucrose gradient. The graph follows the small-subunit (SSU) fraction. The ribosome fraction has its own library.

🟢 The authors intentionally did not impose stringent footprint size selection or remove rRNA at the RNA level in this applied route. Instead they used cDNA-based probe-directed degradation(PDD), references34/35. Observed scanning footprints approximately19–75nt describe results, not a supplied gel-selection window. The Methods describe a broad post-PCR gel cut equivalent to 10–250 nt of insert.

## Regional probe binding

The visible depletion workflow shows the source Table 3 probe 18S-1 annealed to an inferred complementary cDNA interval. The cited [2015 PDD protocol](https://openresearch-repository.anu.edu.au/server/api/core/bitstreams/1ad5eba5-d98a-49a1-bc5e-a06bf2964c9a/content), Figure 11.15.1A and Basic Protocol 1, shows that annealed probes direct nuclease cleavage of target circles and that surviving circles supply PCR. The defining Methods identify the Evrogen duplex-specific nuclease and local cycling conditions. Exact occupied targets and cleavage positions remain unassigned.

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

All 50 listed probes enter PDD. The graph distinguishes the indexed library route from the competing ribosome fraction and shows the probe binding and product populations at regional scale. The full sequence and cleavage details of the excluded fragments remain open.

At the initial capped pass, the defining Methods were inaccessible. The review now includes the indexed mirror. Some source-linked datasets and Extended Data originals remain unread. An uninspected or unavailable source does not establish absence. The source-review record preserves a late recording of the initial SI identity-header read; total unique originals stayed within three. This capped pass is not a full source or missing-information audit.

## Source-qualified preparation page

The public page now uses a validated protocol graph with explicit reviewed source inventories and physical-fate typing. Its full workflow and unresolved chemistry remain visible in an expandable section. Whole experimental molecules and source-unassigned read geometry are not supplied by defaults. The applied2016supplementary workflow is retained without substituting the later2017recipe.

### Footprint digestion and fractionation

The original Supplementary Discussion describes RNase digestion before
the sedimentation-velocity separation of SSU-associated protected RNA.
The schematic now shows digestion and physical fractionation as distinct
steps before the selected SSU library workflow. The defining Methods name E. coli RNase I and give the sucrose gradient and collected SSU and ribosome fractions.
[Published supplementary discussion](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnature18647/MediaObjects/41586_2016_BFnature18647_MOESM91_ESM.pdf)

The original Supplementary Discussion specifies cDNA-based
probe-directed degradation. The graph now identifies this operation
as digestion following DNA probe hybridization. The treated mixture
continues into library finishing, with the composition of the carried fragments unassigned.
[Published supplementary discussion](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnature18647/MediaObjects/41586_2016_BFnature18647_MOESM91_ESM.pdf)

### Recovery after probe-directed degradation

The 2016 Methods describe EDTA quenching after duplex-specific nuclease treatment,
then phenol–chloroform extraction and Micro Bio-Spin P-6 gel filtration. The
recovered cDNA is the template for indexed PCR. The original specifies a broad
post-PCR gel selection of 10–250 nt for the insert. The retained circular cDNA supplies the native P5 and indexed P7 PCR-primer pair. The frozen gel slices yield an aqueous DNA fraction through a cellulose acetate filter. Extraction and precipitation recover DNA for a capillary electrophoresis check and sequencing. [Publisher Methods](https://link.springer.com/content/pdf/10.1038/nature18647.pdf)

## Acquisition and processing

The authors report 150 nt single-end reads on HiSeq 2500. Quality trimming and
adapter trimming precede insert filtering and mapping. The article labels
SRP074093 as the read collection with poly(A) tracts and separately links the
mapped dataset. The physical six-base index window is defined. The exact selected index and standalone index acquisition remain unresolved. [Publisher Methods and data availability](https://link.springer.com/content/pdf/10.1038/nature18647.pdf)

### Footprint RNA preparation before cDNA

The defining 2016 Methods describe hot acid–phenol recovery of the crosslinked
footprint fraction, T4 PNK end repair without ATP, and E. coli poly(A)
polymerase tailing. Ethanol precipitation recovers the tailed RNA. These are
native operations. The later 2017 detailed protocol remains a source comparison.
[2016 article](https://www.nature.com/articles/nature18647)
· [2017 detailed protocol](https://doi.org/10.1038/nprot.2016.189)

## Split-adaptor reverse transcription reference

The 2016 Methods print the split-adaptor primer, including its 5′ phosphate,
both PCR arms, internal nine-carbon spacer and terminal oligo(dT) anchor.
SuperScript III copies the footprint from a representative poly(A) contact. After copying,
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


## Native indexed duplex and read entry

The 2016 Methods and the referenced 2015 PDD protocol print the same PCR
primer orders. The PDD original also shows their geometry in Figure 11.15.1B/C
and specifies the orders in Support Protocol 7 (printed p. 11.15.23).

| Reagent | DNA order, 5′→3′ |
|---|---|
| Split-adaptor RT primer | `/5Phos/GATCGTCGGACTGTAGAACTCTGAACG/iSp9/GTGACTGGAGTTCCTTGGCACCCGAGAATTCCATTTTTTTTTTTTTTTTTTTTVN` |
| P5 PCR primer | `AATGATACGGCGACCACCGAGATCTACACGTTCAGAGTTCTACAGTCCGA` |
| Indexed P7 PCR primer | `CAAGCAGAAGACGGCATACGAGAT[6-base Illumina index]GTGACTGGAGTTCCTTGGCACCCGAGAATTCCA` |

CircLigase II brings the footprint cDNA’s 3′ end next to the RT oligo’s
phosphorylated 5′ arm. The P5 PCR primer contacts that arm and copies across the
closure and around the fragment side of the circle. Its daughter provides the
binding strand for the P7 primer. The sequenced duplex contains P5, the copied
TruSeq Small RNA Read 1 site, the footprint in transcript orientation, the
copied anchor and poly(A) tract, and the arm leading into the sample index and
P7. The original iSp9 segment lies outside that amplifiable arc. The PDD
protocol gives the same order and the compatible TruSeq configuration in the
original experiment supports the inferred primer contact.
[2016 native Methods](https://www.academia.edu/84030129/Dynamics_of_ribosome_scanning_and_recycling_revealed_by_translation_complex_profiling) ·
[2015 PDD original, Figure 11.15.1](https://openresearch-repository.anu.edu.au/server/api/core/bitstreams/1ad5eba5-d98a-49a1-bc5e-a06bf2964c9a/content) ·
[Illumina TruSeq Small RNA reference guide 15004197 v02](https://www.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_truseq/truseqsmallrna/truseq-small-rna-library-prep-kit-reference-guide-15004197-02.pdf)

The report names 150-nt single-end HiSeq 2500 acquisition. The archive entry
SRR3458591 in SRP074093 is the wild-type yeast SSU fraction and lists a single
biological FASTQ. No index file is identified in that record. Index 1 is shown
as an inferred possible contact, while its acquired cycles and the selected
hexamer remain open. No reads were sampled in this pass because the reviewed
originals already establish both physical termini and the archive does not list
an index read to resolve the selected hexamer.
[Wild-type SSU archive record](https://www.ebi.ac.uk/ena/browser/view/SRR3458591)
