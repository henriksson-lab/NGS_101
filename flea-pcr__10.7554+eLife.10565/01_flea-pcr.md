# FLEA-PCR for piggyBac insertion mapping

Henssen et al. used flanking-sequence exponential anchored PCR to recover the
junction between a synthetic piggyBac reporter and human genomic DNA, then
sequenced the enriched fragments on a MiSeq.
[Henssen et al., eLife 4:e10565 (2015)](https://doi.org/10.7554/eLife.10565)

## Source scope

| Original | Sections examined | Role in this entry |
| --- | --- | --- |
| [Henssen et al., eLife, published v2](https://pmc.ncbi.nlm.nih.gov/articles/PMC4625184/) | Figure 5 and Methods sections FLEA-PCR and Sequencing of transposon reporter integration sites | Defines the reporter preparation, nested enrichment and 2 × 300-base MiSeq run. |
| [eLife Supplementary file 1](https://cdn.elifesciences.org/articles/10565/elife-10565-supp1-v2.pdf) | Table 1, Bio-linear through Transposon2 | Study oligos. The other primer rows support separate assays. |
| [Henssen, Carson and Kentsis, Protocol Exchange 2015.071](https://edoc.mdc-berlin.de/id/eprint/22824/1/22824oa.pdf) | Reagents, Procedure and Figure 1 | Cited companion protocol for the same synthetic reporter. It ends with an enriched amplicon and gives the option of taking it into a sequencing preparation. The eLife paper supplies the MiSeq preparation. |
| [Pule et al., Cytotherapy 10:526–539 (2008)](https://doi.org/10.1080/14653240802192636) | Abstract, Figure 1 overview and Results strategy | Predecessor for the anchoring principle. The original study used a distinct target, selection design and plasmid-clone sequencing endpoint. |
| [KAPA Hyper Prep KR0961 v2.15](https://www.encodeproject.org/documents/1bca5eae-b9ce-4df0-b401-612924dc53a4/@@download/attachment/03_KAPA_Hyper_Prep_Kit_KR0961-TDSv2.15_final_24%20rxn_Reddy_GGR.pdf) | Product Description, protocol overview, adapter ligation and post-ligation options | Era-matched kit documentation supports end repair, dA-tailing and ligation. Study-specific kit revision and library amplification are unassigned. |
| [IDT adapter documentation](https://www.idtdna.com/pages/products/next-generation-sequencing/workflow/xgen-ngs-library-preparation/ngs-adapters-indexing-primers/adapters-indexing-primers-for-illumina) | Illumina-compatible full-length and stubby product descriptions | The study gives the supplier and 12 indexed adapters. Current product options cannot identify the 2015 order or index sequences. |
| [Illumina MiSeq Sample Sheet Quick Reference Guide, Rev. J (2013)](https://support.illumina.com/content/dam/illumina-support/documents/documentation/system_documentation/miseq/miseq-sample-sheet-quick-ref-guide-15028392-j.pdf#page=7) | pp. 7–8, Reads and Data sections | Sample-sheet i7 length sets the index cycle count for standard MiSeq acquisition. |
| [Illumina Adapter Sequences #1000000002694 v22](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsMultiplexOligo.htm) | Multiplexing Read 1, Index Read and Read 2 sequencing primers | Vendor reference sequences checked against both orientations of the study's read-backed library. |

The companion protocol and eLife experiment overlap through the second PCR.
Capture timings differ between the two descriptions, so the journal article
controls the study route. The companion's optional capillary-sequencing
endpoint and the earlier viral integration assay are outside this entry's
MiSeq library scope.

## Oligos for the study's reporter assay

| Name | Source sequence, 5′ to 3′ | Role |
| --- | --- | --- |
| Bio-linear | `[BioTEG]CATTTTGACTCACGCGGTCGT` | Initiates the strand that crosses the reporter–genome junction. |
| Anchor | `GTGGCACGGACTGATCNNNNN(N-Q)` | Degenerate 3′ priming end and fixed 5′ tag. The detailed protocol writes the degenerate portion as six random bases. |
| Exponential | `GTGGCACGGACTGCA` | Anchor-side primer used in both PCR rounds, as printed in both sources. |
| Transposon1 | `ATTGACAAGCACGCCTCACG` | Reporter-side primer in the first PCR. |
| Transposon2 | `ATGCACAGCGACGGATTCG` | Inner reporter-side primer in the second PCR. |

## Molecule and readout

1. A biotinylated reporter primer copies across the terminal repeat into the
   genomic flank. Streptavidin selection and washing retain the biotinylated
   strand.
2. A degenerate anchor pairs on the flank side. Extension makes a second strand
   whose 5′ end carries the anchor tag.
3. Two rounds of PCR enrich the junction. The second PCR moves the reporter-side
   boundary inward while reusing the anchor-side primer.
4. The resulting duplexes enter KAPA Hyper Prep with indexed IDT Illumina
   adapters. The paired MiSeq reads interrogate the junction from opposite
   ends of the same fragment. The paper describes a P7-associated sample
   index and a generic P5-side trimming sequence. The anchor's random bases
   provide a priming contact.

## Anchor tag: printed sequence and read evidence

The obvious full-length registration against the copied fixed anchor tag would
require `GTGGCACGGACTGAT` for the first 15 bases. The printed exponential
primer ends in `GCA` where that anchor interval ends in `GAT`, so the terminal
two bases disagree. Both published listings print the same Anchor and
Exponential sequences.

The archived reads resolve the sequenced end (second bounded check below).
Every amplicon starts with the 15 Exponential bases, and 96% continue with a
fixed `CACATC` before random bases begin. With the printed anchor, only one
fixed base (`C`) would follow the primer. The model therefore uses the
read-backed tag `GTGGCACGGACTGCACACATC` 🟡, on which the printed Exponential
primer pairs fully. Bases 14–15 lie under the primer in every read and are
inferred from that pairing. This conflict is declared as a `SourceDiscrepancy`
on the preview page and in `catalogue/published_discrepancies.md`.

## Bounded public-read check

[SRP061649](https://www.ebi.ac.uk/ena/browser/view/SRP061649) contains paired
Illumina MiSeq runs. The ENA record names
[SRR2131871](https://www.ebi.ac.uk/ena/browser/view/SRR2131871) as HEK293 PGBD5
with PB-EF1-NEO. The check used ENA's archived FASTQs, before the paper's
reported trimming and alignment, rather than the processed Dryad alignments.

A 512 KiB compressed prefix per mate gave 2,961 complete R1 records and 3,086
complete R2 records, all 300 bases. An exact prefix search found 462 of the
2,961 matched read pairs with the printed Exponential and Transposon2 sequences
at opposite mates. They appeared in both orientations (212 and 250 pairs,
respectively). There were no exact reads starting with the fixed published
Anchor sequence in either prefix. These are counts from a bounded sample.

Among reads beginning with one of those two amplicon ends, 30 R1 records
contained the reverse complement of the other end immediately followed by
`A`, the full canonical i7-side arm, `AAGAGATC`, and the P7 reverse complement.
Fourteen R2 records had the opposite amplicon end followed immediately by
`A` and the full P5-side arm that contains the paper's trimming sequence.
The preview uses this run's observed index window and the complementary
P5-side orientation inferred from read-through. The results constrain the
final duplex and sample index. The ordered IDT adapter catalogue entry
remains unidentified; the drawn adapter is the read-backed full-length
TruSeq-style arm pair 🟡.

A second bounded check (2026-12-20) read the first 2 MiB of each compressed
mate of the same run (12,006 R1 and 12,467 R2 records; prefixes and a
manifest under `$CHEM_DATA/reads/flea-pcr_SRR2131871/`). Of 5,391 reads
starting with the Exponential primer, 5,191 continue `CACATC`; positions 16–21
are each ≥ 99% one base, and positions 22 onward are mixed. No read contains
the printed tag `GTGGCACGGACTGATC`. Of 3,002 reads starting with Transposon2,
the next 73 bases form a consensus (each position ≥ 90%) ending in the
piggyBac terminal-repeat end `…CTATCTTTCTAGGG` followed by `TTAA`. The model
draws this interval as the read-backed reporter end 🟡. The Transposon1
position between Bio-linear and Transposon2 follows the nested design; the
reporter map is not printed 🟡.

## Sequencing read structure

The shared primer matcher places standard TruSeq Read 1, Index 1 and Read 2
at unique, full-length contacts on the read-backed final-library model in
both insert orientations. Read 1 and Read 2 enter from opposite arms and
start with the Exponential or Transposon2 sequence. The computed starts
agree with the archive pairs above. Index 1 reads the eight-base i7
`AAGAGATC` in the archived sample. The paper reports 300 cycles per mate.
The eight-base i7 interval comes from adapter read-through. The original
run's index-cycle count is unreported.

## Printed piggyBac ITR (2026-12-21)

🟢 The eLife Methods section "Plasmid constructs" prints the two piggyBac
ITRs cloned into PB-EF1-NEO. The right ITR,
`CATGCGTCAATTTTACGCAGACTATCTTTCTAGGGTTAA`, matches the last 35 bases of the
read-backed terminal-repeat interval and the `TTAA` target site. The
reads therefore agree with the published reporter end. The paper says the
plasmids were deposited in Addgene but prints no reporter map. The
Transposon1 position stays inferred from the nested design. The Addgene
record is the next source to check for that position. The source review
is in `catalogue/source_reviews/flea-pcr__10.7554+eLife.10565.json`.
