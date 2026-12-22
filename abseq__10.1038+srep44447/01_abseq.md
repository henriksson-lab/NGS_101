# Abseq — droplet linkage of antibody and cell identities

Shahi et al. (2017), *Abseq: Ultrahigh-throughput single cell protein profiling with droplet microfluidic barcoding*, [10.1038/srep44447](https://doi.org/10.1038/srep44447).

## Bounded originals inspected

The defining published article was read in the external source store as
`srep44447_PMC5349531.xml.txt`: Results, Optimization of Abseq molecular biology;
Microfluidic workflow for Abseq; Bioinformatic workflow; Methods, Antibody
conjugation and purification, Cell staining and in-droplet cell lysis,
Droplet SOE-PCR and Library preparation/NGS, and Bioinformatics. Figure 1 was
also inspected in the rendered original PDF, page 2. The source-bundle scraper
was run and sequence hits were checked against the Methods. The notes below
record follow-up checks of the cited droplet papers and quantitation kit.

## Molecular workflow

🟢 Original Abseq labels antibodies with DNA through a 5′ thiol and SM(PEG)6
maleimide/NHS chemistry, then purifies conjugates. Washed stained cells are
encapsulated, lysed with proteinase K, and heated to inactivate the protease.
A separate dilute-barcode emulsion is PCR-amplified to give clonal barcode drops.
One lysate drop, one barcode drop and PCR reagents are merged, mixed and divided
into four portions before SOE-PCR. The overlap extension physically joins a
cell barcode to antibody identity/UMI material. After breaking the emulsion,
column recovery and Exonuclease I digestion of unlinked ssDNA, bulk PCR supplies
sequencing input. The article specifies MiSeq v2 single-read 50-cycle sequencing.
This is not a poly(A)-captured antibody RT branch or a current BD AbSeq kit recipe.

## Source sequences and current representation

🟢 Methods prints P5 `AATGATACGGCGACCACCGA` (the source's shortened P5 primer),
P7 `CAAGCAGAAGACGGCATACGAGAT`, FAM probe 3Taq1
`AGATCGGAAGAGCGTCGTGTAGG`, and a bioinformatics-filter homology sequence
`GCAGTGGTATCAACGCAGAG`. The model imports the canonical Illumina components,
retaining the source's P5 truncation. The 3Taq1 probe belongs to the SOE
analysis. The read-filter motif supplies a separate observation of the
constant region sequenced in the native library.

The authors' later methods chapter prints the complete endogenous CD3
reporter and clonal-barcode template. The chapter reproduces the 2017 native
Jurkat/Raji results in its Figure 4 and explicitly cites the 2017 paper for
that demonstration. The original paper's 59-base and 100-base contributors
and 139-base product agree with the chapter's orders and 20-base terminal
overlap. The diagram applies those molecular sequences as a scoped inference
for the 2017 library. [Kim et al. (2022), §§2.2, 2.4–2.5 and 3.3–3.5](https://pmc.ncbi.nlm.nih.gov/articles/PMC9122841/)

| Order | 5′→3′ sequence |
| --- | --- |
| CD3 reporter | 5′ thiol–CAAGCAGAAGACGGCATACGAGATNNNNNNNNGTTATAACTCTGCGTTGATACCACTGC |
| CD19 reporter | 5′ thiol–CAAGCAGAAGACGGCATACGAGATNNNNNNNNCAATTAACTCTGCGTTGATACCACTGC |
| Barcode template | GCGACCACCGAGATCTACACTATAGCCTACACTCTTTCCCTACACGACGCTCTTCCGATCTNNNNNNNNNNGCAGTGGTATCAACGCAGAG |
| Clonal barcode forward primer | AATGATACGGCGACCACCGAGATCTACAC |
| Clonal barcode reverse primer | CTCTGCGTTGATACCACTGC |
| SOE and bulk P5-short | AATGATACGGCGACCACCGA |
| SOE and bulk P7 | CAAGCAGAAGACGGCATACGAGAT |

The P5 primer has a nine-base 5′ extension over the 91-base barcode
template. The clonal PCR therefore gives a 100-base contributor. Its 3′
end pairs with the last 20 bases of the 59-base CD3 reporter. The merged
product retains one copy of this interval between the cell barcode and
TTATAAC, the CD3 sequence in the Read 1 direction. In the later chapter,
§3.4 step 13 reuses the P5-short and P7 SOE primers for the bulk PCR. The
first 20 bases of the 29-base P5 site pair with P5-short. Copying continues
through the remaining nine bases, preserving the full physical P5 end.
The reverse primer supplies the known P7 end. [Archived NIH author manuscript, NIHMS1801644](https://pmc-oa-opendata.s3.amazonaws.com/PMC9122841.1/PMC9122841.1.xml)

🟢 The chapter (§2.2) prints the CD19 reporter as well; it differs from CD3
only in the seven-base identity window. Both complete orders are shown in the
closed reference panel (2026-12-20, replacing separate identity fragments).
🟡 Computed: the printed 3Taq1 probe is the reverse complement of 23 bases
of the TruSeq Read 1 interval in the clonal-barcode strand, not of the 20-base
`GCAGTGG…` homology that the Methods say it targets. The probe belongs to the
analytical SOE qPCR and is outside the library route; the Methods do not
print the position of its FAM label. Recorded in
`catalogue/published_discrepancies_extra.tsv`.
🟢 Barcode PCR uses the chapter's droplet PCR master mix (Platinum Multiplex
PCR Master Mix with 2% Tween 20 and 2% PEG 6000; §2.4, §3.3). The chapter's
bulk PCR reuses the SOE primers and cycling but does not name its mix
(§3.4). The 2017 paper does not print the Jurkat:Raji mixing ratio.

## Published disagreement

The Results describes random **10-mers** for barcode generation and **10-bp**
cell barcodes. Methods Bioinformatics prints `NNNN NNNN`, eight characters.
The ten-base example in the diagram follows the Results and the labels
in Figure 5f. The eight-character Methods notation remains unresolved.

## Model limits and next sources

The graph starts with cells and purified antibody–DNA conjugates. It
carries both contributor classes into each of the four physical portions,
shows their terminal overlap and keeps the linked duplex through recovery,
Exonuclease I and bulk PCR. The published paper assigns the native molecular
route. The later chapter supports the depicted molecular contacts and end
sequences for this example. The exact loaded sequencing-primer stock is open.

The cited [Lan et al. droplet barcoding original](https://doi.org/10.1038/ncomms11784)
uses a 15-base randomer and its own primers FL128 and FL129. Its contribution
is the separate clonal droplet-generation approach. The Abseq oligo orders
come from the matched Abseq methods chapter.

The article cites Eastburn et al. for droplet protease handling.
The 2013 version of record, Methods, “Operation of Microfluidic Devices,”
p. 8017, and Fig. 1 document proteolysis followed by heat inactivation.
Shahi specifies its own incubation conditions. The predecessor's subsequent
dilution, picoinjection and RT-PCR address an RNA assay outside the Abseq
reporter route. [Eastburn 2013 original PDF, author-lab copy](https://www.dropbox.com/s/x574rlsfy0uq7iz/eastburn_analytical%20chemistry%202013.pdf?dl=1)

The paper and bounded search did not identify a matching public raw-read
accession for the Jurkat/Raji experiment. No reads were sampled.

## Lineage

The article cites earlier droplet barcoding for DNA molecules and
transcriptomes (references 26, 29–30) and earlier protease handling
(references 33–34). The checked Eastburn and Lan procedures establish
component-level context for the two droplet inputs.

## Native single-read library

The 2017 MiSeq v2 run reports a 50-cycle single read. The 2022 chapter
in §3.5 gives a 45-cycle example. The 2017 assay therefore keeps 50 cycles.
The ordered DNA contains a full standard TruSeq Read 1 binding motif.
At that inferred contact, cycles 1–10 cover the cell barcode, 11–30 the
homology interval, 31–37 the CD3 identity and 38–45 the UMI. The remaining
five cycles extend into the opposite P7 arm. The fixed TATAGCCT spacer
lies upstream of the contact. No separate index read is reported. The
source does not supply the actual loaded primer identity.

The four aqueous daughter products meet after emulsion break and pass
through column recovery before Exonuclease I removes unlinked ssDNA.
Quantification and sizing use separate aliquots. The amplified CD3
library retains both physical flow-cell ends in the 15 pM loading stock.
The NEBNext Library Quant Kit supports the P5/P7 arm classes. The named
oligo orders and contacts come from the authors' matched protocol.
[2017 paper, Figure 4 and Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC5349531/)
[NEB E7630 guide v8.0, Introduction](https://www.neb.com/-/media/nebus/files/manuals/manuale7630_e7642.pdf?rev=4fad034fc7504f0294e783e312e88286)
