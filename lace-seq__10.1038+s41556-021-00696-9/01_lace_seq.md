# LACE-seq

Su, Fan, Cao et al. (2021), **Global profiling of RNA-binding protein target sites by LACE-seq**, Nature Cell Biology23,664–675. [Defining published article](https://doi.org/10.1038/s41556-021-00696-9).

The defining original was retrieved as publisher HTML, but its accessible body exposes the abstract, references and extended-data captions rather than the full Methods. The abstract describes RBP-mediated reverse-transcription termination and linear amplification of cDNA ends. This is a method identity, not authority to reconstruct the reaction sequence from other CLIP methods.

🟢 The actual published supplementary workbook, TableS1 (text lines1–17), describes on-bead RNA fragmentation and adapter ligation, in-vitro transcription, streptavidin-bead cDNA purification and randomers used for duplicate discrimination. It distinguishes these operations from the compared CLIP methods. These comparison-table facts do not establish the complete order, molecular substrates, oligo ends or cleanup sequence.

The mandatory primer scraper was run after acquisition and again after the published HTML arrived:96candidate hits in one workbook. TableS10 (text33563–33670) contains qPCR, reporter, cloning, SELEX and genotyping oligos. Selected category headers and source rows were read, including the separate T7SELEX_F row; it is not assigned as a LACE library primer merely because it contains a T7 promoter. The full list and other workbook sheets were not chemistry-audited. No image-table absence conclusion is drawn.

The publisher article reference at text1369 directly names Su, Wang, Cao and Xue, **Profiling the binding sites of RNA-binding protein by LACE-seq**, Protocol Exchange2021, [exact revision1](https://doi.org/10.21203/rs.3.pex-1499/v1). Standard acquisition records a Research Square Cloudflare access barrier; its original was not read. A current revision must not replace this cited version without checking identity.

The source pass therefore stops at a genuine access boundary. No reaction graph, final library sequence or borrowed CLIP recipe is supplied. This entry remains outside the chemistry-collected total pending an ordered preparative original. The table facts above are positive partial information; no sequence, reagent or operation is asserted absent from the publication.

Sources inspected: published article HTML abstract/reference/availability and extended-data overview, and supplementary workbook TableS1 plus selected TableS10 headers/rows. Reporting summary, other source-data originals, data/code and remaining workbook sheets were not reviewed. Needed next: full published Methods and/or the exact source-cited revision1 detailed protocol, then original library-oligo and read-layout inspection.

## Bounded first-strand transfer review — 2026-12-03

A mirror of the exact cited Protocol Exchange revision was recovered. Its title leaf prints DOI 10.21203/rs.3.pex-1499/v1, and its “Oligos” section gives the biotinylated T7-RT primer as `/Biotin/GATCACTAATACGACTCACTATAGGGACACTCTTTCCCTACACGACGCTCTTCCGATCT`. The primer gives the selected first-strand cDNA its 5′ biotin. [Cited revision 1](https://pdfs.semanticscholar.org/e44f/be78d4cfa6137056a19d7ae6a8865542e1a4.pdf)

Low-input steps 24–29 separate two bead operations. RNase H releases first-strand cDNA from the RNA on the original Protein A/G bead preparation. The transferred liquid then supplies cDNA to fresh streptavidin beads. The second capture’s supernatant is discarded, and the washed retained beads supply the material for tailing and pre-PCR. The private preview draws the exact primer-derived sequence and keeps the insert symbolic. The original article’s full Methods and its complete downstream library geometry remain open.

## Low-input cDNA tailing and pre-PCR

The cited Protocol Exchange v1 Oligos section and low-input steps 30–35
carry the washed, bead-bound first strand into terminal-transferase
poly(dA) tailing, then pre-PCR with the anchored P7/poly(dT)20/VN
second-strand primer, Primer A and KAPA HiFi HotStart ReadyMix. The
private preview now shows the variable tail and checks the conditional
Primer A contact after the complementary strand has copied the T7-RT
prefix. The poly(dA) length and selected VN landing remain open. The
protocol continues through IVT and final library preparation, which
remain outside this preview. No reads were sampled.
[Cited low-input procedure, revision 1](https://doi.org/10.21203/rs.3.pex-1499/v1)

## Low-input handoff into transcription

Protocol Exchange v1 steps 34–45 transfer the liquid above the old streptavidin beads, clean the pre-PCR product with AMPure XP, and feed the water eluate to T7 transcription. DNase I treats the mixture after transcription. A separate RNA bead cleanup recovers the transcripts before a 1 µL Qubit allocation. The retained RNA supplies the next reverse transcription. The inferred RNA panel shows the copied handle of a selected promoter-complete product. Its exact initiation site and insert remain unresolved. The defining paper's full Methods and exact molecular endpoints remain open. [Cited low-input procedure, revision 1](https://doi.org/10.21203/rs.3.pex-1499/v1).

## Low-input cDNA library and acquisition

Protocol Exchange v1 steps 46–55 use P7 for reverse transcription and fresh P7 with the five-base P5 index primer for PCR. The graph follows the recovered 130–300 bp gel slice through DNA extraction, records a separate Qubit dsDNA HS sample, and sends the retained stock to single-end sequencing. The defining Methods report single-end HiSeq 2500 sequencing at Novogene. The linked Protocol Exchange procedure also permits NextSeq 500. The defining Methods specify Exonuclease I after on-bead RT and before RNase H release, followed by the two disclosed final library primer classes. The conditional P7 copy pairs to the P5-primed daughter in a following cycle. The occupied native sites, selected index and read cycles remain open. [Published article Methods](https://doi.org/10.1038/s41556-021-00696-9) · [Cited low-input procedure, revision 1](https://doi.org/10.21203/rs.3.pex-1499/v1).

The cited Protocol Exchange v1 assigns Qubit RNA HS to the IVT product aliquot and Qubit dsDNA HS to the final library aliquot (steps 45 and 54). The graph models those separate measurements and retains the production material at both stages.

## Selected single-oocyte deposit

The exact GSM4094532 Ddx4 single-oocyte replicate 1 deposit is
SRX6895031 / SRR10173387. Its SRA read statistics show one populated
read per spot with a fixed 58-base length. The submitted FASTQ filename
contains AACCC. The study's five-base P5 index window makes this a
candidate sample index. The filename leaves the actual ordered primer,
index orientation, acquisition cycles and sequencing primer contact open.
No reads were sampled.
[GEO sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4094532) ·
[Official SRA archive XML](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRX6895031&rettype=full&retmode=xml)

## Final P7 priming in the low-input route

The cited Protocol Exchange v1 steps 46–48 add P7 to the recovered
IVT RNA and heat and cool that mixture before the SuperScript II
reaction. The private graph shows a source-compatible P7 pairing
to the distal copied interval. The same primer stays with the RNA
during reverse transcription, and the added dNTPs appear as the
nucleotide supply. The default route follows the first-strand stop,
T7-dependent RNA copy, P7-primed DNA and size-selected indexed
library. Exact IVT endpoints and native sample primer usage remain
open.
[Protocol Exchange v1](https://doi.org/10.21203/rs.3.pex-1499/v1)

## Index window, Read 1 primer and representative copy (2026-12-20 review)

🟢 Protocol Exchange v1 (reagent 6) prints the P5 index primer as `AATGATACGGCGACCACCGAGATCTACACNNNNNACACTCTTTCCCTACACGACGCTCTTCCGATCT`, with NNNNN as the index. Step 55 sequences single-end on HiSeq 2500 or NextSeq 500. The published Methods report single-end HiSeq 2500 at Novogene. 🟡 The primer carries the complete TruSeq Read 1 site, so the schematic draws the standard Read 1 primer as inferred vendor chemistry (user decision of 2026-12-20). The schematic keeps the index as a five-base placeholder. No reviewed source assigns index members to samples or says how the index was read. The SRR10173387 filename (AACCC) remains a candidate only. The acquired cycle count is not reported; SRX6895031 stores 58 bases per read.

🟡 The workflow follows one representative full-length copy through P7 reverse transcription and P5/P7 PCR. Which molecules in a preparation carry complete primer contacts cannot be read from the sources and is stated as open on the page.

## Published version of record read (2026-12-22, drawing round)

The published article PDF (Nature Cell Biology 23, 664–675, 2021; 31 pages) was retrieved by institutional download from [the publisher](https://www.nature.com/articles/s41556-021-00696-9.pdf) and is now in the source bundle with its text twin. This supersedes the earlier access boundaries above, which stay as history. The Methods sections read were: LACE-seq method (immunoprecipitation and fragmentation), RNA dephosphorylation and 3′ linker ligation, Reverse transcription on beads, First-strand cDNA capture by streptavidin beads, Poly(A) tailing and pre-PCR, IVT and RNA purification, RT, PCR barcoding and deep sequencing, and LACE-seq data mapping (text lines 2804–2930).

🟢 Every oligo the model draws is printed in these Methods and matches the model: the 3′ linker `/5rApp/NNNNAGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT/3ddC/`, the T7-RT primer `/Biotin/GATCACTAATACGACTCACTATAGGGACACTCTTTCCCTACACGACGCTCTTCCGATCT`, the second-strand primer `CAAGCAGAAGACGGCATACGAGAT` + T20 + `VN`, Primer A `GATCACTAATACGACTCACTATAGG`, P7 `CAAGCAGAAGACGGCATACGAGAT` and the P5 index primer `AATGATACGGCGACCACCGAGATCTACACNNNNNACACTCTTTCCCTACACGACGCTCTTCCGATCT`. The reaction order agrees with Protocol Exchange v1: Exonuclease I after on-bead RT, RNase H release, streptavidin capture, TdT dA tailing, KAPA pre-PCR, AMPure XP, T7 IVT, TURBO DNase, RNA Clean beads, P7-primed SuperScript II RT, Pfx PCR with P7 and the P5 index primer, a 130–300 bp gel slice and single-end HiSeq 2500 at Novogene. The Cutadapt adapter `ATCTCGTATGCCGTCTTCTGCTT` is the reverse complement of the 3′ part of P7, consistent with the drawn read running from the Read 1 site through the insert and poly(A) into P7. The Methods give no per-sample index assignment or cycle count, so these stay open as stated above. The AMPure XP and RNA Clean cleanups follow the manufacturers' standard instructions and do not change the drawn molecules.
