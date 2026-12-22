# MALBAC — quasi-linear whole-genome amplification of a single cell

Zong C, Lu S, Chapman AR, Xie XS. *Genome-Wide Detection of Single
Nucleotide and Copy Number Variations of a Single Human Cell.* Science
338, 1622–1626 (2012). [Defining article](https://doi.org/10.1126/science.1229164)

The diagram represents SW480 single cell 1 and its Illumina library.
The separate SOLiD libraries and the cells with reported primer removal
follow distinct finishing routes. Supplementary Table S1 specifically
identifies restriction-based primer removal for cells 3–5.
[Original Supplementary Online Material, Table S1](https://web.archive.org/web/20241207225053id_/https://pmc.ncbi.nlm.nih.gov/articles/instance/3600412/bin/NIHMS445444-supplement-supplementary_data.docx)

## Common primer and looping

The original Supplementary Online Material prints the common 27-base
handle `GTGAGTGATGGTTGAGGTAGTGTGGAG`. Figure 1 and the main text
specify eight variable nucleotides on the random primer and reuse of
the common sequence as the PCR primer. The displayed N8 represents the
pool. Its occupied positions and the genomic insert vary by molecule.

The end-pairing model derives the opposing handle from its reverse
complement. The older inventor patent and the later Daphnia
implementation independently give the same common handle. The
inventor patent’s worked random-foot families differ from the 2012
paper’s reported eight variable positions.
[Original Supplementary Online Material](https://web.archive.org/web/20241207225053id_/https://pmc.ncbi.nlm.nih.gov/articles/instance/3600412/bin/NIHMS445444-supplement-supplementary_data.docx) ·
[Figure 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC3600412/#F1) ·
[Inventor patent, Example II](https://patents.google.com/patent/US20140200146A1/en) ·
[Daphnia implementation](https://pmc.ncbi.nlm.nih.gov/articles/PMC4566271/)

## From a first genomic copy to amplified DNA

1. Genomic DNA from a single lysed cell is melted. Random primers
   anneal and extend to produce semiamplicons carrying the common handle.
2. Melting releases the semiamplicons from the genomic parent. The reaction
   cools on ice before a fresh addition of the same polymerase mix.
   Priming on these strands yields full amplicons with complementary
   terminal handles. The representative extension that reaches the parent
   handle also copies the preceding eight-base interval from that parent's
   primer. Genomic DNA can continue to supply semiamplicons.
3. The full copy melts away from its semiamplicon parent. At 58 °C
   its opposing handles anneal on the same molecule. This looping limits
   reuse during preamplification. The two primer-derived eight-base
   intervals stay within the loop.
   [Author manuscript Figure 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC3600412/#F1)
4. Denaturation reopens the full amplicons so the common primer can
   amplify them. The supplement reports 18 PCR cycles and an amplified
   product distribution of approximately 500–1500 bp. The displayed
   product represents the duplex created by copying a selected strand.

The supplement gives Bst large fragment alone and Bst supplemented
with Pyrophage 3173 exo− as preamplification formulations. The selected
single-cell archive does not distinguish which was used. The article
summarizes the temperature operations in Figure 1. Its supplement
describes stepped extension and the subsequent 18-cycle PCR.
[Original Supplementary Online Material, amplification sections](https://web.archive.org/web/20241207225053id_/https://pmc.ncbi.nlm.nih.gov/articles/instance/3600412/bin/NIHMS445444-supplement-supplementary_data.docx)

## Illumina library handoff and readout

The supplement sends approximately 3 µg of amplified double-stranded
DNA to a vendor for standard Illumina library preparation and HiSeq
2000 sequencing. The schematic follows the amplified DNA from that
submission through the vendor-prepared library presented for HiSeq 2000.
Lu's contemporaneous dissertation describes the same amplified pool and
approximately 3 µg handoff for HiSeq 2000 in the SW480 study. It leaves the
vendor and finishing procedure unspecified. [Lu 2012, §6.2, pp. 104–106](https://dash.harvard.edu/bitstreams/3dca82f6-210e-458a-88a1-d8f5d2d2395b/download)

The finishing vendor and its library-preparation steps are not published;
the adapter arms are inferred from read-through (see Bounded read sample).
The common MALBAC handle is established on the amplified material sent to
the vendor, and the read sample shows it at some sequenced fragment ends.
Table S1 reports physical primer removal with a restriction enzyme
before library construction for SW480 cells 3–5. The displayed route
follows cell 1.
[Original Supplementary Online Material, Further Amplification and Table S1](https://web.archive.org/web/20241207225053id_/https://pmc.ncbi.nlm.nih.gov/articles/instance/3600412/bin/NIHMS445444-supplement-supplementary_data.docx)

The supplement reports 18 cycles for production PCR and approximately
500–1500 bp for its amplified DNA. The 16-locus qPCR panel in Table S3
checks amplification uniformity. This is a separate analytical assay on
amplified DNA and does not specify the vendor's selected library-size range
or identify an individual cell's release criteria.

The inventor application describes a separate blocked-primer workflow
with DNA fragmentation, end repair and sequencing adapter ligation.
Its Table 6 lists its single cell 1 on SOLiD. The published SW480
single cell 1 selected here was sequenced on HiSeq 2000. The similar
sample names do not identify the study’s Illumina library arms.
[MALBAC inventor application, paragraph 0204 and Table 6](https://patentimages.storage.googleapis.com/51/0c/a8/e3f50f8b57e1bb/US20140200146A1.pdf#page=32)

Single cell 1 is linked to SRS373654, SRX202787 and SRR611492 in
study SRA060929. NCBI reports 545,657,134 fixed-length paired spots with
90 deposited bases per mate. Its nominal spot descriptor is 200 bases
with application read start coordinates 1 and 101. The read-length
statistics and nominal descriptor document different archive fields.
Exact instrument cycles, pre-deposition processing and any index
acquisition remain open. The corresponding ENA record independently
identifies the same SW480 single cell 1 HiSeq 2000 paired-end run.
NCBI's original run alias is `MZH11209_HUMcdvR`. The XML lists both mate
files for the group `I315_FCB020CACXX_L1` and only a mate 2 file for
`I283_FCC00MVACXX_L1`. These are identities of the recorded original files.
The NCBI statistics still describe a paired deposit, and the original-file
list does not establish a specimen-specific vendor or index. Harvard is the
submission center in the archive. The paper acknowledges sequencing
assistance from Peking University's BIOPIC, but the supplement leaves the
finishing vendor unnamed.
A bounded read sample is described below.
[NCBI experiment and run statistics](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=270030&rettype=full&retmode=xml) ·
[ENA original run record](https://www.ebi.ac.uk/ena/browser/api/xml/SRR611492) ·
[Article acknowledgements](https://pmc.ncbi.nlm.nih.gov/articles/PMC3600412/)

## Later analysis of the deposited reads

Hou et al. downloaded five SW480 MALBAC datasets from SRA060929 and
removed the first 35 bases from each mate with Trimmomatic during their
2015 reanalysis. Their Table 1 lists SW480-1 through SW480-5 and reports
alignment summaries. The sequence content of the removed interval and
any trimming before SRR611492 was deposited remain open.
[Hou et al., Table 1 and Read processing and mapping](https://link.springer.com/content/pdf/10.1186/s13742-015-0068-3.pdf)

The PMC attachment had previously returned an HTML challenge. The
December 2024 archive capture preserves the exact original author DOCX.
The file’s SHA-1 digest matches the archive index.

## Shared Illumina library interval (2026-12-20)

🟢 The original SOM states that about 3 µg of amplified DNA was given to a
vendor for standard Illumina library preparation and HiSeq 2000 sequencing;
it names neither the vendor nor the kit. The two standard Illumina DNA designs of that period
(Illumina document 1000000002694 v22) were the obsolete Paired End (PE) DNA
oligos and TruSeq DNA. Both join a dT-overhang adapter to dA-tailed DNA,
and both finish with the same P5/Read 1 arm, because PE PCR Primer 1.0 and
the TruSeq universal adapter are the same 58-base order
(`AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT`). On the
other side both carry `AGATCGGAAGAGC` after the insert and end with the P7
complement. They differ in between: PE uses
`...GGTTCAGCAGGAATGCCGAGACCG`, while TruSeq uses
`...ACACGTCTGAACTCCAGTCAC` followed by an i7 index.

## Bounded read sample (2026-12-20)

No cited library-method paper exists to review first: the SOM names only a
vendor's standard Illumina preparation. The first 200,000 spots of each
SRR611492 mate were streamed from ENA with
`malbac__10.1126+science.1229164/tools/sample_ena_reads.py` (stored under
`$CHEM_DATA/reads/`, untrimmed ENA FASTQ). Counts of reads containing:

- mate 1: TruSeq Read 2 arm `AGATCGGAAGAGCACACGTCT` 107; obsolete PE arm
  `AGATCGGAAGAGCGGTTCAG` 0. All 18 reads long enough to reach the index read
  `...CAGTCAC ATCACG ATCTCG...`, i.e. the TruSeq single-index adapter with
  index `ATCACG` (TruSeq Adapter Index 1).
- mate 2: TruSeq universal adapter complement `AGATCGGAAGAGCGTCGTGT` 115,
  continuing `...TAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATT`.
- The MALBAC handle `GTGAGTGATGGTTGAGGTAG` starts about 10% of mate 2 reads
  (19,445 at position 1) and about 1% of mate 1 reads (1,693), so some
  sequenced fragments end in retained handle.

🟡 The library is therefore drawn as a TruSeq single-index library (universal
adapter on the Read 1 side, Read 2 arm plus index ATCACG plus P7 on the other),
inferred from read-through; the observed motifs are read sequence, and the
physical adapter assignment is the inference. Read 1, Index 1 and Read 2
sites are computed on it; the archive reports no index read, so Index 1
acquisition stays unassigned.

🔴 Not published: the vendor and kit name, the vendor's fragmentation and
PCR, and the original cycle counts (Hou et al. trimmed 35 bases from each
deposited mate).
