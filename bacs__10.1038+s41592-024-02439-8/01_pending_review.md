# BACS

*Absolute quantitative and base-resolution sequencing reveals comprehensive landscape of pseudouridine across the human transcriptome*. [Defining published article](https://doi.org/10.1038/s41592-024-02439-8)

## Human untreated-control cDNA library handoff

The private preview follows the untreated HeLa control through the downstream DNA library handoff. The first Silane cleanup yields the cDNA acceptor fraction. The published Methods specify the single-stranded cDNA adapter as `5′-/5Phos/NNNNNNAGATCGGAAGAGCACACGTCTG/3SpC3/-3′`. The 5′ phosphate participates in the junction with the compatible cDNA 3′ hydroxyl. The terminal C3 block remains at the distal adapter end. The six variable nucleotides serve as a UMI, as documented in the read-processing Methods.

The second Silane cleanup follows ligation. Its recovered, adapter-bearing cDNA provides the input to the separately described dual-index PCR. The drawn cDNA body is symbolic. The preview carries the eluate through index PCR and cleanup into the published paired-end acquisition. Exact study index assignments, primer footprints and index reads remain open.

## 2026-12-21 restoration (wave 4)

The indexing hold is discharged under the 2026-12-20 standard-vendor-chemistry
rule. The Methods name NEBNext Multiplex Oligos for Illumina (96 Unique Dual
Index Primer Pairs, E6440) and NEBNext Ultra II Q5 Master Mix, 10–12 cycles,
then 0.8× AMPure XP. These are unmodified NEBNext dual-index primers, so the
schematic draws them as 🟡 inferred P5–i5–TruSeq Read 1 and P7–i7–TruSeq Read 2
primers (from `lib/illumina.py`) with unassigned eight-base indices. The i7
primer's 3′ TruSeq Read 2 end pairs with the printed 22-base cDNA adapter
(`AGATCGGAAGAGCACACGTCTG` is the 5′ part of the Read 2 complement); the i5
primer's Read 1 3′ end repeats the printed RT primer, so it primes on the first
copy. The final library is therefore P5–i5–Read 1–cDNA insert–UMI–Read 2–i7–P7,
and Read 2 starts in the six-base UMI (cycles 1–6, derived from the construct),
matching the released workflows. The study index pair and index-read
acquisition are not reported and remain open on the page. The standalone
`manuale6440.pdf` is recorded as not needed rather than missing.

## Source scope

Verified published Methods “BACS for Ψ detection” and bioinformatic read processing in the cached version of record. The selected scope is the ordinary untreated human control cDNA handoff. The study-era dual-index kit original and downstream indexing evidence remain to be reviewed. No information has been certified absent.

## Dual-index amplification and acquisition

The published BACS Methods state that the second Silane eluate feeds
10–12 cycles of amplification with NEBNext Ultra II Q5 Master Mix and
NEBNext 96 Unique Dual Index Primer Pairs. They report 0.8× AMPure XP
purification and paired-end 60 bp sequencing on a NextSeq 2000.
The model represents i5 and i7 as components of one supplied dual-index
pair. The vendor’s accessible v11.0 (June 2026) guide confirms that
stock format as a reference. It postdates the study, so the exact
study-era kit revision and per-sample index assignments remain open.
No reads were sampled.
[Vendor manual, pp. 1–2 and §1](https://www.neb.com/en-us/-/media/nebus/files/manuals/manuale6440_e6442_e6444_e6446_e6448.pdf?rev=7d50c085040f468fb40edc49c240cb87)

## Exact reverse-transcription primer contact

The published BACS Methods give the 20-base RT primer
`5′-ACACGACGCTCTTCCGATCT-3′` 🟢 and the complementary 19-base
RNA-target adapter `5′-/5rApp/AGATCGGAAGAGCGTCGTG/3SpC3/-3′` 🟢. The primer pairs
over its 3′ 19 bases; its 5′ A overhangs. (An earlier version of this model
carried only 19 primer bases; that was a repository transcription error, now fixed.) The private control graph now starts with the
adapter-ligated RNA, shows the paired RT primer and follows the selected
first strand through excess primer digestion, RNA hydrolysis and the
first Silane workup. The incorporated RT primer is retained at the
cDNA 5′ end during subsequent ligation of the UMI-bearing adapter to
the cDNA 3′ end. Exact dual-index primer contacts and sample assignments
remain open.
[Published BACS Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11541003/)

### Quantification and sequencing of the untreated control

The published BACS Methods place Qubit dsDNA HS quantification after the final 0.8× AMPure PCR cleanup. The preview shows the analytical fraction separately from the retained library, which enters the published NextSeq 2000 paired-end 60-base run. Read processing extracts the six-base UMI before deduplication. The accessible NEB E6440-family manual confirms one dual-index primer pair per well. The study-era kit revision, selected well and exact primer binding sites remain open.

The study-era NEB 2023–24 Catalog and Technical Reference, PDF page 173
(M0544), identifies DNA polymerase, dNTPs, magnesium and buffer in the named
NEBNext Ultra II Q5 Master Mix. The indexing graph accounts for those
contributions from one stock. The manufacturer's current dual-index plate
guide still does not determine the pair used for the selected BACS sample.

[NEB catalog and technical reference](https://www.neb.com/-/media/nebus/files/catalogs/us_neb_catalog_technicalreference_2023_24.pdf?rev=6dcf66d74d5143bf95a30392599457b3#page=173)

Published Methods specifies ATP as a separate substrate for T4 RNA
ligase 1 in the untreated control library preparation, with ligase
buffer, PEG 8000 and DMSO also added. These inputs are now shown at
the existing cDNA–adapter junction.

The official series GSE241849 identifies GSM7979764 as an untreated
HeLa total-RNA control and GSM7979772 as a separate poly(A) control.
The associated runs, SRR27276083 and SRR27276125 respectively, are
paired NextSeq 2000 records with two fixed 60-base stored mates. The
untreated total-RNA control follows the same cDNA interval from reverse
transcription through hydrolysis, UMI ligation and the selected amplified
duplex. The separate treated library supplies the pseudouridine-associated
U-to-C signal. Sample-index
assignments and exact primer contacts remain open.
No reads were sampled.

[Study GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE241849)

[NCBI run metadata](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRX22954134%2CSRX22954092)

Published Methods specifies EDTA after excess-primer digestion, heated
NaOH to hydrolyze the RNA template, HCl to neutralize the mixture, and
then Silane recovery. The private control graph now distinguishes those
chemical steps from the subsequent physical cleanup.

### Retained HeLa control library and Qubit sample

The published library preparation and processing Methods support
following the selected cDNA and six-base UMI into an inferred amplified
duplex and through AMPure recovery. A separate aliquot enters the named
Qubit dsDNA HS assay. The retained library keeps that duplex view into
the paired-end run. Study-specific indexed primer orders and contacts
remain unresolved.

## Reverse-transcription nucleotide handoff

The version of record, Methods, “BACS for Ψ detection,” explicitly mixes
the untreated human control RNA with the RT primer and dNTPs before the
later buffer, RNase inhibitor and reverse transcriptase additions. The
private schematic follows the nucleotide contribution through that same
mixture into the cDNA extension. The route covers only the human
untreated control. The indexed PCR contact and study-specific read
geometry remain unresolved.
[Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11541003/)

### Acquisition and merging in the HeLa control

The version of record, Data preprocessing, specifies Cutadapt cleanup, six-base UMI extraction, and merging of the acquired mates with fastp. Deduplication uses the extracted UMI after alignment. The untreated HeLa control still has paired 60-base acquisition. [Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11541003/)

## Author preprocessing evidence

The released ribo-depleted and poly(A) analysis scripts both run adapter
trimming before extracting the first six remaining bases of Read 2 as the
UMI. They then merge the trimmed, UMI-processed mates. This gives a
position in the processed read. The cycle interval in the raw read and
the physical sequencing primer contact remain open.
[Author ribo-depleted workflow](https://github.com/lkong888/bacs/blob/5cdfda3a3a49718bdba5d393e064472fefc926b0/rrna_minus/bacs_smallrna.smk#L42-L76) · [Author poly(A) workflow](https://github.com/lkong888/bacs/blob/2c6c2273ed29ce1446e626e91f64461efb467634/polyA_mRNA/bacs_alignment1.smk#L39-L73)

The library PCR has an explicit 10–12-cycle condition. The E6440 vendor table lists nominal eight-base i7 and i5 index members. If Index 2 was acquired under the listed NextSeq workflow, its expected i5 orientation is reverse-complement. The study-selected well, actual acquired index roles and physical primer contacts remain unassigned. [NEB E6440](https://www.neb.com/products/e6440-nebnext-multiplex-oligos-for-illumina-96-unique-dual-index-primer-pairs).
