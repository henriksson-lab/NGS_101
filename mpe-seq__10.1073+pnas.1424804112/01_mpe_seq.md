# MPE-seq

Ishii, Kadonaga and Ren (2015), *MPE-seq, a new method for the genome-wide analysis of chromatin structure*. The UC copy contains the typeset article and its Supporting Information. [Defining article and SI](https://escholarship.org/content/qt1hn8k2ff/qt1hn8k2ff.pdf)

The 2019 correction replaces bathophenanthroline with bathophenanthrolinedisulfonate in the digestion quench named on p. E3464. The preview starts downstream, at DNA already recovered from MPE-treated mouse chromatin. [Published correction](https://pmc.ncbi.nlm.nih.gov/articles/PMC6800311/)

## Standard DNA library handoff

The SI allocates 100 ng of recovered DNA to End-It repair, with MinElute purification before Klenow exo− dA-tailing and a second MinElute cleanup. The preview draws a representative blunt duplex followed by opposite 3′ dA overhangs. The unknown insert bases stay paired and the dA tails are unpaired.

The recovered J1 mouse chromatin DNA enters Quick T4 ligation with
TruSeq adapters. The preview follows the source through MinElute cleanup,
200–600 bp agarose gel recovery, a separate analytical qPCR estimate,
the nine-cycle preparative PCR, and final column and gel recovery for
paired-end HiSeq sequencing. The lower-input MPE-ChIP library route is
separate. The analytical qPCR primers and amplification reagent remain open.



## Selected readout evidence

GSM1692816 is the J1 mouse MPE-seq 20-minute replicate 2. Experiment SRX1034703 links it to paired HiSeq 2000 run SRR2034489, which reports a mean of 200 deposited bases per spot. The Methods distinguish sequencing at least 50 bases per end from the analytical alignment of the first 50 bases of each mate. The archive aggregate does not assign a per-mate cycle recipe. No reads were sampled. [Native J1 sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1692816) [NCBI run](https://www.ncbi.nlm.nih.gov/sra/SRR2034489)


## Inferred TruSeq fork and junctions

The published SI adds dA to both 3′ ends before TruSeq adapter ligation.
Illumina Adapter Sequences #1000000002694 v01, February 2016, prints the
same insert-proximal adapter intervals for the TruSeq HT and LT/v1/v2
families. The model uses those shared intervals as a historical comparison.
The terminal dT of the universal arm is opposite an insert-derived dA.
The 12-base stems pair and the distal portions fork. Both genomic dA
bases persist through successful ligation and PCR. The 2016 vendor
document supports these common intervals. The study's exact kit, well,
distal oligo sequences, amplification primer footprints and index reads
remain open. The Epicentre End-It instructions, EPILIT153 Rev. A
(August 2012), support the 5′-phosphorylated blunt product. No reads were
sampled.
[Published article and SI](https://escholarship.org/content/qt1hn8k2ff/qt1hn8k2ff.pdf) ·
[Illumina Adapter Sequences v01, pp. 17 and 19](https://eurofinsgenomics.eu/media/1610545/illumina-adapter-sequences.pdf#page=17) ·
[Historical End-It instructions](https://studyres.com/doc/22634942/protocol-for-end-it%E2%84%A2-dna-end-repair-kit)

## Publication review, 2026-12-21

Under the 2026-12-20 vendor-chemistry rule the TruSeq adapters named in the SI
are drawn as the full Illumina TruSeq DNA LT/HT universal and indexed adapter
orders (Adapter Sequences #1000000002694 v01, pp. 17 and 19), marked inferred.
The final library therefore carries the P5/Read 1 arm at one end and the
Read 2/index/P7 arm at the other. 🔴 The study's index member, the ordered oligos
of the TruSeq PCR primer mix (Illumina does not print them) and the analytical
qPCR reagents are not given; the page labels them unassigned.
