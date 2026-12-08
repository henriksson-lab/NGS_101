# MPE-seq

Ishii, Kadonaga and Ren (2015), *MPE-seq, a new method for the genome-wide analysis of chromatin structure*. The UC copy contains the typeset article and its Supporting Information. [Defining article and SI](https://escholarship.org/content/qt1hn8k2ff/qt1hn8k2ff.pdf)

The 2019 correction replaces bathophenanthroline with bathophenanthrolinedisulfonate in the digestion quench named on p. E3464. The preview starts downstream, at DNA already recovered from MPE-treated mouse chromatin. [Published correction](https://pmc.ncbi.nlm.nih.gov/articles/PMC6800311/)

## Standard DNA library handoff

The SI allocates 100 ng of recovered DNA to End-It repair, with MinElute purification before Klenow exo− dA-tailing and a second MinElute cleanup. The preview draws a representative blunt duplex followed by opposite 3′ dA overhangs. The unknown insert bases stay paired and the dA tails are unpaired.

The recovered J1 mouse chromatin DNA enters Quick T4 ligation with
TruSeq adapters. The preview follows the source through MinElute cleanup,
200–600 bp agarose gel recovery, a separate analytical qPCR estimate,
the nine-cycle preparative PCR, and final column and gel recovery for
paired-end HiSeq sequencing. The 3′ dT adapter view shows a compatible
end inferred from the dA-tailed input. The historical adapter stock and
ligation junction, End-It and TruSeq versions, exact qPCR/PCR oligos and
acquired read geometry remain open. The lower-input MPE-ChIP library
route is separate.


## Selected readout evidence

GSM1692816 is the J1 mouse MPE-seq 20-minute replicate 2. Experiment SRX1034703 links it to paired HiSeq 2000 run SRR2034489, which reports a mean of 200 deposited bases per spot. The Methods distinguish sequencing at least 50 bases per end from the analytical alignment of the first 50 bases of each mate. The archive aggregate does not assign a per-mate cycle recipe. No reads were sampled. [Native J1 sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1692816) [NCBI run](https://www.ncbi.nlm.nih.gov/sra/SRR2034489)


## Retained junction bases

The published SI adds dA to the repaired duplex before TruSeq adapter
ligation. The representative successful ligation and PCR product now
keep both substrate-derived dA bases as part of the junctions. Their
companion bases show the conditional complementary geometry. The
historical TruSeq arm orders, exact seals and occupied PCR contacts
remain unassigned. The Epicentre End-It instructions, EPILIT153 Rev. A
(August 2012), support the 5′-phosphorylated blunt product; the study does
not identify its lot. No reads were sampled.
[Published article and SI](https://escholarship.org/content/qt1hn8k2ff/qt1hn8k2ff.pdf) ·
[Historical End-It instructions](https://studyres.com/doc/22634942/protocol-for-end-it%E2%84%A2-dna-end-repair-kit)
