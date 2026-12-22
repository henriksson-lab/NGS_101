# Silent Encoding of Chemical Post-Translational Modifications in Phage-Displayed Libraries

[Tjhung, Kitov, Ng, Kitova, Deng, Klassen and Derda, J. Am. Chem. Soc. 138, 32–35 (2016)](https://doi.org/10.1021/jacs.5b10390).

## Sources read

🟢 Read 2026-12-22 from the user-supplied published originals in `$CHEM_DATA/sources/silent-cptm-phage-encoding__10.1021+jacs.5b10390/`:

- the full published article (`user_cptm_ja5b10390.pdf`);
- the procedures Supporting Information `ja5b10390_si_004.pdf`: Construction of Silent Barcode Phage Display Libraries, Barcode Assignment, Chemical Modification, Panning, Preparation for deep-sequencing (the two PCR primers), Analysis of Deep-sequencing Data;
- the MATLAB analysis scripts `ja5b10390_si_002.zip` (`AnalyzeThis.m`, `rawseq.m`, `matchbarcode.m`, `PeptideTranslator.m`, `libinfo.xls`, and the 456,482-read FASTQ excerpt `chunk.txt`). Archives si_001 and si_003 hold plot and count data only.

The three cited methods papers (Ng et al. 2015 Methods Mol Biol and J Am Chem Soc, Matochko et al. 2012) are not needed for the drawn route: the SI prints every oligo, enzyme, primer and read-parsing rule that the drawing uses. This is a judgement call recorded in the source review.

## What is new

Libraries that display the same peptide, Ser-[X]4-Gly-Gly-Gly, are cloned with different synonymous codons for the serine and the three glycines (six barcodes B1–B6). Each library is chemically modified separately at the N-terminal serine, the libraries are pooled and panned, and the DNA of the selected phage is sequenced. The codons identify the modification; the NNK window identifies the peptide.

## Oligos (🟢 printed in the SI, 3′→5′ antisense strands with an (NNM)4 window)

Six oligos share the framing `3′-GGGCCCATGGAAAGATAAGAGTGAGA[AGA|TCA](NNM)4 CC…AGCCGGCCCGCG-5′`. They carry the KpnI site (GGTACC) at the 3′ end and the EagI site (CGGCCG) at the 5′ end of the antisense strand. A short primer 5′-CATGCCCGGGTACCTTTCTATTCTC-3′ is annealed and extended with Klenow, the duplex is cut with KpnI and EagI and ligated into M13KE cut with the same enzymes.

| Library | Ser codon | Gly3 codons |
|---|---|---|
| B1 | TCT | GGC GGT GGC |
| B2 | TCT | GGT GGA GGT |
| B3 | TCT | GGA GGT GGA |
| B4 | AGT | GGA GGA GGA |
| B5 | AGT | GGC GGC GGC |
| B6 | AGT | GGT GGT GGT |

The page draws B4. The sense strand derived from each printed oligo reproduces the Barcode Assignment table; the selftest checks this for all six.

## Route (🟢 unless marked)

1. Anneal the Klenow primer to the 3′ end of the antisense oligo and extend it through the (NNM)4 window (🟢).
2. KpnI and EagI digestion, size selection on an E-Gel SizeSelect gel, and ligation into the cut M13KE vector (🟢). KpnI leaves a 3′ GTAC overhang and EagI a 5′ GGCC overhang; both are palindromic and pair with the vector ends, which is checked by the cohesive-assembly geometry. The vector bases outside the cut sites are not printed.
3. Electroporation into TG1 and phage recovery by PEG/NaCl precipitation (🟢). The intracellular steps are a `MAGIC` step with a stated reason.
4. NaIO4 oxidation converts the N-terminal Ser to a glyoxyl; oxime ligation with a hydroxylamine modifier (sulfonamide, biotin, mannose) follows (🟢). The DNA is unchanged; only the displayed peptide changes. The libraries are pooled 1:1:1:1.
5. Panning on immobilised targets, acid elution, amplification in ER2738 and ssDNA isolation (QIAprep Spin M13) (🟢).
6. 🟡 The packaged strand is drawn as the coding strand (M13 virions carry the plus strand); the SI does not say so.
7. PCR with the printed forward primer (Illumina PE PCR primer 2.0, a four-base barcode `XXXX`, then CCTTTCTATTCTCACTCT) and reverse primer (universal P5/Read 1 arm, `XXXX`, ACAGTTTCGGCCGA) with Phusion, 25 cycles (🟢).

## Sample barcodes and read layout

🟢 `rawseq.m` lists 20 four-base words (AAGC … TACC) that are matched at both ends of the read; the per-sample assignment is stored by experiment name in `libinfo.xls` (F1–F20 × R1–R11) and the words themselves are not paired with experiments in any printed table. The page therefore shows the forward and reverse sample barcodes as whitelist identifiers. For the reverse barcodes the script matches the reverse complement of each word, except that word 10 (GTAG) is hard-coded as GTAC with the comment "this was a typo during ordering" (recorded in the discrepancy register).

🟢 The reads in `chunk.txt` are all 83 nt; of the 456,482 reads, 193,417 match the reverse-oriented pattern *R barcode, ACAG[TA]TTCG[GT]CCGA, peptide window (up to 20 codons), AGAG[TA]GAGAATAGAAAGG, F barcode*; none matches the forward-oriented pattern. This is read from the shipped excerpt, not a run description. The page shows one acquired read, Read 1, which starts in the R barcode (the P5-side arm primes with the standard Illumina Read 1 primer, 🟡 not named in the SI).

## Published conflicts (declared on the page and in the register)

- Abstract: libraries written TCA-[X]4-GGAGGAGGA and AGT-[X]4-GGTGGTGGT. SI oligos and Barcode Assignment: B4 is AGT-GGAGGAGGA and the Ser codon of B1–B3 is TCT. The model follows the SI.
- SI text: HiSeq. FASTQ excerpt headers: `@NS500322`, a NextSeq 500 instrument name. Unresolved.
- `rawseq.m`: reverse barcode 10 ordered with a typo (GTAC for GTAG). Noted in `catalogue/published_discrepancies_extra.tsv`.

## Open

The M13KE vector sequence outside the cut sites and the PCR cycle-to-cycle details are not printed. The per-sample barcode words are not assigned to experiments. No public deposit was sampled; the SI itself ships the read excerpt used above.
