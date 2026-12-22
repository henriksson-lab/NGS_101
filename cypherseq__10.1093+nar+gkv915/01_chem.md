# CypherSeq

Gregory MT, Bertout JA, Ericson NG, et al. Targeted single molecule mutation detection with massively parallel sequencing. Nucleic Acids Research 44:e22 (2016). DOI [10.1093/nar/gkv915](https://doi.org/10.1093/nar/gkv915).

## Sources read

- 🟢 Published article, PMC4756847 (JATS): Materials and Methods (library construct, p53 dilution libraries, droplet digital PCR, rolling circle amplification and affinity purification, yeast, MiSeq, computational analysis), Results and the Figure 1, 2 and 4 legends.
- 🟢 Published supplement File012 (Tables SI1 to SI8) and File007 (Figures S1 to S4 legends). The mandatory `tools/scrape_primers.py` run found the printed oligos; each modelled oligo is checked against the Table text in the self-test.
- 🟡 UCSC hg19 chr17:7,577,800-7,579,000 (retrieved 2026-12-21). It places the printed Table SI3 primers: the reverse primer is at 7,578,333 and the forward primer's complement ends at 7,578,577, a 245-base amplicon. This is a reference placement, not a study source.
- Reference 24 (Quantisize ddPCR) is cited for the SI5 assay only; it measures an analytical aliquot and does not change the library. Reference 19 (Duplex Sequencing) is cited as the prior double-stranded barcoding method; it is attribution, not a procedure the Methods delegate.
- Nextera v1.0 arms and primers are the oligos printed in Tables SI1 and SI8 (standard vendor chemistry, 2026-12-20 rule); no manual revision is needed.

## What the page draws (2026-12-21)

**Vector.** Table SI1 (🟢): two 195-base PAGE Ultramers carry GATACA, BamHI, the P5 arm, N501, the Nextera Read 1 site, a 7-base random tag, SmaI (CCCGGG), a second 7-base tag, the Index Read site, N701 (or N702), the P7 arm, EcoRI and GATACA. Two PCR cycles with the Table SI2 primers make it double-stranded, a SmaI digest checks it (QC aliquot), and BamHI-HF and EcoRI-HF cut it. 🟡 The cut leaves a 5′ GATC overhang at the BamHI end and a 5′ AATT overhang at the EcoRI end; they pair with the EcoRI/BamHI-cut pUC19 backbone (a placeholder: the pUC19 map is not given in the paper), T4 ligase seals it, and DH10B electroporation and miniprep give the empty library, whose barcode diversity is read out (Figure S1).

**Insertion.** The vector is cut with SmaI (CCC^GGG, blunt) and dephosphorylated with Antarctic phosphatase for the blunt route. 🟢 The Methods and Figure 1 legend also describe a T/A route (see discrepancy). The page draws the blunt route because the genomic fragments are blunted with the Quick Blunting kit. Insert and vector are ligated 1:6, electroporated, scraped and miniprepped. 🟡 For CaOV3 and yeast genomic fragments the Methods say only that the fragments were "cloned into the CypherSeq vector"; the page uses the bacterial route that the same Methods give for the p53 libraries.

**p53 reconstruction (Figure 2).** SKOV-3 DNA is amplified with the Table SI3 primers, TOPO TA cloned, and a verified wild-type clone is mixed with four mutant clones (MUT1 to MUT4); AfeI and ScaI-HF release the exon 5 insert. 🟡 In the hg19 reference both sites lie inside the amplicon (AGT^ACT at amplicon base 22, AGC^GCT at base 187), so the released insert is the 165-base interval between them, which contains the RCA primer site. The SKOV-3 allele and the mutants are not drawn. The N701-p53 library is then amplified by five PCR cycles with the Table SI4 primers, gel purified and sequenced on the MiSeq.

**Rolling circle enrichment (Figure 4).** The p53 library is diluted into the CaOV3 genomic library (one p53 copy per 10,000 targets). 🟡 The Methods name the "SKOV-3 p53 exon 5 library (WT)"; whether it was the pure wild-type library or the N701-p53 mixture with mutants is not stated, and the page draws the insert in either case. The mixture is denatured with the 5′-biotin p53 primer (Table SI6) and copied with Bst 2.0 WarmStart polymerase (63 °C, 96 h). 🟡 The primer is in the sense strand of the insert, so the new strand repeats the circle from the primer, and only the primer carries biotin. Streptavidin beads (kilobaseBINDER) capture it, 1 kb shearing separates the repeats, an aliquot is measured by ddPCR, and the library PCR with the Table SI4 primers gives the MiSeq library.

**Yeast genome (Figure 3).** S288C DNA is sheared to 150 bp, blunted, cloned and finished by PCR as above. The Nextera XT run of the untreated strain is a separate reference sequencing and is not drawn.

**Reads.** 🟢 Nextera v1.0 Read 1, Index and Read 2 primers (Table SI8) are spiked into MiSeq cartridge positions 12 to 14. Read 1 begins with the first 7-base tag, then the CCC linker and the insert; Read 2 starts with the second tag. Analysis reads are 151 nt (7-nt tag + 3-nt linker + insert + up to 85 nt adapter). Cycle numbers and an index read are not reported. The N701 index is drawn as the Table SI1 member; the paper states N701 for the wild-type plus 1% mutant library and N702 for the 100% mutant library only.

**Published discrepancy.** Figure 1 legend: A-tailed fragments and T-tailed vectors are made with Taq polymerase and dATP or dTTP. Methods: Klenow fragment with dTTP (vector) and dATP (fragments). Declared as a SourceDiscrepancy on the vector ligation; the blunt route drawn is unaffected.

## Open items

- The pUC19 sequence, the SKOV-3 allele, the mutant clone sequences and the pCR4-TOPO sequence are not drawn.
- Which index each library carried, the MiSeq cycle counts and whether a PCR cleanup other than the gel purification was used are not reported. No raw reads were sampled; no run accession for the human RCA run is given in the article.
