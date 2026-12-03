# PIP-seq (protein interaction profile sequencing)

**Defining source:** Silverman *et al.*, "RNase-mediated protein footprint sequencing reveals
protein-binding sites throughout the human transcriptome", *Genome Biology* 15:R3 (2014),
doi:10.1186/gb-2014-15-1-r3. Read: the open PMC4053792 JATS text, specifically the Results
overview (lines 61–71) with the Figure 1A legend (line 65), and the Methods sections Cell lines,
Cross-linking experiments and PIP-seq library preparation (lines 155–171). Also read:
Additional file 1 (`S1.xlsx`, Supplemental Table 1) and, for the cited predecessor, Zheng
*et al.* 2010 Text S1 ("dsRNA-seq library preparation", lines 58–59). Last checked 2026-10-17.

## Evidence used

- 🟢 **Cross-linking.** HeLa cells at 90% confluence are treated in one of three ways:
  1% formaldehyde for 10 min at room temperature, quenched with 125 mM glycine for 5 min;
  UV-C at 254 nm, 400 mJ/cm² (Stratalinker 2400); or not cross-linked.
- 🟢 **Lysis.** Cells are lysed in RIP buffer (25 mM Tris pH 7.4, 150 mM KCl, 5 mM EDTA,
  0.5% NP40, 10 µM DTT, protease inhibitors; 850 µL per 10 million cells), ground by hand,
  and treated with RNase-free DNase (Qiagen).
- 🟢 **Footprint samples.** The lysate is digested either with RNaseONE (Promega;
  100 U/mL, 200 µg/mL BSA, 1× RNaseONE buffer, 1 h at room temperature) or with RNaseV1
  (Ambion; 2.5 U/mL in 1× RNA structure buffer, 1 h at 37 °C). Proteins are then removed
  with 1% SDS and 0.1 mg/mL proteinase K for 15 min. Cross-links are reversed at 65 °C for
  2 h (formaldehyde) or by a second treatment with 1% SDS and 1 mg/mL proteinase K for
  30 min (UV).
- 🟢 **RNase digestion controls.** The lysate is first treated with 1% SDS and 0.1 mg/mL
  proteinase K and ethanol-precipitated. The same RNase digestions follow, and otherwise
  "identical treatments". Each replicate therefore yields four libraries:
  ss/ds RNase × footprint/control.
- 🟢 RNA is isolated with the Qiagen miRNeasy kit. A strand-specific library is then prepared
  "as previously described [29,30]", that is, by Li *et al.* 2012 (*Cell Reports*,
  doi:10.1016/j.celrep.2011.10.002) and Zheng *et al.* 2010 (*PLoS Genetics*, PMC2947979).
  The one change is the addition of Illumina DSN normalization: 100 ng of the final library
  is denatured at 95 °C, re-annealed for 5 h at 68 °C, and treated with 2 µL of DSN
  (1 U/µL) to remove abundant duplexes that re-anneal quickly.
- 🟢 Libraries were sequenced on an Illumina HiSeq2000 with the standard 50-bp single-read
  protocol. The paper says nothing about indexing or multiplexing, so the model has no sample
  index. Earlier versions of this page declared one without a source.
- 🟢 Both library antecedents use Illumina Small RNA Sample Prep v1.5. Zheng 2010
  Materials and Methods and Text S1 name the kit. Li 2012 Experimental Procedures,
  “dsRNA-seq, ssRNA-seq, and smRNA-seq Library Preparation,” names the same kit
  for both nuclease branches. The 2014 study delegates strand-specific preparation
  to both and specifies adding DSN normalization. [Zheng 2010](https://doi.org/10.1371/journal.pgen.1001141) · [Li 2012](https://doi.org/10.1016/j.celrep.2011.10.002)
- 🟡 The 2014 human route now models v1.5 3′ adapter ligation, 5′ adapter ligation,
  reverse transcription, then PCR. Illumina guide 15002615 Rev. E describes the
  ordered ligations and amplification. Illumina 1000000002694, “Oligonucleotide
  Sequences for the Small RNA v1 and v1.5 Kits,” provides the actual adapters
  and primers, including the 3′ adapter's 5′ adenylation and terminal ddC.
  PCR geometry shows the duplex after the first cDNA-copying cycle. [Illumina v1.5 guide](https://www.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_legacy/SmallRNAv1.5_SamplePrep_Guide_15002615_E.pdf) · [Illumina oligo sequences](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsSmallRNA.htm)
- Zheng's additional processing of plant RNA includes fragmentation and T4 PNK
  treatment. Whether the human preparation used those extra steps remains open.
  The drawn RNA represents the subset of termini eligible for kit ligation.
  The 2014 T7/SNP oligos belong to a validation assay. The later Current Protocols
  article, doi:10.1002/cpmb.21, lists newer TruSeq RA3 and RA5, and its RA3 is
  distinct from the original cited v1.5 adapter.

## Published discrepancy

- The Results (line 71) report "approximately 31 to 60 million raw reads per library", but the
  raw-read column of Additional file 1 runs from 24,604,010 reads (UV dsRNase footprint,
  replicate 2) to 103,702,805 reads (formaldehyde dsRNase footprint, replicate 2). The page
  shows this discrepancy and does not model read depth.

## Open questions

- Li 2012 Extended Experimental Procedures remain to be checked for local modifications
  around RNA end handling and library size selection. The complete historical Illumina
  DSN instructions and PMC-gated Additional files 2–9 are additional review targets.
- Exact local size selection and enzyme variants, if any, plus library-to-run oligo assignments.
  No public sequencing reads were examined.

## Naming

This is unrelated to the particle-templated single-cell RNA-seq method also called
PIP-seq. The catalogue and URL qualify this page as “protein interaction profile.”
