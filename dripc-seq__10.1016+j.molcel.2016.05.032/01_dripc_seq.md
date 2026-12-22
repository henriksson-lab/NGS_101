# DRIPc-seq — strand-specific sequencing of R-loop RNA

## Defining source and inspected scope

- 🟢 Sanz et al., *Molecular Cell* (2016), DOI `10.1016/j.molcel.2016.05.032`, author manuscript PMC4955522. The current migration re-read Experimental Procedures, “DRIP-seq and DRIPc-seq” (JATS 137).
- 🟢 Sanz and Chédin, *Nature Protocols* (2019), DOI `10.1038/s41596-019-0159-1`, PMC6615061. Reagent/primer passage 610–623 and second-strand setup 1098–1124 were inspected as a **later procedure/comparator**, not as assignments for the 2016 experiment.
- 🟢 The DOI-matched [published Supplemental Information](https://ars.els-cdn.com/content/image/1-s2.0-S1097276516301964-mmc1.pdf) was recovered directly. Figure S1A shows a forked adapter at both ends of cDNA before UDG. The Supplemental Experimental Procedures specify Protein A/G agarose capture, washes, elution and FastqMcf trimming. Their explicit TruSeq kit statement describes the separate ordinary RNA-seq comparison.
- 🟢 Published [Supplementary Table 1](https://ars.els-cdn.com/content/image/1-s2.0-S1097276516301964-mmc2.xlsx) lists ENCODE links for the human and mouse chromatin datasets. The qPCR orders in the PDF serve locus validation.

- 🟢 [Ginno et al. 2012](https://pmc.ncbi.nlm.nih.gov/articles/PMC3319272/),
  “Genome-wide R-loop profiling using DRIP-seq and DRIVE-seq,” supplies
  the cited restriction-fragmentation and hybrid capture basis for DRIP.
  It fragments nucleic acid with HindIII, EcoRI, BsrGI, XbaI and SspI and
  uses S9.6 capture without denaturation. The 2016 article uses this
  method essentially as described and separately specifies the subsequent
  cDNA route. The published supplement specifies the capture support and a wash before elution.
- 🟢 [Bio-Rad iScript Supermix bulletin 10020178](https://www.bio-rad.com/webroot/web/pdf/lsr/literature/10020178.pdf),
  “Primer design flexibility,” corroborates the oligo(dT) plus random
  primer mix named in the 2016 manuscript. It does not specify the dT
  stock length. The 2016 paper reports random hexamers.

## Current 2016 molecular path

1. 🟢 The defining method says DRIP followed Ginno et al. 2012. The model follows extraction, fragmentation, S9.6 capture and elution in that order. The published supplement identifies Protein A/G agarose, washes, then elution. S9.6 capture retains the RNA:DNA hybrid and displaced DNA until DNA digestion.
2. 🟢 The eluted material receives **4 U DNase I, 35 min at 37 °C**. The RNA is then ethanol-precipitated. DNA hydrolysis products remain an unresolved molecular fraction; degradation is not physical discard, and their recovery during precipitation is unassigned.
3. 🟢 iScript reverse transcription supermix (Bio-Rad), containing poly(T) and random hexamers, makes first cDNA. The one-pot setup shows a representative six-base dT window from the documented primer class, plus the degenerate hexamer class. The window does not give the total dT stock length or assert a landing on captured RNA. RNA and cDNA remain distinct molecular populations in the model.
4. 🟢 Second-strand synthesis substitutes dUTP for dTTP. The marked strand is opposite the first cDNA, not an extra contiguous segment of that strand. Specific 2016 enzyme preparations and subsequent RNA fate are unassigned.
5. 🟢 Enrichment at R-loop-positive versus negative loci is checked by qPCR on newly synthesized cDNA. The graph separates an unassigned-volume QC aliquot from material retained for library preparation.
6. 🟢 cDNA is sonicated to approximately 200 bp before library construction. Figure S1A places forked adapters on the cDNA before UDG. The study reports size selection during library construction. Its exact position and fragment window remain open.
7. 🟢 UDG treatment precedes PCR and provides strand specificity. 🟡 Glycosylase base excision does not by itself prove immediate strand cleavage or physical removal. The affected second strand and excised uracil remain unresolved; the intact first-cDNA precursor carries the inferred Y-derived ends.
8. 🟢 PCR, BioAnalyzer QC and HiSeq 2000 sequencing complete the reported route. The model shows the source-supported candidate end contacts and final library described below. The 2016 Methods name no adapter, primer, ligase or PCR polymerase stock. 🟡 The drawn adapter is the TruSeq single-index form whose indexed arm is observed in the reads, and the PCR primers are Illumina PCR Primer 1.0 (`AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGA`) and 2.0 (`CAAGCAGAAGACGGCATACGAGAT`), as printed in the authors' 2019 protocol (PMC6615061, Materials), which also names TruSeq single indexes, NEB Quick Ligation and Phusion Flash. Those 2019 enzyme choices are not transferred to the 2016 graph. The archive does not record the loaded sequencing primer or instrument cycle mask.

The article states that hybrids must exceed 50 bp to be detected because of size selection. This is a detection limitation, not an assigned library-fragment cutoff or acquired read length.

## Separate 2019 procedure

The later protocol uses **6 U DNase I for 45 min**, names RNase H/E. coli ligase/DNA polymerase I second-strand synthesis and supplies end-repair, dA-tailing, TruSeq Single index, UNG, PCR and selection details. Those are a separate detailed implementation, not a published-source conflict that makes the known 2016 dose uncertain. The 2016 native graph uses its own 4-U/35-min value.

The page lists these exact 2019 primers as comparison inventory only:

- PCR primer 1.0 P5: `5′-AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGA-3′`.
- PCR primer 2.0 P7: `5′-CAAGCAGAAGACGGCATACGAGAT-3′`.

The compatible PCR contacts in the inferred 2016 library use these published sequences as reference geometries. The 2019 procedure and its SE100 example are separate from the observed 2016 run layout. Historical 2026-10-17 bounded readings remain in the source-review JSON; their combined-version graph has been superseded by this source-owned 2016 path.

## Remaining questions

The publisher copies of both 2016 supplements are available. The PubMed
Central manuscript attachment route is gated. Exact study-ordered
oligos, end-preparation conditions, size-selection timing, the fate of
UDG-affected material and the sequencing cycle mask remain open.

The BioAnalyzer aliquot produces a separate measured library profile.
Production sequencing uses the retained library stock. [Sanz et al.,
DRIPc-seq Experimental Procedures](https://pmc.ncbi.nlm.nih.gov/articles/PMC4955522/)


The published experimental procedures (PMC4955522 JATS line 137)
verify positive and negative loci by qPCR on newly synthesized cDNA
before the bulk is sonicated. The analytical aliquot now feeds a separate
qPCR measurement. The measured result does not consume or define the
retained bulk DNA or its unresolved library ends.

### Indexed termini from the original Ntera2 reads

[GSE70189](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE70189)
identifies the Ntera2 DRIPc samples GSM1720613 and GSM1720614. ENA
links them to SRR2075679 and SRR2075680, respectively. Their archives
carry one 50-base application read per spot. The [published treatment
of the original reads](https://ars.els-cdn.com/content/image/1-s2.0-S1097276516301964-mmc1.pdf)
uses FastqMcf before BWA mapping. The archived reads still include
adapter sequence. The archive's forward-orientation field is a
layout descriptor.

The first 4,096 spots from each run were sampled with NCBI SRA Toolkit
`fastq-dump --stdout --split-spot -N 1 -X 4096`. The two official
ENA byte-range requests returned HTTP 403. The NCBI route succeeded
for both runs. The exact motif count distinguishes the following
adapter-rich reads and short read-through intervals from genomic
insert sequence.

| Observed ordered interval | SRR2075679 | SRR2075680 |
| --- | ---: | ---: |
| `GATCGGAAGAGCACACGTCTGAACTCCAGTCAC` at base 1 | 162 | 375 |
| That arm, replicate index and `ATCTCGTATGC` at base 1 | 155 with `ATCACG` | 359 with `GATCAG` |
| Exact `AGATCGGAAGAGCACACGTCT` at an internal position | 5 | 2 |

One 50-base read from replicate 1 carries six leading bases before
`AGATCGGAAGAGCACACGTCTGAACTCCAGTCACATCACGATCT`.
The repeated index identities and P7-complement prefix support
the inferred TruSeq single-index library. The open diagram
uses the replicate 1 index. The 50-base reads do not extend
through the entire P7 complement or into the library’s left
P5 arm. The complete boundaries use the matching TruSeq
family and the fork topology in the published 2016 Figure S1A.

The candidate Y adapter gives the intact first cDNA both arms before
UDG. The inferred P7 primer (PCR Primer 2.0) can copy it after treatment, and the
P5 primer (PCR Primer 1.0) can amplify the complementary daughter.
The standard Read 1 footprint on that inferred molecule opens onto
the first-strand cDNA, preserving its complement relationship to the
captured RNA. The index sequence appears as part of the observed
physical adapter interval. Neither the 2016 paper nor the SRA records
name the loaded Read 1 primer or report a separate index read.
[Replicate 1](https://www.ebi.ac.uk/ena/browser/view/SRR2075679) ·
[Replicate 2](https://www.ebi.ac.uk/ena/browser/view/SRR2075680)
