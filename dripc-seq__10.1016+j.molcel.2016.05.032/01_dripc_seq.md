# DRIPc-seq — strand-specific sequencing of R-loop RNA

## Defining source and inspected scope

- 🟢 Sanz et al., *Molecular Cell* (2016), DOI `10.1016/j.molcel.2016.05.032`, author manuscript PMC4955522. The current migration re-read Experimental Procedures, “DRIP-seq and DRIPc-seq” (JATS 137).
- 🟢 Sanz and Chédin, *Nature Protocols* (2019), DOI `10.1038/s41596-019-0159-1`, PMC6615061. Reagent/primer passage 610–623 and second-strand setup 1098–1124 were inspected as a **later procedure/comparator**, not as assignments for the 2016 experiment.
- The mandatory bundle scraper found candidate sequences in the later 2019 document. Its two PCR primers were verified in that original. Their presence does not establish the 2016 primer identities. The 2016 Supplemental Experimental Procedures, NIHMS800865 supplement-1, is a named original absent from the local bundle; its manual locator and the existing blocked source-review status remain.

- 🟢 [Ginno et al. 2012](https://pmc.ncbi.nlm.nih.gov/articles/PMC3319272/),
  “Genome-wide R-loop profiling using DRIP-seq and DRIVE-seq,” supplies
  the cited restriction-fragmentation and hybrid capture basis for DRIP.
  It fragments nucleic acid with HindIII, EcoRI, BsrGI, XbaI and SspI and
  uses S9.6 capture without denaturation. The 2016 article uses this
  method essentially as described and separately specifies the subsequent
  cDNA route. The exact 2016 DRIP conditions and adaptor formulation remain open.
- 🟢 [Bio-Rad iScript Supermix bulletin 10020178](https://www.bio-rad.com/webroot/web/pdf/lsr/literature/10020178.pdf),
  “Primer design flexibility,” corroborates the oligo(dT) plus random
  primer mix named in the 2016 manuscript. It does not specify the dT
  stock length. The 2016 paper reports random hexamers.

## Current 2016 molecular path

1. 🟢 The defining method says DRIP followed Ginno et al. 2012. The model follows extraction, fragmentation, S9.6 capture and elution in that order. Detailed 2016 conditions remain open. S9.6 capture retains the RNA:DNA hybrid and displaced DNA until DNA digestion.
2. 🟢 The eluted material receives **4 U DNase I, 35 min at 37 °C**. The RNA is then ethanol-precipitated. DNA hydrolysis products remain an unresolved molecular fraction; degradation is not physical discard, and their recovery during precipitation is unassigned.
3. 🟢 iScript reverse transcription supermix (Bio-Rad), containing poly(T) and random hexamers, makes first cDNA. The one-pot setup shows a representative six-base dT window from the documented primer class, plus the degenerate hexamer class. The window does not give the total dT stock length or assert a landing on captured RNA. RNA and cDNA remain distinct molecular populations in the model.
4. 🟢 Second-strand synthesis substitutes dUTP for dTTP. The marked strand is opposite the first cDNA, not an extra contiguous segment of that strand. Specific 2016 enzyme preparations and subsequent RNA fate are unassigned.
5. 🟢 Enrichment at R-loop-positive versus negative loci is checked by qPCR on newly synthesized cDNA. The graph separates an unassigned-volume QC aliquot from material retained for library preparation.
6. 🟢 cDNA is sonicated to approximately 200 bp before library construction. The 2016 method mentions size selection but does not supply an inspected order or complete end-construction implementation; these remain an explicit boundary rather than importing the later 2019 route.
7. 🟢 UDG treatment precedes PCR and provides strand specificity. 🟡 Glycosylase base excision does not by itself prove immediate strand cleavage or physical removal. The affected second strand and excised uracil remain unresolved; the retained first-cDNA precursor is a single-strand role-level state with unknown ends.
8. 🟢 PCR, BioAnalyzer QC and HiSeq 2000 sequencing complete the reported route. The model preserves the incoming PCR precursor with unresolved primer geometry. Exact 2016 adapter and primer assignments, primer orientation and instrument cycles remain open. The matched NT2 deposited layout is documented below.

The article states that hybrids must exceed 50 bp to be detected because of size selection. This is a detection limitation, not an assigned library-fragment cutoff or acquired read length.

## Separate 2019 procedure

The later protocol uses **6 U DNase I for 45 min**, names RNase H/E. coli ligase/DNA polymerase I second-strand synthesis and supplies end-repair, dA-tailing, TruSeq Single index, UNG, PCR and selection details. Those are a separate detailed implementation, not a published-source conflict that makes the known 2016 dose uncertain. The 2016 native graph uses its own 4-U/35-min value.

The page lists these exact 2019 primers as comparison inventory only:

- PCR primer 1.0 P5: `5′-AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGA-3′`.
- PCR primer 2.0 P7: `5′-CAAGCAGAAGACGGCATACGAGAT-3′`.

They are not molecular inputs to the 2016 graph. The later SE100 example is not a 2016 acquisition declaration. Historical 2026-10-17 bounded readings remain in the source-review JSON; their combined-version graph has been superseded by this source-owned 2016 path.

## Remaining questions

The 2016 supplemental methods and Table S1 remain inaccessible through the PubMed Central route. Exact 2016 adapter and PCR primer implementation, second-strand/UDG transformations and recovery, and the historical sequencing cycle mask and primer placements remain open. No public sequencing reads were sampled, and no absence claim is made.

The 2016 final BioAnalyzer aliquot now produces a separate measured library profile. The production library proceeds from retained stock. The original Supplemental Experimental Procedures remain open for the ordered end-construction steps and exact stock choices. [Sanz et al., DRIPc-seq Experimental Procedures](https://pmc.ncbi.nlm.nih.gov/articles/PMC4955522/)


The published experimental procedures (PMC4955522 JATS line 137)
verify positive and negative loci by qPCR on newly synthesized cDNA
before the bulk is sonicated. The analytical aliquot now feeds a separate
qPCR measurement. The measured result does not consume or define the
retained bulk DNA or its unresolved library ends.

### Deposited layout of NT2 replicate 1

[GSE70189](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE70189)
includes the NT2 DRIPc-seq replicate 1 sample GSM1720613, distinct from the
parallel DRIP-seq DNA libraries. The [SRR2075679 run descriptor](https://www.ebi.ac.uk/ena/browser/api/xml/SRR2075679)
links that sample to HiSeq 2000 experiment SRX1070676 and describes a
50-base spot containing one forward application read starting at base 1.
The archived forward label does not assign physical primer orientation
relative to the captured RNA, and neither run cycles nor acquired sample
indexes have been assigned. No read sequences were sampled.
