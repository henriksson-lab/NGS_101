# AlkAniline-Seq

**Defining source:** Marchand *et al.*, *Angewandte Chemie International Edition*
(2018), doi:10.1002/anie.201810946. The article, graphical abstract, supplementary-method
description and later detailed protocol were read. The author-hosted
[paper PDF](https://www.lafontainelab.com/wp-content/uploads/Marchand2018.pdf)
and the [NEB small-RNA kit manual](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7300_e7330_e7560_e7580.pdf)
(version 9.0, July 2025) were also checked. The original 2018 Supporting
Information is accessible in an [author-hosted copy](https://www.lafontainelab.com/wp-content/uploads/Marchand2018Supplemental.pdf).

## Evidence used

- 🟢 Mild alkaline hydrolysis fragments RNA and forms abasic sites at m7G, m3C and other
  susceptible modifications.
- 🟢 Antarctic phosphatase removes all existing 5′ and 3′ phosphates before aniline.
- 🟢 Treatment with 1 M aniline, pH 4.5, for 15 min at 60 °C cleaves abasic sites and
  creates a new 5′ phosphate at N+1.
- 🟢 Figure 1a of the 2018 article places the newly exposed RNA 5′
  phosphate at N+1 and establishes it as the substrate for selective
  5′ ligation. The main text describes Illumina sequencing of the
  resulting DNA library with Read 1 starting at N+1.
- 🟢 The same group’s [2021 Methods in Enzymology chapter](https://doi.org/10.1016/bs.mie.2021.06.001),
  §5.4 Steps 4.1–4.14, names the NEBNext Multiplex Small RNA Prep kit family
  and describes 3′ ligation, SR RT-primer annealing, 5′ ligation, RT and
  indexing PCR. Its timing, reagent formulations, recommended read lengths
  and index settings describe that later implementation.
- 🟡 The [May 2018 E7300S/L vendor manual v5.0](https://s3.amazonaws.com/pr-journal/77pfw26.pdf),
  pp. 6–9, 18–20, gives the companion kit's library stage order, both adapters,
  the SR RT and PCR primers, and a six-base index primer family. The 2025 manual's
  separate E7330 table corroborates the fixed oligo bodies and six-base index architecture.
  The diagram uses this evidence for the NEBNext branch named in the supplement.
  The study does not report the kit edition used or the i7 index member per sample.
- 🟢 The published Supporting Information specifies NEBNext Small RNA
  Library Prep E7330S or an Illumina equivalent and 50-base single-end
  sequencing on HiSeq 1000 or MiSeq. The study trims reads before
  end-to-end alignment and counts the mapped 5′ ends. The supplement does not report, for the depicted yeast preparation, the instrument,
  the kit branch, the loaded Read 1 sequencing primer or index-read settings; neither it nor the
  E7300 manual prints a sequencing-primer sequence, so the page shows the 5′ SR adapter contact.

## Construct logic

The phosphatase step is the selectivity reset: after it, the intended ligatable
5′ phosphate arises from aniline cleavage. The original article places the
first mapped Read 1 base at N+1. The local model declares that source relation;
its chemistry checker does not independently prove cleavage selectivity or yield.

## Selective ligation boundary

The 3′ reaction can ligate RNA that has a 3′ hydroxyl without a newly
exposed 5′ phosphate. The diagram then shows the SR RT primer bound to
both ligated and excess free 3′ adapter. The next step selects RNA
with a new N+1 5′ phosphate, joined to the 5′ adapter’s accepting
3′ hydroxyl. RNA species lacking the selective attachment may still
be in the reaction mixture. The retained primer feeds first-strand synthesis and
copies the selected RNA interval and the 5′ SR adapter.

## Inferred NEBNext library and readout

The SR PCR primer binds the first strand's 5′ adapter copy over 21 bases. Its daughter
carries P5 and preserves the complete copy of the 5′ adapter through the N+1 junction.
The index primer binds the 20-base SR RT-primer interval on that daughter and contributes
P7 and a six-base i7 member. The inferred final duplex passes through the reported
multiplexing step. The 2025 E7330 table's example index member supports the arm layout.
Neither the contemporary companion guide nor the later E7330 table identifies the member
used for the study sample.

The compatible Read 1 footprint ends at the 5′ adapter copy. The first read base is N+1
in the selected model, consistent with the paper's description. The physical i7 interval
in this branch leaves separate index acquisition open. The diagram does not assign the
Illumina-equivalent preparation the NEBNext sequences.

## Published supporting methods

The author-hosted PDF identifies the original Wiley attachment on the
title page. Printed page 2 lines 35–53 name E7330S or an Illumina
equivalent, report Bioanalyzer and Qubit measurements, and describe
multiplexed single-end 50-base acquisition. Figure 1a in the main
paper depicts the loss of background 5′ phosphates. The supplement
describes the phosphatase treatment in terms of its 3′-end activity.
The main workflow shows the schematic end reset, with native end
abundances unassigned.

The main paper identifies ENA PRJEB26005. The supplementary steps
refer to Ayadi et al. for stopping alkaline hydrolysis and Zueva et
al. for handling the aniline-treated RNA. Those original sections
and the depicted yeast sample's actual kit branch are still open.
No reads were sampled in this review.

[Published Supporting Information](https://www.lafontainelab.com/wp-content/uploads/Marchand2018Supplemental.pdf) ·
[Ayadi et al.](https://doi.org/10.1007/978-1-4939-7213-5_2) ·
[Zueva et al.](https://doi.org/10.1111/j.1432-1033.1985.tb08704.x) ·
[Study archive](https://www.ebi.ac.uk/ena/browser/view/PRJEB26005)
