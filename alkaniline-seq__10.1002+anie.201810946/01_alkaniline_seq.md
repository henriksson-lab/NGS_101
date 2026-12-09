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
  p. 18 oligo table and pp. 19–20 checklist, identifies the matching
  library stage order and the 3′ adapter and SR RT-primer pair. This
  supports drawing 5′-rApp{{= chem.ADAPTER_3.top }}-NH₂-3′ and
  5′-{{= chem.RT_PRIMER.top }}-3′ as inferred physical assignments for
  the historical kit route. The dated 2025 manual corroborates that pair
  across the named product family.
- 🟢 The published Supporting Information specifies NEBNext Small RNA
  Library Prep E7330S or an Illumina equivalent and 50-base single-end
  sequencing on HiSeq 1000 or MiSeq. The study trims reads before
  end-to-end alignment and counts the mapped 5′ ends. The instrument,
  kit branch, primers and index settings for the depicted yeast
  preparation remain unassigned.

## Construct logic

The phosphatase step is the selectivity reset: after it, the intended ligatable
5′ phosphate arises from aniline cleavage. The original article places the
first mapped Read 1 base at N+1. The local model declares that source relation;
its chemistry checker does not independently prove cleavage selectivity or yield.

## Bounded primary-source check (2026-10-16)

Inspected: Original Marchand2018 author PDF text90–145 and figure1 description658–661.

No source-supported correction identified in inspected scope.

Deferred: Original supporting methods; exact protocol timings, adapter assignment, run and full library states were not re-verified; main PDF confirms alkaline treatment, background dephosphorylation, aniline cleavage and N+1 selective-ligation principle. This is a capped check, not a full source audit or confirmation of missing information.

## Native ownership migration — 2026-10-18

Re-read the original Marchand2018 article, text lines99–109 and 141–188, plus
rendered Figure 1a on PDF page2. It establishes alkaline hydrolysis in bicarbonate
pH9.2 at 96 °C, extensive background 5′/3′ dephosphorylation, aniline cleavage,
adapter ligation and dsDNA amplification. Read 1 begins at N+1. The graph now
declares those steps locally, including ligation-competent downstream 5′-P/3′-OH
RNA and distinct upstream/uncleaved outcomes with unresolved physical recovery.
Both adapter boundaries are marked on the ligated RNA candidate.

The exact adapters and primers in NEB manual v9.0 (July2025), including rApp,
RNA bases, terminal amine and phosphorothioates, remain a labelled comparator
inventory. That later formulation does not establish the historical 2018 kit
implementation and supplies no native graph reagent or run assignment. The
2018 Supporting Information remains an unresolved source target. Native RT/PCR
reagents and primer footprints therefore remain unassigned on the actual cDNA
precursor; the output duplex is not substituted as a PCR input.

The original main paper establishes Read 1 start semantics. The subsequently
recovered Supporting Information supplies the single-end 50-base setting.
Similarly, no sample-index width or member is imposed from the 2025 comparator.
The shared recipe and shared readout constructor no longer choose these source
decisions. No absence conclusion or historical-kit equivalence is established.

Two originals inspected: the 2018 article (including Figure 1) and the 2025 NEB
manual's printed version and oligo table, text961–1073. The whole cached-bundle
primer scraper was run and relevant modified-oligo hits inspected.

## Selective ligation boundary

The 3′ reaction can ligate RNA that has a 3′ hydroxyl without a newly
exposed 5′ phosphate. The diagram then shows the SR RT primer bound to
both ligated and excess free 3′ adapter. The next step selects RNA
with a new N+1 5′ phosphate, joined to the 5′ adapter’s accepting
3′ hydroxyl. RNA species lacking the selective attachment may still
be in the reaction mixture. The retained primer feeds first-strand
synthesis, and the PCR precursor preserves that region while leaving
the exact PCR primer landing sites open.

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
