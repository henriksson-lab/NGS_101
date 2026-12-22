# PANDORA-seq

## Inferred sequencing ends for the somatic PNK-first branch

The published Methods names NEBNext E7330S as the adapter source
and puts RT-primer annealing between 3′ and 5′ adapter ligation.
The matching HeLa sample GSM4293330 independently describes
construction according to the NEBNext Multiplex Small RNA kit
and confirms the selected T4 PNK → AlkB order. The 2018 NEB
protocol includes E7330, identifies an SR and an indexed PCR primer,
and links its original `manualE7300.pdf`. That attached guide is
**E7300 v5.0, May 2018**. Its printed 3′ and 5′ adaptors, RT primer
and fixed PCR arms agree with the corresponding **E7330** section
in the July 2025 manual. The defining cycling temperatures and
durations also match the 2018 PCR program. The study selected a
different range of cycle counts and calls its actual stocks PCR
Primer Cocktail and PCR Master Mix. The oligo comparisons and
matched GEO reagent class support the inferred fixed molecular
ends. The experimental master mix, exact primer stock, index
width and selected index remain open.
[Shi et al., library preparation](https://pmc.ncbi.nlm.nih.gov/articles/PMC8236090/) ·
[GSM4293330](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4293330) ·
[NEB protocols.io V.1](https://doi.org/10.17504/protocols.io.t7qermw) ·
[Attached E7300 guide, pp. 8–9 and 18](https://content.protocols.io/77pfw26.pdf) ·
[E7330 vendor guide, printed p. 20](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7300_e7330_e7560_e7580.pdf?rev=b5bb668e4a334d62afc95086500dfe5e#page=20)

The inferred RT primer pairs to the entire 3′ adapter and enters the
displayed first-strand DNA. In the full-copy class, reverse transcription
continues across the RNA and its ligated 5′ adapter. The SR PCR primer
uses the resulting 5′-adapter copy to supply P5. The indexed primer
takes the opposite copy and supplies P7. The retained PCR duplex
therefore carries both ends through the post-PCR gel purification.
Read 1 starts at the small-RNA insert. The 3′ read-through arm is the
full reverse complement of the printed indexed-primer annealing arm.
The named NEB read layout independently places Read 1 immediately before
the insert, with this 3′ sequence following short inserts. The displayed
Read 1 contact marks the compatible adapter interval. The study's
physical sequencer oligo order and index acquisition settings are open.
[NEBNext small-RNA read layout and trimming](https://www.neb.com/en-us/faqs/how-should-my-nebnext-small-rna-library-be-trimmed)

The selected HeLa GEO sample, SRX7664961 and SRR11004112, has a
single-end HiSeq 2000 archive record with 20,793,421 reads and
698,292,038 bases. The first 4 MiB compressed bytes of the official
ENA FASTQ yielded 320,382 complete 15–44 nt records. Exact prefixes
of the expected 3′ adapter from 12 to 34 bases, searched after offsets
15–45, had zero matches. The sampled data are consistent with
the study's insert filtering and do not resolve outer ends,
the index or the physical loaded primer. The displayed SE50 refers
to the paper's somatic run; SE75 is the separate sperm-head route.
[SRR11004112](https://www.ebi.ac.uk/ena/browser/view/SRR11004112)

**Defining source:** Shi *et al.*, *Nature Cell Biology* (2021),
doi:10.1038/s41556-021-00652-7. The PMC full text, accessible supplement,
and the [NEB E7330 instruction manual](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7300_e7330_e7560_e7580.pdf)
(version 9.0, July 2025) were read.

## Evidence used

- 🟢 Methods establish 15–50-nt size selection before treatment, T4 PNK end repair,
  AlkB demethylation and subsequent NEBNext small-RNA library preparation.
- 🟢 Methods line 319 prints a **Takara** preadenylated, 3′-blocked SR adapter for a
  ligation-validation assay. Methods line 331 separately identifies **NEBNext E7330S**
  for the sequenced libraries; it names the 3′ adapter, RT primer, 5′ adapter and PCR
  primer cocktail in reaction order. The assay adapter alone does not establish the
  library adapter's supplier or chemistry.
- 🟢 The NEB E7330 manual, p. 20, prints the complete 3′ and 5′ adapter, RT primer,
  SR PCR primer and index 1 PCR primer sequences, including rApp, 3′ amine, RNA bases
  and 3′ phosphorothioate bonds. The 3′ adapter has the same bases as the Takara assay
  oligo. [NEB's sequencing FAQ](https://www.neb.com/en/faqs/do-i-have-to-use-custom-sequencing-primers-for-my-libraries-generated-with-nebnext-small-rna-library-prep-kit-for-illumina)
  states that these libraries use standard Illumina sequencing reagents, with no
  custom sequencing primer required.
- 🟡 The available vendor manual is dated 2025. It establishes the published E7330
  kit formulation but does not independently prove that every oligo lot used in the
  2021 experiment was chemically identical. The paper does not identify each sample's
  index-primer number; index 1 on the public page is a kit example.
- 🟢 Sequencing was single-end 50 cycles generally and 75 cycles for sperm-head samples.

## Boundary

The defining operation is the combination of terminal repair and internal demethylation.
Neither the untreated small-RNA library nor either single-enzyme control is PANDORA-seq.

## Bounded curation round 4 (2026-10-16)

Inspected: Published PMC8236090 JATS309–331, AlkB/PNK treatment, ligation capability assay and library preparation.

Specified T4PNK37°C20min and AlkB37°C30min, plus 11–22 library PCR cycles. Kept the Takara ligation-capability test oligo separate from NEBNextE7330S library adapters; confirmed SE50 versus sperm-head SE75.

Deferred: Original preceding RNA-size-selection/order and Fig1 workflow, manual-version adapter assignments, interposed RT-primer annealing, cleanup states and sample-specific run choice. This pass does not establish a complete source review or publication-wide absence.

Vendor manual now resides in this protocol source bundle; adapter-source guard passes. Public caveat distinguishes later manual from unverified historical kit revision.

## Historical native graph migration (2026-10-18, batch03)

Inspected: Published PMC8236090 JATS Introduction/Results154–168 (modifications and preselection); Methods RNA isolation/size selection around297–307, AlkB/PNK and separate adapter-validation assay309–319, and Library preparation329–331. Whole-bundle scraper completed: one23MB workbook skipped by ordinary size cap, no negative conclusion drawn; assay/2025-manual hits were not promoted into historical library chemistry.

Native graph selects PNK-first/AlkB-second, with initial15–50nt selection, explicit TRIzol recovery after each pretreatment and source library-stage15–45nt reselection. Source RT-primer annealing occurs between3′ and5′adapter additions.2025 E7330 ordering oligos remain clearly labeled comparator inventory only; no2025 adapter bases/modifications, example index member or fixed6nt index width enters actual2021 molecular states. Takara validation-assay chemistry remains separate. Historical adapter-ligated RNA/primer populations have separate strands; actual ss first-strand target feeds11–22cycle PCR, with RNA-template fate molecular/unresolved rather than invented removal. Source postPCRPAGE and SE50/general versus SE75/sperm alternatives are explicit.

Deferred: Historical2021 E7330S revision-specific oligos/end modifications and native binding/copying/ligation geometry; selected sample index members/widths/acquisition; exact finalPAGE window and sample-specific run assignment remain unassigned. Later vendor comparator was not newly read or accepted as revision-equivalent. This capped pass does not establish complete molecular proof or publication-wide absence.


## Earlier regional 3′ adapter review

The defining Library Preparation (PMC8236090 JATS line 331) names E7330S and places 3′ adapter ligation before RT-primer annealing. The matching E7330 catalogue in the July 2025 manual (p. 20) supplies the indicated adapter bases and end chemistry. The defining paper's separate Takara assay (line 319) corroborates the bases, while the NEB manual supports the inferred NEB donor. The current workflow shows the local ligation and preserves the 3′ block in the product. The exact study lot, 5′ adapter, and downstream primer geometry remain open.

## Earlier regional 5′ adapter review

The matching E7330S catalogue section in the July 2025 NEB manual
prints the full 5′ SR adapter as RNA. The selected ligation view
shows the inferred kit donor’s 3′ hydroxyl joining the repaired
small-RNA 5′ phosphate after RT-primer addition. The attached RNA
product carries that adapter and retains its earlier blocked 3′
adapter. The exact study lot and native RT-primer pairing remain
open.
[NEB E7330 manual, p. 20](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7300_e7330_e7560_e7580.pdf?rev=b5bb668e4a334d62afc95086500dfe5e#page=20)

The E7330 manual's forward SR PCR primer has a 3′ tract complementary
to the cDNA copy of the kit's 5′ SR adapter. The PCR panel checks that
contact on a representative first strand that reached the adapter.
The historical 2021 primer cocktail and the opposite contact remain open.

🟡 The first-strand view shows the conditional complete copy of the modeled
ligated 5′ SR adaptor. The NEB E7330S 2025 same-catalogue manual supports the
adaptor sequence. The study's occupied primer and copying yield remain open.
