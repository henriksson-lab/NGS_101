# mTAG-seq

## Sources read

🟢 `ncomms3190.html.txt`: Published defining Nature article, exactDOI/title/fullmainMethods883–904, Results822–855/Fig1. CachedHTML contains actualmTAG-seq paragraph902–904, not subscriptionpreview.

🟢 `ncomms3190_41467_2013_BFncomms3190_MOESM598_ESM.pdf.txt`: PublishedSI matching title/authors; FigS1/2, TableS1identity/validationoligos, highthroughputMethodsS19lines333–366. Enzyme-expression details not part of analyticalgraph.

Capped source pass: at most10minutes/3originals, defining original and chemistry supplement before linked sources. No full source review, two-reader absence audit or finished-publication claim.

## Selected chemical preparation

🟢 Actual NGS samples are human brain DNA sheared to an average300bp (main902). A separate sheared unenriched input was sequenced; the graph preserves it as an independent control outside the selected enriched route. The source explicitly invokes its high-throughput click front end, whose optimized sonication example is200bp. These are not silently substituted or performed twice. Historical Fast DNA End Repair precedes ZR96 cleanup. Medium-intensity engineered M.SssI/Ado-6-azide tags selected unmodified CpG cytosines; it is not a5hmC glucosylation assay. Main describes90nM enzyme/25µM cofactor37°C30or60min and80°C10min inactivation.

🟢 The selected96well route uses DBCO-S-S-PEG3-biotin37°C2h followed by ZR96 cleanup, T1 streptavidin bead capture2hRT900rpm, three high-salt/two lower-salt washes, then50mMDTT/60mMTrispH7.8 for1h with mixing. Actual magnetic-plate segregation collects released DNA separately from beads. The selected chemical product retains a covalent sidechain remnant on the cytosine; DTT does not restore native unmodified cytosine, remove nucleotides, or produce a methylation fraction. Bound complexes and cleavage products remain physically together until magnetic separation. No perfect selectivity or recovery is assumed.

The main's alternative C1/200mMDTT bulk route and amine-NHS conjugation are source branches, not defaults for this selectedNGS high-throughput route. The source acknowledges a bulky residual group can impair amplification; no perfect copying/transmission of the chemical mark is claimed. Newly synthesized PCR strands do not universally inherit native covalent marks.

## Actual NGS continuation

🟢 Main902–904 sends purified enriched DNA and separate input to BGI. The historical Illumina Multiplexing Sample Preparation Oligonucleotide kit supplies3′adenylation, adapter ligation and unique-index PCR. The source changes this continuation by treating with10mM2-mercaptoethanolRT10min before PCR and using14PCRcycles, then actual HiSeq paired-end90bp acquisition. The source names the PE-400-1001 kit family. The study-selected index, historical lot and full genomic product distribution remain unassigned.

The available A-25/A-19 and Ad1/Ad2/Ad-F/Ad-R sequences occur in microarray preparations/comparisons. They are not assigned to the NGS library merely because they resemble Illumina arms. In particular, the two-round microarrayPCR/dUTP fragmentation/hybridization is not the14cycleNGS continuation. Computational read-density/deduplication/methylation interpretation does not chemically change the tagged DNA.

## Source boundaries and ancestry

Published main and SI were read first. The follow-up verified the named historical kit and contemporaneous component orders. Full source review remains in progress. The source's engineered M.SssI/cofactor chemistry is explicitly used by later TOP-seq (child Design64/Methods157, DOI10.1016/j.molcel.2016.12.012); only this component-level parent edge is supported, not equal complete library preparations. No whole constructor is imported.

## Actual access history

- [Published Nature article](https://doi.org/10.1038/ncomms3190) — full publisher Methods available.

Actual availability is source-specific. Superseded preprint failures, simulation movie gates and resolved alternate-route main failures are not requests for irrelevant duplicates. Zero scraper hits or uninspected tables never establish missing chemistry.

## Local validation

The source-owned graph has a private preview and remains incomplete. Local checks distinguish physical workup and copy classes, independently preserved fractions and the calculated indexing footprints.


## Bounded publication review — 2026-10-30

Actual Medium click eM.SssI90nM catalyst and Ado6azide25µM donor now contribute explicitly. The published high-throughput 5µL click addition is one actual source stock containing 4.4µL Tris and 0.6µL 20mM DBCO-S-S-PEG3-biotin in DMF; produced functional reagent/solvent components come from that stock, without duplicated fresh additions or physical-separation claims. The actual 50mM DTT contribution in 20µL release solution and the NGS-specific 10mM 2-mercaptoethanol contribution are molecular inputs distinct from incubation conditions. The source high-throughput T1/50mM-DTT capture route stays separate from standalone C1/200mM-DTT; NGS 10mM reducing treatment and 14-cycle PCR stay separate from microarray 32/100mM treatments and two-round PCR. The unnamed 0.1mg/mL main buffer component is not guessed to be BSA. Original required `pending` historical Illumina Multiplexing Sample Preparation Oligonucleotide kit/version/full-library scope remains unchanged and uncovered; the independent sheared input control, exact oligos/geometry, full production/QC/loading and read assembly are not waived. No microarray A25/A19/Ad1/Ad2 recipe is imported.

No further originals were read or acquired during implementation. Normal publication gates remain unsatisfied, with original required source scopes intact. No missing-information claim is accepted.

## Historical sequencing-library PCR

🟢 The published mTAG-seq Methods name the historical Illumina Multiplexing Sample Preparation Oligonucleotide Kit. The contemporaneous Illumina catalog identifies PE-400-1001 and lists the Index PE adapter, universal InPE 1.0 and InPE 2.0 primers, and one selected six-base index primer. Cummings et al. print these Illumina orders in their published Adapter and Primer Sequences section.

🟡 The model computes the first two universal binding sites on a representative double-ligated product after adapter copying. The short adapter and the dA junction together account for the InPE 2.0 foot. The third primer recognizes the fixed arm added by InPE 2.0 and adds the index and P7 during the same 14-cycle PCR. The genomic insert and exact study index remain unresolved.

[Published mTAG-seq Methods](https://doi.org/10.1038/ncomms3190) · [Illumina 2009 catalog, pp. 71–72](https://www.illumina.com/content/dam/illumina-marketing/documents/products/guides/2009_product_guide_dna_sequencing.pdf) · [Cummings et al., Adapter and Primer Sequences](https://pmc.ncbi.nlm.nih.gov/articles/PMC3012606/)

The private workflow shows the reported dA-tailing step as a duplex
with opposing 3′ dA ends. At ligation it also shows the dT end of the
historical Index PE adaptor. This establishes a representative local
contact, while actual study-template ligation occupancy stays open.
The selected sequencing plan records 90 bases per mate as reported in
the published NGS Methods.

### Separate DNA stocks at the BGI handoff

The published mTAG-seq Methods identify purified enriched DNA and a separate sheared, non-enriched total-input aliquot submitted to BGI for library preparation and sequencing. The graph carries both stocks through the physical handoff, with the control kept separate from the directly modeled enrichment. The commercial order and native contacts remain open. [Published mTAG-seq Methods](https://www.nature.com/articles/ncomms3190)

The article’s accession paragraph assigns GSE36305 to the mTAG-chip
microarray data. The sequencing Methods describe processed browser density
tracks. A matching raw sequencing run remains unverified. The private
sequencing view follows the reported paired 90-base readout, with the physical
index acquisition and primer assignment open.
[Published mTAG-seq Methods and accession paragraph](https://www.nature.com/articles/ncomms3190) ·
[GEO GSE36305](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE36305)

## Ligation cleanup before index amplification

The native human brain sequencing Methods delegate final library preparation
to the Illumina multiplexing kit. They identify a reducing treatment before
PCR and a changed PCR cycle count. Illumina’s 2009 catalog, p. 71, places
free-adapter removal between ligation and indexing PCR. The schematic now
shows a recovered ligated fraction and a separated free-adapter fraction
under that historical kit inference. The cleanup chemistry and exact timing
relative to the added reducing treatment remain open. The dedicated study
GEO accession still identifies microarray data. No sequencing reads were
sampled.
[Defining sequencing Methods](https://www.nature.com/articles/ncomms3190)
[Contemporaneous kit comparison, pp. 71–72](https://www.illumina.com/content/dam/illumina-marketing/documents/products/guides/2009_product_guide_dna_sequencing.pdf)

## Standard-chemistry review and page completion (2026-12-21)

The remaining hold covered the historical Illumina multiplexing stocks and
read contacts. The study does not modify that chemistry, so under the
2026-12-20 standard-chemistry rule the Index PE adapter, InPE 1.0/2.0
primers, index primer and the kit's free-adapter cleanup are drawn as
inferred kit-family sequences and steps without an exact lot or manual
revision. The index member stays a placeholder and the index-read
acquisition is open. GSE36305 is the mTAG-chip array deposit; no raw
sequencing run is identified, and no adapter or junction question remains
that reads would resolve. The page now places the sequencing readout after
the workflow, uses TruSeq-compatible read sites on the final library and
keeps reaction conditions out of the step labels.
