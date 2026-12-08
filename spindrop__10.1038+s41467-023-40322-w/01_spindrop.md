# spinDrop

**Defining source:** doi:10.1038/s41467-023-40322-w.

## Molecular boundary

🟢 Cells or nuclei are co-encapsulated with inDrop-v3 microgels, fluorescence-sorted, heat-treated and sent through a second device that picoinjects RT mix.

## Evidence boundary

🟢 Sorting and picoinjection are explicit physical steps; the final identifiers follow the inDrop-v3 molecular scheme.

## Oligo source review

🟢 The published article (PMC10409775 Methods lines281–293) specifies
inDrop-v3 bead preparation, UV primer release, and RT after picoinjection.
It states61/8/8/14 acquisition. The superseded preprint is retained as history
and is not an active source for this migration.

🟢 The published spinDrop methods distinguish bead preparation, delegated to [Zilionis et al.](https://doi.org/10.1038/nprot.2016.154) (ref. 28), from v3 barcoding, delegated to [Briggs et al.](https://doi.org/10.1126/science.aar5780) (ref. 29). Zilionis’ Reagent Setup prints BA19 as `5′-BAAAAAAAAAAAAAAAAAAA-3′`. Figure 3 and the bead synthesis procedure describe hybridization and extension to install the poly(dT) tract. The linked P2 workbook includes the same BA19 5′ segment.

🟡 The shown oligo(dT) tract is the DNA reverse complement of the 19-A stretch. The adjacent V represents the complementary base class of B. The workflow retains that inferred 3′ end from the bead primer through UV release and into first-strand cDNA. Whole v3 bead order, cell-barcode structure and sequencing-primer geometry remain open. The detailed Briggs methods supplement was inaccessible through the tested source routes. No public reads were analyzed.

## Bounded curation round 3 (2026-10-16)

Inspected: Published PMC10409775 JATS265–294, microfluidic encapsulation and RT picoinjection; article author heading.

Corrected citation to DeJonghe etal. Added25-minute23°C lysis/7-minuteUV primer release before70°C10-minute treatment; clarified bead primers precede picoinjected RT reagent. Recorded61/8/8/14 acquisition.

Deferred: Detailed inherited inDrop-v3 IVT/library construction and recovery, selected bead oligos and RT-variant conditions; quantitative barcode-like workbook hits not treated as molecular oligos. This capped pass does not establish a complete source review or publication-wide absence.

## Local chemistry ownership migration — 2026-10-18

The local graph now declares the source's physical picoinjection step, followed
by SuperScript III RT, separately from the inherited library route. The bead
primer was already released by UV before picoinjection; it is not newly added
by the RT solution. Published Methods line293 gives the selected 50 °C,2 h
RT followed by70 °C,15 min and the 61/8/8/14 acquisition, now carried by the
graph read plan. The Maxima H− and PEG options remain separate alternatives.

After the conditional droplet recovery, a source-qualified boundary covers
second-strand synthesis, IVT, later transformations, adapters, and PCR in
the v3 implementation. A shared default no longer
adds a terminal PCR beyond that boundary. The local cell/UMI/index roles retain
unassigned sequence lengths; eight acquired index cycles do not establish
eight-base index regions. This is an implementation/source-review limit, not
a claim that inherited protocol chemistry was unpublished.

Re-read one original: published PMC10409775 Methods lines265–293. The source
bundle scraper returned no sequence hits; two large extracted tables were
explicitly skipped by its size limit. This result supplies no absence evidence.
The source-defined v3/predecessor methods remain deferred.

The published droplet collection Methods place the 23 °C incubation
before UV exposure. The schematic now shows the lysed droplet with its
barcode primer still bound to the microgel, then shows the separate UV
release before heat treatment and RT-mix injection. Exact primer
architecture and the inherited post-RT preparation remain open.
[Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10409775/)

The published spinDrop picoinjection methods delegate library preparation
after RT to inDrop. Zilionis et al. (2017), Introduction and droplet
breaking, describe pooling the still separately barcoded cDNA by breaking
droplets. The graph shows this as a conditional recovery step before
the remaining v3 construction boundary.


The cited inDrop protocol, steps 138–140, separates cDNA recovery from second-strand synthesis. The graph shows the local copied oligo(dT) window as an inferred comparator. Occupied primer contacts and the precise spinDrop v3 chemistry are unresolved.

The published spinDrop Methods, “Picoinjection of RT mix,” refer the
library preparation to inDrop. Steps 160–163 of the cited
[Zilionis et al. protocol](https://doi.org/10.1038/nprot.2016.154) specify
PCR with a primer pair and separate post-PCR bead recovery. The finishing
view uses that order as an inferred route. Primer identities, indexing
choices and PCR settings for the v3 reaction remain unassigned.

The reported NextSeq acquisition takes the inherited inDrop-v3
library with its cell-barcode, UMI and sample-index roles still visible.
The paper reports all four cycle counts. The exact v3 oligo spans
and placement of the identifier bases remain unassigned.

The 61/8/8/14 mask is from the published Methods, “Picoinjection of RT mix.”
Step 166 of the cited inDrop protocol assigns Read 1 to transcript sequence and
Read 2 to cellular barcodes and UMIs in its own run. This supports an inferred
assignment of the two mates for spinDrop's native inDrop-v3 run. The older
protocol uses a different read mask and does not establish where each v3
identifier lies within the paired and index reads. The Briggs 2018 main article
is available, while the exact v3 library specification in its detailed
supplement remains unverified.
