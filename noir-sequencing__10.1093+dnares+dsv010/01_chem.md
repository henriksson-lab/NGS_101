# NOIR sequencing

DefiningDOI[10.1093/dnares/dsv010](https://doi.org/10.1093/dnares/dsv010). This is a capped published-source pass and private incomplete model, not a finished schematic or accepted absence audit.

## Selected sources

PublishedPMC4535617 mainMethods2.3–2.4; publishedsingleSI dsv010supp.pdf Methodspp1–2,TablesS2/S3 andmodification/indexfootnotes. Mandatory bundle oligo scraper run; selected source strings/modifications checked at original locations.

## Known preparation boundary

Restrictiondigestion→E.coliDNAligasebarcode-adaptorligation→twoAMPurecleanups→10Q5linearcycles→physicalcleanup→platformspecificPCR/workup; IonN12andIllumina15baseconstrainedbarcodesremaindistinct. Double-strand replacement-synthesisexperiment is not merged withlinearroute.

## Source limits

IlluminaTableS3 sourceBDHVBDHVBDHVBDH molecularbarcode is15bases; IonN12 and5ntsampleindexesareseparate. Do notcorrectorconflatelengths. Full molecular products, unreviewed linked originals and source-specific read geometry remain explicit; no perfect yield/affinity/purity or absence claim. Detailed model and verification record follow this source-first note.

## Platform-specific molecular and sample tags

PublishedSI TableS3p14 explicitly calls `BDHVBDHVBDHVBDH` a **molecular barcode**. It is15bases, with constrained base classes, distinct from the IonN12 source tag. ILMadS00 is checked as a whole source ordering body; other antisense/sticky-end variants are not assigned merely by sequence resemblance. Ion individuals are demultiplexed by5nt indexes; source Illumina PCR indexes are6nt. These identify samples, separately from the molecular tags. Several5′biotin modifications belong to other experiments per TableS2 footnote; they are not universal defaults. Phosphorothioate-protected target primers remain pending as full pools, not silently replaced by unmodified final manufactured orders.

## Explicit operations and experimental branches

The Ion and Illumina graph entries represent independent source preparations; they do not assert an unreported physical split of one clinical sample. Set-specific restriction digestion precedes E.coliDNA ligase/NAD adaptor ligation, with four16→13→10°C incubation cycles. Exact substrate-end/target allocation remains unassembled. The ligation mixture is purified twice with1.2×AMPure. Source purified DNA/beads are resuspended in Q5/region-primer mix and the beads are **physically removed before**10linear cycles. After another1.2×AMPure purification, source PCR mixture receives the DNA and beads are again removed before30cycles. These physical fractions remain separate from computational barcode filtering.

PlatinumTaqHighFidelity is the main final-PCR source choice; its Q5 comparator is not merged with the same recipe. Source cleanup allocation remains explicit: Ion bead/gel options, Illumina twice1×AMPure and a later source sentence recommending gel for Illumina/Q5/KRAS/CTNNB1 preparations. The model records an unassembled choice boundary plus actual physical purification instead of forcing both routes or silently selecting one. Ion acquisition uses OneTouchOT2template emulsionPCR/bead enrichment and ProtonPI200v2/v3; Illumina uses MiSeqsingle-end. Full kit geometry/cycles/primer landing remain unreviewed.

The double-strand-labeling validation is a third independent branch, using heteroduplex calibration input and PyrococcusGB-D/PlatinumTaq kit replacement synthesis at72°C20or30min before30cyclePCR. It bypasses the10cyclelinear route. Newly copied strands are distinct from original mismatched partners; observed mutation-rate changes and NOIR consensus/error filtering do not chemically correct bases or physically discard reads. Direct predecessor/kit originals and remaining exact oligos are pending; no absent-disclosure claim or unverified ancestry edge is made.


## Representative Illumina adapter

The rendered Supplementary Table S3, p. 14, assigns both ILMadS00 and
ILMadA11 to TK102U. Their printed sequences support an inferred 63-position
duplex register with a 13-base sense 5′ leader and a four-base antisense
5′ overhang. The 15 positions in the molecular-barcode window remain
symbolic. The diagram does not assign a particular barcode member or
extend the inferred adapter register to the genomic ligation junction.

## Illumina PCR contacts for the TK102U reference

Supplementary Table S3, p. 14, prints the TK102U linear primer,
the universal ILMPCR1 primer and four indexed PCR primer examples.
The private preview shows the linear product if it copies through
the ligated adapter. The universal primer pairs with the copied
Read 1 arm. Its product then exposes the complementary universal
region from the linear primer for the indexed PCR primer. The
15-base molecular barcode and six-base sample index remain
distinct. Index 1 is a reference member. The exact native ligation
junction, selected index and occupied products remain open.
No reads were sampled.
[Defining NOIR sequencing article and Supplementary Table S3](https://pmc.ncbi.nlm.nih.gov/articles/PMC4535617/)

### PCR reaction after linear-product recovery

Published Supplementary Methods pp. 1–2 describes adding the PCR
reagents to the post-linear AMPure preparation, removing the beads,
and amplifying the remaining solution with Platinum Taq High Fidelity.
The graph now follows the bead-cleared mixture into a typed PCR for
both platform branches. The Ion reference carries the reported
nucleotide, buffer, magnesium and target-dependent cycling conditions.
The Illumina branch uses the printed indexed primer family and
Platinum Taq. The study does not assign that branch the Ion cycling
conditions. The study-specific post-linear precursors, occupied
primer contacts and selected readout configurations remain open.

Published Supplementary Methods pp. 1–2 describe two successive 1×
AMPure XP cleanups after the Platinum Taq High Fidelity Illumina PCR,
then recovery in nuclease-free water. The graph now follows the retained
products through both separations. The alternative Q5 and gel route
remains outside the selected reference workup. The study deposit
DRA002833 did not establish the per-sample assignment of these routes
in this pass. No reads were sampled.

The private preview now includes the independent Illumina workflow and
types the recovered preparation supplied to MiSeq as a library. The
published Methods §2.4 and Results support the single-end Read 1 route.
The exact run cycles, index read and loaded sequencing primer remain open.

The Illumina PCR handoff now shows the conditional TK102U linear
product derived from the printed Table S3 target primer and ILMadS00
adapter. That strand is shown in the bead-cleared mixture feeding
PCR. The representative strand carries the same molecular barcode
through the handoff. Exact native first-copy occupancy, cohesive
junction, and the sample index assignment remain open.

### Indexed duplex through the two Illumina recoveries

Supplementary Table S3 supplies the TK102U and adapter oligos, ILMPCR1
and the indexed PCR primer family. The modeled Illumina product now
uses the computed conditional Index 1 daughter as a paired reference.
It carries the molecule barcode and separate sample index through both
1× AMPure cleanups and the reported 20 µL eluate into the MiSeq
handoff. The insert sequence and length, actual index member, occupied
native contacts and read cycles remain open.
[Published article and Supplementary Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4535617/)

### Checkpoint 4020 source follow-up

Supplementary Fig. S5 identifies the MiSeq example as TK102U and analyzes read families by molecular barcode, applying a cutoff to remove erroneous tags. The model records the read-use scope without assuming the separate Ion sample-index position or an exact instrument cycle mask. The article points to DRA002833, for which the direct NCBI RunInfo query returned no runs. [Published Supplementary Fig. S5](https://pmc.ncbi.nlm.nih.gov/articles/PMC4535617/) [Official archive query](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=DRA002833)

### Ion OneTouch PCR and template-positive particle enrichment

Published section 2.4 names the Ion PI Template OT2 200 Kit v2 or v3 and both OneTouch instruments. The v3 user guide MAN0009133 Rev. B.0, chapters 3–4, separates template amplification from recovery and enrichment of template-positive particles. The graph now withholds the unassembled amplification chemistry from the explicit enrichment operation. The exact kit revision for the selected sample and the particle PCR contacts remain open. [Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4535617/) · [Kit guide](https://documents.thermofisher.com/TFS-Assets/LSG/manuals/MAN0009133_Ion_PI_Template_OT2_200_Kit_v3_UG.pdf#page=54)

### Universal primer contact in the Ion preparation

Supplementary Table S2 (pp. 12–13) prints the T01 sense-adapter order for
TK102U, the TK102U region primer and universal T_PCR_A. A completed
representative linear copy of this sense adapter presents the complementary
T_PCR_A arm. The graph carries that regional strand through AMPure
purification and bead removal and checks the primer on the retained PCR
input. The underlined T01 sample index appears as an example alongside
the separate twelve-base molecular barcode. The selected sample member,
native ligation junction, opposite PCR primer assignment and Ion run
geometry remain unresolved.

The published supplementary Methods distinguish enzyme digestion, ligation of
the molecular barcode, bead cleanup, and region-primer extension. The graph
now carries the polymerase, primer and nucleotide contributions from one
prepared solution through bead removal into linear extension. The selected
PCR reference copies the retained barcode and genomic interval. Native
cohesive seals and loaded primer geometry remain open.
[Published NOIR supplementary Methods, pp. 1–2](https://pmc.ncbi.nlm.nih.gov/articles/PMC4535617/)
