# ChIPmentation — research notes

## 1. What it is

ChIPmentation replaces conventional post-ChIP end repair and adapter ligation with one
Tn5 tagmentation reaction performed on bead-bound immunoprecipitated chromatin.

## 2. Sources read

- 🟢 Schmidl et al. 2015, DOI
  [10.1038/nmeth.3542](https://doi.org/10.1038/nmeth.3542), defining paper and Methods.
- 🟢 The Online Methods identify Tagment DNA Enzyme from the Nextera DNA Sample Prep Kit and state that library amplification used custom Nextera primers **as described for ATAC-seq** (Buenrostro et al. 2013, Supplementary Table 1). This is an explicit source link for Ad1_noMX and the Ad2.x index-primer family, rather than an unpublished ChIPmentation-specific oligo set. The ChIPmentation supplements describe three ChIP variants and provide figure and sequencing summaries, but no separate oligo ordering table.

🟢 The original NIHMS64423 Supplementary Table 2, *Sequencing Summary*, lists
ChIPmentation runs in both 50-cycle single-read and 100-cycle paired-end
configurations (44 and 9 rows respectively). The native endpoint now uses unassigned primer-end roles; these source run variants are retained without assigning one universal mask.

## 3. Molecular order

🟢 Crosslinked chromatin is sonicated and immunoprecipitated. While the complexes remain
on beads, Nextera Tn5 fragments and adapter-tags the selected DNA. Proteinase treatment
releases DNA and reverses crosslinks; indexed PCR completes the flow-cell arms.

## 4. Relationship to neighboring protocols

ChIPmentation selects target-associated chromatin before free Tn5 acts. CUT&Tag instead
tethers Tn5 to the antibody inside permeabilized cells. That difference in targeting
geometry is why these remain separate protocol pages despite related adapter families; no shared native endpoint assembly is assumed.

## Bounded curation round 2 (2026-10-16)

Inspected: Original PMC4589892 JATS58–76.

Added bead-bound37°C/10min tagmentation and qPCR-Cq-dependent enrichment labels. Distinguished purified-DNA55°C/5min variant; candidate Tn5 products have unresolved recovery rather than presumed discard.

Deferred: Original Supplementary Note and sequencing Table2; exact custom primer/index assignment; post-PCR size-selection graph states. This capped pass does not establish a complete source review or publication-wide absence.


## Bounded native migration — 2026-10-18 batch09

Inspected 3 originals: Published PMC4589892 JATS Methods57–76 ChIP/beadbound and purifiedDNA tagmentation, qPCR/enrichment/recovery; publisher MOESM631 SupplementaryTable2 SequencingSummary heading and ChIPmentationrows25–26 SR50/PE100; publisher MOESM629 SupplementaryFigure1 opening/workflowlegend. Mandatory bundle scraper completed0hits, not treated as absence.

Removed chromatin_epigenetics endpoint/scene defaults. Native source positive beadbound37°C10min route, washes, chosenChIP finalwash/elution/reversecrosslink/purification, analytical1µlqPCRaliquot, KAPA preactivation/actual72°Cnicktranslation and qPCR-selected enrichment are explicit. Unknown variant-specific ChIP reagents, native loaded adapter/primer strands/gap geometry remain unassigned. Real taggedDNA input feedsPCR, independent residualorigins preserved. Explicit0.7×retain-supernatant long-fragment removal followed by2×recovery; source differingSR/PE examples retained without canonical indexwidth/acquisition.

Deferred: Detailed chosen ChIP supplementary protocol variant and linked ATAC customprimer originals; Native Nextera loaded strand/gap and first-cycle nicktranslation geometry; Exact study primer/indexmember/width and full run-specific acquisition masks; remainingTable2rows not re-curated. This capped pass does not accept source-wide absence or establish complete experimental validation. Earlier dated/provisional interpretations above are historical; this entry describes the current source scope.

🟡 The workflow tracks heat activation of KAPA ReadyMix before PCR
assembly and distinguishes the ReadyMix aliquots used for analytical
qPCR and production amplification. Only the analytical branch carries
SYBR Green. Both nick-translation products remain on their respective
PCR paths. The original specifies the ATAC-derived primer family.
Study-specific primer members, native nick-translated strand ends, and
inward landing sites remain open.


🟡 The defining library Methods directly delegate the custom Nextera
primers to Buenrostro et al. (2013). Its original Supplementary Table 1
supports the common forward and reverse terminal regions used in the
representative amplification view. This assigns neither study-specific
index member nor a native first-copy register.
[ATAC-seq original and supplement](https://doi.org/10.1038/nmeth.2688)

## Study-era transposome and the H3K4me1 ChIP route

The historical Illumina guide, part 15027987 Rev. B, identifies TDE1 as
Tagment DNA Enzyme in the reagent inventory and describes the same
transposome as the source of fragmentation and adapter transfer
(pp. 9, 21–23). The 2016 revision history dates Rev. B to July 2012.
The model uses one TDE1 input for its co-present catalyst and loaded
adapter ends. The ChIPmentation paper supplies the bead-bound reaction
conditions. The kit guide's purified-genomic-DNA protocol and its PCR
reagents belong to the vendor workflow.
[Historical Illumina guide](https://abcdocz.com/doc/262800/nextera-dna-sample-preparation-guide-%C2%AE)

The Supplementary Note's ChIP version 2 defines the H3K4me1 capture
route shown here. The selected material passes through RIPA, RIPA-500
and RIPA-LiCl before the cold Tris washes and bead-bound tagmentation.
After tagmentation it passes through two cold RIPA washes and the
version 2 final TE washes. Elution with Proteinase K and reversal of
crosslinks occur while the beads are present. The graph transfers the
supernatant and retains the removed bead fraction as a separate outcome
before DNA purification. The study gives two purification options and
does not assign one to the selected run in the reviewed material.
[Supplementary Note, ChIP version 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC4589892.1/NIHMS64423-supplement-2.pdf)

The exact native loaded oligos, nick-translation and occupied PCR
geometry, study index and the defining paper's linked web protocol
remain open. No reads were sampled.

The primer reference now shows the full *Ad1_noMX* order and the Ad2
family layout from the cited ATAC-seq Supplementary Table 1. In that
table, Ad1 has no index and Ad2 has an eight-base sample-index window.
These widths and orders describe the cited family. The ChIPmentation
study’s selected primer members, actual index width and initial contact
geometry remain unresolved.
[Original ATAC-seq Supplementary Table 1](https://doi.org/10.1038/nmeth.2688)

### Analytical qPCR and production amplification

The [defining Methods, Amplification and sequencing](https://pmc.ncbi.nlm.nih.gov/articles/PMC4589892/) use an analytical aliquot to measure Cq. The rounded-up value sets the cycle count for amplification of the separate production fraction. The graph derives that condition from the analytical reaction and keeps the analytical DNA out of the production library.

### Version 2 eluate transfer

The [defining ChIPmentation Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4589892/) specify magnesium in the on-bead tagmentation reaction. The Supplementary Note, **ChIP version 2**, then distinguishes the Proteinase K incubation from transfer of the DNA-containing supernatant. The graph shows the transferred DNA entering the stated AMPure or MinElute purification. The alternate second extraction in versions 1 and 3 does not apply to this selected branch.

The published Methods distinguish the first AMPure size cut from the
second bead recovery. The graph now follows the supernatant from the
first cut into the second treatment and carries the recovered library
directly into sequencing. Exact recovery by fragment size remains open.
[Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4589892/)

### Conditional ATAC primer contacts

The defining amplification Methods cite the custom Nextera primers from
Buenrostro et al. The cited Supplementary Table 1 gives Ad1_noMX and the
indexed Ad2 family. On a fully copied canonical S5/S7 fragment, their
shared 3′ regions pair inward across the insert. The public schematic
shows this calculated reference alongside the native nick-translated
input. The selected ChIPmentation sample’s native transposome arms,
first-copy register and study index are still unassigned.
[ChIPmentation Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4589892/)
· [ATAC-seq Supplementary Table 1](https://doi.org/10.1038/nmeth.2688)

The published amplification Methods describe nick translation as
the first step of the assembled PCR. The schematic now carries
primer and ReadyMix contributions from that step into cycling in
the same tube for each branch. The measured qPCR cycle estimate
continues to govern only the production reaction. The daughter
schematic pairs the unknown genomic insert on the two strands and
carries that duplex through size selection and sequencer loading.
[Published article](https://pmc.ncbi.nlm.nih.gov/articles/PMC4589892/)

The selected single-read deposit is GEO GSM1782725, SRA experiment
SRX1080025 and run SRR2085879. Its run record reports a single-read
HiSeq 2000 layout and a mean read length of 50 bases, consistent with the
single-read entry in Supplementary Table 2. The table also lists a
paired-end entry for the replicate. Actual index acquisition and native
primer occupancy remain open. The matched ENA descriptor
independently identifies the HiSeq 2000 and one forward application
read starting at base 1. The published analysis trims reads with skewer
before alignment. The archive prefix check found that the first 4,096
deposited reads were all 50 bases. An exact search for the full 19-base
Nextera mosaic-end motif in either orientation had zero hits in that subset.
The sampled reads leave the native adapter junction unresolved.
[ENA run descriptor](https://www.ebi.ac.uk/ena/browser/api/xml/SRR2085879?format=xml)
· [GEO sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1782725)
[NCBI run metadata](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRX1080025)

The defining paper cites Buenrostro et al. for the PCR primer design. The schematic extends both primers on the reviewed Table S1 reference and shows the resulting duplex with a symbolic insert and index. The native study precursor and its whole-template PCR remain unresolved.

## Source follow-up

Schmidl et al., Online Methods, “Library amplification” (PMC4589892 JATS line 76) list 1× SYBR Green separately from the KAPA HiFi HotStart ReadyMix for analytical qPCR. The graph records the dye as a physical contributor on that aliquot, with the selected production cycle count as the analytical output carried forward. The native primer indexing and template contacts remain open.

## Source follow-up

The published Supplementary Note, ChIP version 2 (MOESM629, extracted lines 131–135) specifies two RIPA washes followed by two RIPA-500 washes before the RIPA-LiCl step. The graph now follows the retained immunoprecipitated bead fraction through both wash stages and shows each removed fraction. Native ChIPmentated ends and the selected index remain open.

The second ChIPmentation bead treatment retains the selected DNA on beads. In the conditional workup, an ethanol wash leaves that fraction on the beads and an aqueous elution transfers the library into a separate solution. The study's two bead ratios come from the paper. The guide supplies the workup sequence, with the study's wash and elution settings open. [Published ChIPmentation Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4589892/) · [Agencourt 000387v001, 96-well steps 6–9](https://www.zoology.ubc.ca/~rieseberg/RiesebergResources/wp-content/uploads/2012/03/AMPureXPProtocol.pdf#page=6)

The inferred daughter view stays qualified through the analytical qPCR response and the two physical size-selection fractions. Both amplification reactions still use their own nick-translated substrate view.

The native DNA drawings retain an antiparallel, paired genomic interior
through tagmentation, recovery and both nick-translation reactions.
The tagged termini remain symbolic. The original does not assign the
fill tract or the native PCR primer register in this model.

The authors’ publication-era protocol is CeMM v1.0 (10 July 2015). It specifies
ChIP version 2 for H3K4me1 and confirms the bead-bound tagmentation and wash
order shown here. The exact Nextera transposome and the selected sample’s
index remain open. [CeMM ChIPmentation v1.0](https://www.medical-epigenomics.org/papers/schmidl2015/protocols/ChIPmentation_protocol.v1.0.pdf)

The analytical and production PCR views carry the actual tagged input
duplex alongside the conditional daughter. This preserves the paired
genomic interior while leaving both native primer footprints unassigned.
The fully filled Nextera duplex remains a reference for the cited primer
family. [Published ChIPmentation Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4589892/)

### Retained paired DNA and selected run

Both tagged strand regions now retain their original segment identity
through proteinase treatment, supernatant recovery and the separate
nick-translation inputs. The paired genomic core remains visible with
symbolic ends. The production library and the compatible ATAC-family
reference have separate evidence scopes.

The SRR2085879 run XML specifies a 50-base spot containing one forward
application read beginning at base 1. This agrees with the single-read
Supplementary Table 2 ID 25 for K562 H3K4me1 replicate 1. The table also
lists paired-end H3K4me1 runs as IDs 26 and 27. ID 27 has the internal
label ChIP-Tagmentation. The selected run's
index acquisition, native adapters and nick-translation register
remain open.
[ENA run descriptor](https://www.ebi.ac.uk/ena/browser/api/xml/SRR2085879)

### Mosaic ends on the representative library

The inferred S5/S7 daughter retains the copied mosaic-end interval
outside each printed ATAC-family primer footprint. Both intervals
remain in the selected duplex around the ChIP-derived insert. Native
end registers and the study index remain open.
[Published ChIPmentation methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4589892/) · [Cited ATAC-seq primer family](https://pmc.ncbi.nlm.nih.gov/articles/PMC3959825/)

The open production route now shows the two primer-derived flow-cell
ends on the inferred ATAC-family library from PCR through the two
bead selections, elution and loading. The cited Ad1 and Ad2 framework
and a filled S5/S7 fragment support the shown candidate. The
eight-base sample-index window belongs to that cited family. The
selected study index, native nick-translation register and historical
sequencing primer remain open. The compatible Read 1 contact points
into the H3K4me1-selected genomic fragment for the matched single-end run.

## Standard Nextera ends and cited ATAC primers (2026-12-20)

🟡 Under the 2026-12-20 standard-chemistry rule, the TDE1 transposome
is now drawn with the standard Nextera S5 and S7 mosaic-end adapters
(`lib/nextera.py`, inferred; the article names the Nextera DNA Sample
Prep Kit enzyme). Tagmentation gives the canonical product: each
transferred strand carries S5 or S7 plus the mosaic end, and a
{{= nextera.TAGMENTATION_GAP }}-nt gap remains opposite each recessed 3′ end. The
72 °C step that the Methods call nick translation fills both gaps
before cycling. The representative fragment carries S5 on one end and
S7 on the other, the amplifiable combination.

🟢 The Methods say libraries were made "using custom Nextera primers as
described for ATAC-seq" (PMC4589892 line 76). Buenrostro et al. (2013)
Supplementary Table 1 prints Ad1_noMX
`{{= chipmentation.AD1_NOMX }}` and the Ad2.x family
`CAAGCAGAAGACGGCATACGAGAT[i7]GTCTCGTGGGCTCGGAGATGT`. 🟡 Their 3′ arms
pair with S5 + the first 7 ME bases and S7 + the first 6 ME bases of the
filled fragment, so both PCRs now have an exact inferred geometry. The
library is P5, S5, ME, insert, ME′, S7′, the eight-base Ad2.x i7 index
and P7′. Ad1_noMX carries no i5 index. 🔴 The paper does not say which
Ad2.x member each library used, so the i7 index stays a placeholder
carrying its sample-index feature. The earlier notes above describing
unassigned native adapter strands are history.
