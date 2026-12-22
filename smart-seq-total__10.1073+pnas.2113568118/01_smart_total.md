# Smart-seq-total

The v2 direct-index reaction carries distinct i5 and i7 well-index roles, alongside the retained RNA-derived UMI on the modeled IndexAmp interval. The study describes within-plate and eight-plate pooling. The index-primer orders, well assignments and exact strand junctions remain open.

Defining original: https://doi.org/10.1073/pnas.2113568118

Isakova et al.(2021), *Single-cell quantification of a broad RNA spectrum reveals unique noncoding patterns associated with cell types and states*.

## Sources read and versions

🟢 Published non-manuscript PMC8713755 article, Methods111–133, Results53–57 and limitations99. Original main PDF pages6–7 rendered/inspected for oligos and read conditions. Original SI PDF `pnas.2113568118_supp_pnas.2113568118.sapp.pdf`: Supplementary Protocol beginning (guide assembly/Cas9 digest/cleanup), FigS2/S3 captions439–469, and TableS2 original page37, image inspected and sequence/modification marks verified against extraction11491–11565. Full-bundle scraper run; library oligo hits verified in source originals. Result CSVs, remaining SI panels/tables and linked predecessor originals deferred. This is one capped pass, not a complete source/absence review.

## Two branches, native RNA and artificial tails

🟢 v1/v2 share single-cell well lysis, E.coli poly(A) polymerase addition and anchored oligo-dT reverse transcription with SSII/template switching. v2 also applies Vaccinia capping enzyme/GTP/SAM simultaneously during tailing, and uses a constrained UMI-containing primer. The graph draws a selected eligible 5′ triphosphate substrate outcome, as described below. End classes and conversion across cellular RNA populations remain unassigned. Circular RNAs are not silently opened or polyadenylated. Added tail length is unassigned. The same observed total A-tail length can arise from different endogenous/artificial contributions; the source lists loss of endogenous polyadenylation status as a limitation.

🟢 v1 oligo-dT: `5′-Biotin-CATAGTCTCGTGGGCTCGGAGATGTGTATAAGAGACAGT30VN-3′`. v2 TableS2: `5′-biotin-TCGTCGGCAGCGTCAGTTGTATCAACTCAGACNNNHNNNHNNHNNHNNGCTGTAACT22VN-3′`, with the repeated Ts written out in the original. The16base constrained UMI uses H, not an unrestricted N16. It is a structured UMI feature. Biotin modification is retained as source annotation; molecular attachment geometry is not reconstructed.

## Modified TSO and glycosylase product

🟢 TableS2 v1 TSO: `5′-biotin-dUCGdUCGGCAGCGdUCAGdUdUGdUAdUCAACdUCAGACAdUrGrG+G-3′`; v2: `5′-biotin-AdUGGCdUCGGAGAdUGdUGdUAdUAAGAGACAGdUCdUrGrG+G-3′`. Local ordered residues retain DNA/deoxyU, terminal twoRNA-G and finalLNA-G identities. Copying makes complementary canonical DNA while the original modified TSO remains a separate molecule. RNA template/free-TSO populations are retained after RT; no undocumented RNA degradation step is inserted.

🟢 Directly cited NEB M0280 current product description was read as the third original solely for its catalytic relation: UDG is a monofunctional glycosylase releasing uracil by hydrolysis of the deoxyuridine N-glycosidic bond. Current lot formulation/unit-definition changes are not substituted for the2021 reagent. https://www.neb.com/en/products/m0280-uracil-dna-glycosylase-udg . The local selected path therefore creates AP sites and liberated uracil but preserves the TSO phosphate backbone. RNA-U is not silently treated as deoxyU. Subsequent backbone cleavage, fragment cleanup and AP-template traversal require explicit paths; source wording “TSO digestion” alone does not supply them. Reaction products stay molecular material before actual separation.

## Source notation and read-primer difference

The original main PDFp6/Methods117 prints v1 TSO with bare U at positions where TableS2p37 explicitly uses dU. Bare U in that DNA-oligo string can be shorthand for dU; the main text does not explicitly assign RNA sugar there. Thus this is notation ambiguity, not an established RNA-versus-DNA reagent conflict or publication error. The local v1 TSO object follows TableS2's explicit dU notation because glycosylase susceptibility depends on sugar identity; no assertion is made about the actual order sheet beyond those originals. A neutral graph-owned explanation preserves both written forms and this limit.

The main PDFp7/Methods133 specifies v2 custom Read1 `TCGTCGGCAGCGTCAGTTGTATCAACTCAGAC`; TableS2p37 instead repeats the v1 custom primer `TCGGCAGCGTCAGTTGTATCAACTCAGACATGGG` for v2. Both original images were checked. The model declares no final sequencing geometry, so it does not silently select either value. Source main v1 readout is NovaSeq6000SE75/100 plus two12base indexes; v2 NextSeq50030+112 paired reads plus two12base indexes with a custom Index2 primer. Primer-role/acquisition reconciliation remains open.

## Downstream outline and lineage

🟢 Source cDNA PCR/cleanup is followed by direct indexing or a cited tagmentation branch, pooling, guide-directed Cas9 depletion of abundant library DNA (DASH), protease release and size cleanup. These are recorded but not assembled; depletion does not mean original cellular rRNA was absent. Main protease treatment50°C15min differs from the included DASH supplement56°C10min; no single reaction condition is silently selected for an unmodeled step. Exact index primers, complete PCR/adaptation geometry and selection/read output remain unresolved source items. Notes status; no finished schematic.

Main Introduction53 explicitly says inspired by Smart-seq2ref19; Results57 cites earlier total-RNA tailing/switching approaches21–22, and DASHref23. These support scoped strategy/component-lineage candidates, not wholesale inheritance. No predecessor constructors or family recipes are imported. Keep v1/v2 and direct-index/tagmentation routes as branches of this method, not artificial new catalogue entries.


## Bounded publication adjudication — 2026-10-30

🟢 The source-local v2 direct-index route now includes actual sorted-cell reaction collection, per-well ERCC, tail/cap/RT/UDG,21-cycle cDNA PCR, measured/diluted stocks, selected1.5ul cDNA,10-cycle direct index PCR, actual within-plate pools, DASH/proteinase K/physical cleanup/Pippin210–600bp/QC and eight equal-volume2nM plate-pool contributions with10percentPhiX and final loading remainder. Occupied well counts are unassigned; eight actual plate groups do not clone one representative cell. Main customRead1 TCGTCGGCAGCGTCAGTTGTATCAACTCAGAC differs from original TableS2p37 TCGGCAGCGTCAGTTGTATCAACTCAGACATGGG. Main selected DASH proteinaseK50C15min/1.2xcleanup is retained separately from general SI56C10min/0.8x-or1xSPRI. General SI88+88+704ul entries sum880ul versus printed total1140ul; that bulk stock preparation is not adopted.

🟡 Original required unreviewed_remaining_preparation remains uncovered: version-specific capping, cDNA/PCR/index branches, DASH and acquired read geometry. Actual selected v2 direct-index producer/physical finishing is extended, but occupied capping and acquired primer geometry remain unassembled and the published custom Read1 values differ. Loading is not coverage for unresolved acquired geometry.

The module retains a source-qualified private producer graph and a page renderer, but its normal publication gate remains false. The page is not promoted or generated as a valid public schematic. This is an unresolved model/source-coverage obligation, not a confirmed absence claim. No additional originals or vendor recipes were acquired in this implementation pass.

## v2 amplification precursor

In the v2 route, the two cDNA Amp primers in Supplementary Table S2 (p. 37)
have checked sites on successive copies from a representative switched
strand. The forward primer lands on the copied TSO region. Its copy
exposes the oligo-dT-derived site for the reverse primer. The resulting
duplex retains the constrained UMI and carries through cleanup and the
per-well dilution and aliquot steps. A checked 27-base 3′ landing places
IndexAmp on that carried reference. The other index primers, full indexed
product and acquired sequencing geometry remain open. The selected duplex
represents one molecular geometry in the v2 well collection.

The v2 direct-index model shows the IndexAmp contact in a conditional
reference view. The actual incoming duplex and occupied sites remain open. The whole 36-base primer is transcribed in both
the main direct-index Methods and Supplementary Table S2. Its 27-base
paired tract lands on the top strand of the depicted reference. The
model leaves the other sites and complete amplification product open.

## Normalized plate pools and sequencing control

The published Methods, “Library Pooling, Ribosomal Sequence Digestion, and Sequencing,”
describes assay-based normalization of plate pools to 2 nM, a physical pool
of equal volumes from eight plates, and independent PhiX control added before
sequencing. In the private v2 direct-index graph, normalization preserves DNA
identity, the eight selected plate aliquots enter one physical mixture, and
a second pooling step adds PhiX before the loading aliquot is taken. Actual
aliquot volumes and occupied library or primer geometry remain open.

## Selected v2 capping geometry

The published v2 Methods name Vaccinia Capping System M2080S in the
simultaneous tailing and capping treatment. For a selected linear RNA
entering with a 5′ triphosphate, the vendor identifies the added Cap-0
structure as an N7-methylguanosine joined to the original 5′ end by a
5′–5′ triphosphate bridge. The private v2 graph shows this inferred
product with a separate 3′ poly(A) extension. The current product
description supports the end geometry. The reported study mixture
and simultaneous operation supply the experimental context. Whole-well
RNA end composition, cap occupancy, and the fates of other RNA classes
remain open. [Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC8713755/)
[NEB M2080 Product Information](https://www.neb.com/en/products/m2080-vaccinia-capping-system)

## Conditional v2 indexing and Read 1 contacts

The Table S2 IndexAmp primer can extend from its checked TSO-derived contact
on the representative preamplification duplex. The inferred copy retains the
UMI and introduces the primer's 5′ tail. The actual i5 and i7 primer orders and
completed indexed product remain unresolved.

On the same pre-indexing reference, the complete main Methods Read 1 primer
matches the oligo(dT)-derived handle, placing the UMI in cycles 1–16. The
different Table S2 candidate has no matching 3′ contact on this reference.
This agrees with the authors' v2 analysis, which extracts the initial sixteen
bases of Read 1 as a UMI. The analysis does not identify the loaded primer.
[Author pipeline, Smart-seq-total.v2](https://github.com/aisakova/smart-seq-total/blob/master/README.md#smart-seq-totalv2)

### Selected first strand through template switching and UDG

The published v1/v2 Methods (PMC8713755 text lines 117 and 123) place
template-switching reverse transcription before UDG. Table S2 supplies
the ordered RT primer and mixed DNA/RNA/LNA TSO. The reaction panels
follow the representative cDNA from its primer-derived segment through
a complete TSO copy and retain that cDNA when UDG removes deoxyuracil
bases from the separate TSO. The drawing marks the abasic positions.
The complete copy is a selected reference. Actual template-switch and
PCR occupancy remain unresolved.

### Per-well cDNA measurement before direct indexing

The published v2 Methods measure cleaned cDNA using Quant-iT PicoGreen
on a SpectraMax i3x, then dilute the samples to 0.2 ng/µL. The graph now
routes the fluorescence-derived concentration to the dilution step.
The analytical mixtures stay separate from the retained cDNA used for
indexing. The individual measurements and assay aliquot volumes remain
unassigned.
[Published article, Smart-seq-total v2 library preparation](https://pmc.ncbi.nlm.nih.gov/articles/PMC8713755/)

### Archived SMART-seq-total v2 acquisition

GEO GSM5211026 identifies a v2 single HEK293T cell and links it to
SRX10443149. The SRR14068615 run XML identifies the NextSeq 500 and
records fixed mate lengths of 30 and 112 bases across all 1,070,186
spots. This corroborates the two genomic read lengths reported for
the v2 method. The two 12-cycle index reads come from the Methods.
The loaded custom Read 1 order and index payloads remain unassigned.
This metadata check sampled no additional reads.
[GEO GSM5211026](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5211026) ·
[Official SRR14068615 run XML](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR14068615&rettype=full&retmode=xml)

### Conditional custom Index 2 contact

The main v2 sequencing Methods and Supplementary Table S2 both
print the same custom Index 2 primer order. Its full body anneals to
the strand opposite the main Methods Read 1 primer on the same
representative cDNA handle. The reference panel shows that the
Index 2 primer extends away from the UMI. This establishes local
compatibility on the pre-indexing cDNA reference. The actual index
and contact on the acquired library remain unassigned.
[Published article and Supplementary Table S2](https://pmc.ncbi.nlm.nih.gov/articles/PMC8713755/)

The main Methods section “Library Pooling, Ribosomal Sequence Digestion, and Sequencing” specifies a PhiX spike-in at a nominal 10%. The graph draws the PhiX contribution from its independent stock and places mixed-pool loading after the spike-in. The nominal value does not establish a fraction of acquired reads.

Published Dataset S1 records gene-cluster labels, Dataset S2 tabulates miRNA–target associations, Dataset S3 reports embryo-cluster differential expression, and Dataset S4 contains transcript-pair expression correlations. The Supplemental Methods and Table S2 still govern library construction. Native Read 1 priming remains open.

### Checkpoint 3720 Read 1 comparison

The main Methods Read 1 order matches the representative pre-indexing cDNA across its full length. The displayed comparison computes the longest exactly paired 3′ suffix for the different order printed in Table S2 across either strand of this same reference. The result is four bases, so the model keeps the loaded primer identity and its final library footprint open. [Published Methods and Supplemental Table S2](https://pmc.ncbi.nlm.nih.gov/articles/PMC8713755/)

Illumina's March 2020 NextSeq custom-primer guide distinguishes the
custom Read 1 and custom Index 2 roles for dual-indexed runs. The
published v2 Methods name both roles. The guide leaves the actual loaded
Read 1 order and the study cartridge revision unresolved.
[Illumina custom-primer guide](https://support.illumina.com/content/dam/illumina-support/documents/documentation/system_documentation/nextseq/nextseq-500-550-custom-primers-guide-15057456-03.pdf)

The period Roche KR0405 v8.17 data sheet identifies the study’s KK4923 as the Universal qPCR master mix and Illumina primer premix package (07960441001). The DNA standards are supplied separately from that package. The paper does not identify the study’s actual standard stock.

Both versions derive their conditional first PCR copy from the
represented cDNA carried through UDG treatment. The RNA and
abasic TSO remain in the reaction. The shown contacts apply to
the selected full-length copy path.

### Public read check of the v2 UMI boundary

The first 2,000 records of each mate in the ENA FASTQs for the
v2 HEK293T library were 30 bases and 112 bases respectively.
The fixed `GCTGTAA` tract printed immediately after the UMI in
Table S2 recurred beginning at Read 1 cycle 17. This supports
the proposed 16-base UMI interval. It does not identify the
loaded sequencing primer or establish index acquisition.
[GEO sample GSM5211026](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5211026)
· [ENA run SRR14068615](https://www.ebi.ac.uk/ena/browser/view/SRR14068615)

The selected v2 direct-index view distinguishes DASH complex assembly from exposure of the plate pool. A conditional internal regional interval is carried into the post-DASH pool when its insert avoids cleavage and passes the Pippin selection. The complete indexed strand and the loaded Read 1 primer remain unresolved. The original human rRNA DASH method supports the assembly distinction. [Gu et al. 2016](https://doi.org/10.1186/s13059-016-0904-5).

### v1 direct indexing on the selected cDNA

🟡 The v1 cDNA amplification primers in Table S2 install opposite terminal tracts compatible with Nextera-family i7 and i5 primers. The preview checks both inward contacts on the selected preamplified cDNA and carries the same cDNA interval into the inferred indexed product. The outer arms and index members remain symbolic. The v1 methods report direct indexing and do not assign either actual primer order. [Published Methods and Table S2](https://pmc.ncbi.nlm.nih.gov/articles/PMC8713755/)

## Published custom primer difference at the readout

The readout places the author-reported mates and index assignments
beside a representative size-selected v2 copy. On the existing
pre-index cDNA reference, the Methods candidate has a full local match.
The Table S2 candidate has at most a four-base exact 3′ contact on that
reference. The previously sampled Read 1 records support the first
16 bases as the position of the UMI. The exact loaded Read 1 primer and
archived index payload remain open.

## v2 indexed library and readout — 2026-12-20

This review supersedes the earlier statements above that the v2 indexed
product, acquired read geometry and publication gate were unassembled.

🟢 SI Fig. S2a (rendered original PDF p. 12, panel a) shows the v2
sequencing library. From one end it reads Illumina adapter 2, i7, the
Illumina Read 2 and Index Read 1 sites, the insert, the A tail and UMI, the
custom Read 1 site, i5 and Illumina adapter 1. The panel labels the second
index read as an Illumina read on MiSeq and NovaSeq and as the custom Index 2
read on NextSeq. Earlier passes had read only the caption. SI Fig. S1a shows
the matching v1 layout.

🟡 The published Methods (line 131) index each well with the IndexAmp primer
plus unprinted i5 and i7 indexing primers, and report 12-cycle index reads.
The v2 oligo(dT) handle begins with the Nextera S5 entry `TCGTCGGCAGCGTC`, and
IndexAmp installs the Nextera S7 entry `GTCTCGTGGGCTCGG` and mosaic end on the
TSO side. Under the 2026-12-20 standard-vendor rule, the model draws the
indexing primers in Nextera form: P5, a 12-base i5 window and S5; P7, a
12-base i7 window and S7. These are inferred. The study primer orders and
index members are not printed, and the exact junction lengths of the ordered
primers remain open. On the IndexAmp daughter, both entries face inward, and
the derived amplicon carries P7–i7–S7, the mosaic end, the TSO-derived end,
the cDNA insert, the poly(A) and linker copies, the UMI, the custom handle,
S5–i5–P5.

🟡 Readout. The main Methods custom Read 1 primer pairs across the full handle
and reads the UMI in cycles 1–16. The linker begins at cycle 17, which
matches the sampled SRR14068615 Read 1 records. Index 1 and Read 2 use the
standard Nextera primers named in Fig. S2a (inferred sequences from Illumina
documentation). Index 2 uses the published custom primer
`GTCTGAGTTGATACAACTGACGCTGCCGACGA`, the reverse complement of the Methods
Read 1 primer. The Table S2 v2 Read 1 row repeats the v1 primer. It has at
most a four-base 3′ contact on the v2 library, so the model uses the Methods
order and declares the difference as a published discrepancy.

🟢 The main Methods DASH release (proteinase K for 15 min at 50 °C, then 1.2×
AMPure) differs from the SI Supplementary Protocol (10 min at 56 °C, then
0.8× or 1× SPRIselect). The SI guide-duplex table lists 88 + 88 + 704 µL with
a printed total of 1140 µL. Those entries sum to 880 µL. Both differences are
declared as published discrepancies. The model follows the main Methods.

The source item for the remaining preparation is now covered by the modelled
loading endpoint. Stated limits remain. The model follows one representative
capped, tailed linear RNA and does not resolve whole-well RNA end occupancy.
The loaded Read 1 stock and the study index members are not documented.
Tagmentation route reference 49 is outside the selected direct-index route.
The Smart-seq2 citation is background inspiration and does not establish
procedural inheritance.
