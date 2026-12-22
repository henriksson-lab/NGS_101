# NOIR sequencing

Kukita Y, Matoba R, Uchida J, et al. High-fidelity target sequencing of individual molecules identified using barcode sequences: de novo detection and absolute quantitation of mutations in plasma cell-free DNA from cancer patients. DNA Research 22:269–277 (2015). DOI [10.1093/dnares/dsv010](https://doi.org/10.1093/dnares/dsv010).

## Sources read

- 🟢 Published article, PMC4535617 (JATS), Methods §§2.3–2.4, Results §3.3 and Data Availability.
- 🟢 Published supplement dsv010supp.pdf: Supplementary Methods pp. 1–2, Fig. S1 and S5 captions, Table S1 (target regions, enzymes, adapter positions; p. 13), Table S2 (Ion oligos; pp. 12–13) and Table S3 (Illumina oligos; p. 14). The rendered Table S3 was checked for modifications; none are printed on the Illumina adapters or primers.
- 🟢 DDBJ/SRA run DRR027510 XML (5 ng TK102U MiSeq library).
- 🟡 UCSC hg19 chr17:7,576,981–7,577,110, retrieved from the UCSC Genome Browser API on 2026-12-20. It places the Table S1 TK102U coordinates on a sequence; it is not a study source.
- 🟡 UCSC hg19 chr17:7,577,441–7,577,700 (retrieved 2026-12-21), placing the TK103D coordinates.
- The library Methods cite no procedural predecessor (refs 21–24 are attribution; see below). Ion OneTouch, Ion PI and MiSeq kits are standard vendor chemistry (2026-12-20 rule).
- The mandatory scraper run (`tools/scrape_primers.py`) gave 47 candidate hits. The TK102U adapters, region primers, ILMPCR1 and ILMPCRidx1–4 were checked at their Table S2/S3 locations.

## What the page draws (2026-12-21)

The published study makes three kinds of library from separate DNA. The page draws all
three as one graph; the shared Set1 digestion specification connects them.

**Ion Proton, linear copying (the paper's main route; Fig. 2, TK102U).**

- 🟢 Table S1: TK102U is a BcoDI (Alw26I), Set1 region; amplified chr17:7577015-7577100, adapter attached at 7577101.
- 🟡 hg19 (UCSC, retrieved 2026-12-21): Alw26I GTCTC(1/5) sites at 7,576,985 and 7,577,095 bound the fragment. The cut leaves a 5′-TCCA overhang on the plus strand (left) and a 5′-TGGG overhang on the minus strand (right). The model checks that the printed TK102U arm `CCGCTTCTTGTCCTGCTTGC` equals hg19 7,576,995-7,577,014.
- 🟢 Table S2: sense adapter ionBATad1S00T24 `CCATCTCATCCCTGCGTGTCTCCGACTCAG` + index `TGACT` + N12 + `GTACATATTGTCGTTAGAACGCG` (T24 is drawn because it has no 5′ biotin; T01, T02 and T05 carry biotin "for other experiments"). Antisense ionBATad1A11T01 starts with 5′-CCCA, which pairs with the TGGG end. Footnote c: antisense oligos do not carry the index; A11T01 has `GTAGT` opposite it, drawn unpaired.
- 🟡 The digest leaves a genomic 5′ phosphate, so the sense adapter is sealed to the minus strand. No 5′ phosphate is printed on A11T01, so its nick stays open.
- 🟢 Linear amplification: trP1PE_TK102U.201Up (trP1 + `CCTCAGC` + arm), Q5 Hot Start, 10 cycles after the beads are removed (Supplementary Methods p. 1). 🟡 The copy runs through the junction, common end, N12, index and A adapter.
- 🟢 Final PCR with "PGM/Proton primers (Table S2)" and Platinum Taq High Fidelity, 30 cycles. 🟡 The two universal Table S2 PCR oligos for TP53 regions are T_PCR_A (A adapter) and trP1a (the trP1 tail of the region primer); KRAS/CTNNB1 use trP1aT03 instead.
- 🟢 Recovery by AMPure XP or MinElute gel (route per sample not reported); Ion PI Template OT2 200 Kit v2/v3 with OneTouch/ES; Ion PI Sequencing 200 Kit v2/v3 on the Proton (Methods 2.4). 🟡 Templating and the A-adapter sequencing primer are standard vendor chemistry (2026-12-20 rule). The read starts with the TCAG key, then the 5-base index, N12, common end, TGGG and the TK102U minus strand (Methods 2.5 splits reads by the 5-base index and takes the bases up to the spacer as the tag).

**Double-strand labelling (Ion; Fig. 4 "DS", Supplementary Methods p. 2).**

- 🟢 Digestion and ligation as above; purified ligation products go straight into a Platinum Taq High Fidelity PCR solution with T_PCR_A and the region-primer mix; 72 °C for 20 or 30 min for replacement synthesis by Pyrococcus GB-D polymerase, then 30 cycles, without linear amplification.
- 🟢 Fig. 4 and Fig. S6: the DS results cover five regions, excluding TK102 and TK103U. The page therefore draws TK103D (AlwNI, Set1, adapter at 7577561).
- 🟡 hg19: AlwNI `CAGNNN^CTG` at 7,577,556 leaves a 3′ overhang; the plus bases 7,577,559-61 are GAA, matching the 3′-GAA end of ionBATad1S01T24, which is sealed to the plus-strand 5′ end. Alw26I (GAGAC at 7,577,653) cuts the right end. The trP1PE_TK103D arm `GCSCACTGGCCTCATCTTG` matches the minus strand at 7,577,628-46 with S = G.
- 🟡 At 72 °C the strand-displacing polymerase extends the minus strand from the open nick (A00T01 has no printed 5′ phosphate), displacing A00T01 and copying the common end, N12, index and A adapter; it also fills in the right-end overhang. Both original strands then carry the same tag: T_PCR_A primes on the extended minus strand and the region primer on the plus strand.
- The heteroduplex model experiment (Fig. S1, Table S4) uses the same chemistry with a re-annealed PCR-fragment mix as input; the page does not draw that input.

**Illumina MiSeq (Fig. 3, Fig. S5; TK102U).**

- 🟢 Table S3: ILMadS00 (Read 1 arm + `AGCTA` + `BDHVBDHVBDHVBDH` + common end) with ILMadA11 (5′-CCCA); ILMGSP_TK102Up (Read 2 tail + arm); ILMPCR1 and ILMPCRidx1-4 (idx1 drawn as the example). No modifications are printed.
- 🟢 Final PCR with Platinum Taq High Fidelity, then two 1.0× AMPure XP cleanups and elution in 20 µL water (Supplementary Methods pp. 1-2).
- 🟡 Read 1 uses the TruSeq Read 1 site carried by ILMadS00 (standard primer, inferred): AGCTA (cycles 1-5), the 15-base tag (6-20), the common end, TGGG and the TK102U minus strand. An index read and the index member are not reported. DRR027510 (5 ng) stores variable-length reads, mean 138.98 bases.

**Published discrepancy.** Methods 2.1 and the Fig. S1 legend call the MIA PaCa-2 TP53 mutation R280W; the Fig. S3 legend and Table S4 call it R248W, and Table S4 counts the R248W position. The mixing ratio is 100:1 in Supplementary Methods p. 2 and Fig. S1 but 99:1 in the Table S4 note. Declared as a SourceDiscrepancy on the DS input; the drawn chemistry is unaffected.

**Cited methods.** Results 3.1 cites refs 21-24 (Kato et al.) for the group's earlier adaptor-to-restriction-site PCR and type IIS cohesive-end ligation. They are attribution: the Supplementary Methods give the complete procedure and oligos, so no step is delegated to them. No raw reads were sampled.

## Earlier capped passes (history)

The sections below record earlier passes, when the private graph held all three
preparations. Statements there about open junctions, unassigned primers or undrawn routes are
superseded by the section above.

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
