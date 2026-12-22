# eTAM-seq: enzyme-assisted adenosine deamination

Xiao et al., *Nature Biotechnology* (2023), [doi:10.1038/s41587-022-01587-6](https://doi.org/10.1038/s41587-022-01587-6).

The current scope is the transcriptome-wide NGS library, with FTO−/FTO+/IVT controls. Site-specific Sanger assays are not counted as another NGS protocol. This is a bounded source pass and partial model; final published procedural identity, complete copying/library geometry and calibration remain unresolved.

## Sources and actual reading

- `s41587-022-01587-6_PMC10625715.xml.txt` and corresponding PDF are an accepted author manuscript (manifest author-manuscript true). Inspected spike-ins 173–175; IVT preparation 177–181; enzyme assays 183–195; NGS library 203–211; distinct site-specific assay 213–217; Fig. 1 legend 843–845. Reference R14 was resolved in the same original.
- Publisher `s41587-022-01587-6_41587_2022_1587_MOESM1_ESM.pdf.txt`: identity/front matter; actual Supplementary Notes 1–2, lines 90–128, describing the temperature schedule and IVT accessibility model. Other statistical notes, full tables and image panels were not systematically inspected. The NIHMS counterpart is cached separately; complete version equivalence was not presumed.
- The complete-bundle oligo scraper was run; immediate library oligos were verified at the manuscript Methods passages. Large concatenated hits from synthetic probe tables are not a verified transcriptome-library construct.

## Covalent RNA, complementary DNA and reported calls

🟢 TadA8.20 deaminates susceptible RNA A to **inosine**, while m6A is relatively resistant. RNA I templates complementary first-strand DNA C; reference-oriented sequence reporting gives G. The local `SitePath` preserves all three identities separately. It does not rewrite RNA as DNA G, remove m6A chemically during RT, or treat every persistent A as a methylation call without controls.

The constructor models selected reacted A→I and protected m6A paths. Unconverted A, inaccessible sites, background and FTO residual fractions remain unassigned. The publisher SI explicitly frames IVT accessibility matching as an assumption for statistical correction, not a known molecular identity. No methylation stoichiometry is estimated by the current code.

## Source-defined NGS preparation

1. 🟢 Poly(A)+ target RNA and separately prepared IVT control RNA undergo oligo(dT)/RNase H treatment, zinc fragmentation at 70 °C for 5 min, EDTA quench, PNK treatment and cleanup. Spike-in probes are added at the source's 2% mass fraction.
2. 🟢 Attach the preadenylated 3′-biotin DNA adapter with truncated KQ Rnl2; digest excess adapters with deadenylase and RecJf. The target preparation is divided into FTO− and FTO+ halves; IVT is a separate control. Bind the three preparations to C1 streptavidin beads.
3. 🟢 Treat the FTO+ group with FTO at 37 °C for 1 h in the reported buffer, then wash. No complete erasure or identical accessibility is assumed.
4. 🟢 Perform TadA8.20 deamination at 53 °C for 1 h, then two fresh 44 °C 1-h rounds. Source supernatants are drained and beads washed. The **site-specific assay** uses a different 37 °C schedule and is not substituted here.
5. 🟢 Maxima H− RT acts at 50 °C for 1 h. Heat/SDS elution and cleanup precede cDNA 3′ adapter ligation, another cleanup and NEBNext Ultra II Q5/E6440S unique-dual-index amplification (typically 10–11 cycles), followed by AMPure purification and sequencing.

The graph begins at prepared bead-bound target RNA and continues through purified adapter-ligated first-strand cDNA. It retains the RNA template at RT and marks soluble material as waste only at documented physical washes. Upstream fragment/adapter cleanup, IVT synthesis, calibration probes and full downstream PCR geometry are not claimed complete.

## Verified immediate library oligos

| Component | Accepted-manuscript sequence/modifications |
|---|---|
| RNA 3′ adapter | `/5rApp/AGATCGGAAGAGCGTCGTG/3Bio/` |
| RT primer | `ACACGACGCTCTTCCGATCT` |
| cDNA adapter | `/5Phos/NNNNNNAGATCGGAAGAGCACACGTCTG/3SpC3/` |

The C3 block is non-nucleotide. The manuscript’s data-preprocessing section assigns the random cDNA-adapter identifier to the first six Read 2 bases and uses it for UMI-tools extraction and deduplication. Actual E6440S index members, sample-sheet values, acquired read cycles and exact run-primer geometry remain unassigned.

The IVT target is modification-free RNA produced through oligo(dT), a biotin/T7 template-switch oligo, second-strand synthesis and T7 IVT (Methods 179–181). This does not imply that subsequently added methylated calibration probes are modification-free. The local IVT-site paths describe the target component; calibration material is separate and not yet modelled.

## Component ancestry and remaining work

**Explicit library-strategy predecessor:** `m6a-sac-seq__10.1038+s41587-022-01243-z` → this eTAM-seq directory. Methods 205 and 211 cite ref. 14, which resolves to Hu 2022 m6A-SAC-seq. Scope: poly(A) removal/end repair/RNA-adapter and cDNA-adapter library subroute, with local changes. It does not establish inherited allylation/cyclization chemistry or equal adapter sequences, enzyme conditions, controls or readout. Each remains declared locally; no recipe constructor is imported.

Proposed metadata: RNA; bulk poly(A)+ input; enzyme-assisted deamination; affinity-tethered treatment; RNA/cDNA adapter ligation; RT/PCR; IVT/FTO/calibration controls; dual-index Illumina library; published instance. Keep `notes`/`pending_source_review`. Deferred: final VOR comparison, remaining supplements, full IVT/spike-in states, exact cDNA adapter/PCR products/index assignments/acquisition, and statistical correction. No confirmed missing-information claim.

## Historical unlinked-page adjudication (2026-10-30)

The 30 October 2026 bounded pass revisited only the existing accepted manuscript
(Methods 173–217) and publisher supplement Notes 1–2. No additional original,
reference or vendor source was opened; whole final-version/manuscript
equivalence remains unestablished.

The default three-step graph begins with prepared bead-bound RNA and ends at
an unresolved selected-site RNA–cDNA hybrid. Its normal gate reports
`no terminal output is designated for sequencing`. This reflects substantive
preparation work, not a label that can safely be added to the hybrid.

Methods 205–211 specifies separate 50 ng poly(A)+ target and 25 ng IVT control
preparations, poly(A) removal, zinc fragmentation, end treatment, cleanup, 2%
calibration probes, activated biotin-adapter ligation and sequential deadenylase
and RecJf digestion. The ligated target is divided into actual FTO− and FTO+
halves; IVT is independently prepared. Modification-free IVT target does not
make the subsequently added methylated calibration probes modification-free.

The three TadA treatments require fresh mixtures and drained supernatants
between the 53 °C and two 44 °C rounds. FTO buffer includes actual cofactors,
BSA and inhibitor. Source washing, RT supplies, heat/SDS release, recovered
eluate and residual beads require explicit physical fates. The subsequent
cDNA-adapter ligation, cleanup, Q5 master-mix components, historical E6440S
primer inventory, PCR and AMPure purification are still unmodeled. Exact
primer/index choices and read geometry must not be supplied from a modern kit.

The NGS RT nucleotide dose remains unassigned in this scoped model; no dose
is inferred. The source N6 adapter identifier's UMI interpretation
remains an inference. Selected RNA I, complementary DNA C and reference G
remain distinct, with residual conversion fractions unassigned.

The current component model remains unchanged. A later scoped implementation
must preserve the actual upstream preparations, controls, supplies, aliquots
and downstream library construction before claiming a sequencing endpoint.
This is a model hold, not an absence claim or a completed disclosure review.

## First-strand cDNA schematic (2026-12-03)

The private preview follows the author manuscript from prepared bead-bound RNA through the second DNA cleanup. The 19-base DNA handle attached to RNA pairs with the suffix of the RT primer, leaving a 5′ primer A overhang. First-strand synthesis preserves the original RNA through the hybrid state. Boiling/SDS release separates the cDNA eluate from the residual bead fraction. The recovered cDNA then receives the 5′-phosphorylated, 3′-C3-blocked adapter at its 3′ hydroxyl. The C3 block is represented as terminal chemistry. The random six-base identifier has an inferred UMI role. [Defining manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC10625715/).

The cited m6A-SAC-seq original was checked in the end-treatment/RNA-adapter and cDNA-adapter sections (JATS 213–215 and 221–223). It establishes the library-strategy relationship and a cDNA ligation precedent, while eTAM-seq explicitly uses boiling/SDS release. The upstream paper’s pre-elution RNase H step, cDNA ligation mixture, sequencing read lengths and study-specific conditions have no established applicability to the eTAM-seq route. The upstream paper also attributes its RNA library adaptation to m1A-MAP. [m6A-SAC-seq original](https://pmc.ncbi.nlm.nih.gov/articles/PMC9378555/).

The source names NEB E6440S. The current supplier page confirms the unique dual-index family. The historical primer configurations, study-selected index members and actual read acquisition remain open. The defining study identifies GEO GSE201064. Full upstream sample, IVT and calibration preparations, and explicit fresh deamination rounds are still outside the modeled scope. [NEB E6440](https://www.neb.com/en/products/e6440-nebnext-multiplex-oligos-for-illumina-96-unique-dual-index-primer-pairs). [Study deposit](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE201064).

## Library amplification follow-up

The private workflow now carries the purified first-strand ligation product
into the Q5 amplification described in the associated manuscript Methods.
The historical E6440S primer roles and subsequent AMPure cleanup are explicit.
The exact ordered primer strands, study index pair, occupied footprint and
sequencing acquisition remain open.


## Published supplementary files and sequencing scope

The published Reporting Summary (MOESM2, updated 7 October 2022,
p. 1 “Software and code”) assigns Illumina NovaSeq to the
transcriptome-wide preparation and MiSeq to the separately prepared
amplicon deep-sequencing assay. The private library endpoint uses the
NovaSeq designation. The existing manuscript’s “eTAM-seq data
pre-processing” section identifies the first six bases of Read 2 as
the random barcode processed by UMI-tools before deduplication.
[Published Reporting Summary](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41587-022-01587-6/MediaObjects/41587_2022_1587_MOESM2_ESM.pdf)

The two published workbooks were checked by their single Sheet1 and
the publisher’s file labels. Supplementary Table 1 (MOESM3) records
probe sequence contexts and conversion counts. Supplementary Table 2
(MOESM4) records sample, treatment, mapping and deduplication
counts. These are analytical results and supply no final library
reagents or acquired cycle schedule. The published MOESM5 (p. 1)
shows anti-METTL3 and anti-GAPDH immunoblots for control and
conditional-knockout cells. It concerns sample characterization.
[Published MOESM5](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41587-022-01587-6/MediaObjects/41587_2022_1587_MOESM5_ESM.pdf)

The associated author-manuscript supplement was checked against the
manuscript Methods. Supplementary Figure 11 (p. 28) identifies the
with-FTO and without-FTO comparison for transcriptome-wide profiling.
The Methods subsection “Reverse transcription polymerase chain
reaction (RT-PCR)” links Supplementary Tables 8–10 (pp. 14–17)
to probe reverse transcription, target-locus amplification and
installation of Illumina adapter handles on probe amplicons.
Those table entries belong to the indicated probe or locus assays.
The transcriptome-wide E6440S amplification therefore retains its
own separately scoped primer question.
[Author-manuscript supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC10625715.1/NIHMS1932016-supplement-SI.pdf)

The final-version Methods comparison,
historical E6440S primer geometry, selected index members and exact
run acquisition remain open. No study reads were sampled.
[Publisher supplementary file list](https://www.nature.com/articles/s41587-022-01587-6)

## Transcriptome-wide bead handoff between reaction rounds

The associated manuscript's “eTAM-seq library preparation” Methods
describe three rounds on the bead-bound sample. The first two rounds
each end with a magnetic bead recovery and supernatant drain before
the retained beads receive a fresh reaction mixture. The private
workflow now shows those as separate physical transfers and carries
the third reaction into the stated bead wash and reverse transcription.
Selected RNA outcomes are assigned after the series; the model leaves
their round of conversion and the conversion fractions open.
[Associated manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC10625715/)

This trace applies to the transcriptome-wide host RNA preparation.
The separate locus-specific protocol has its own conditions. Exact
final published procedural equivalence, the historical primer
configuration and the library's acquisition mask remain open. No
reads were sampled.

### Matching HeLa FTO-minus sample

The published deposit subseries GSE211303 lists GSM6463599 as the first
wild-type HeLa poly(A) FTO-minus replicate and identifies the human
NovaSeq 6000 platform GPL24676. The linked BioSample identifies
SAMN30324098 and SRS14666466. The detailed sample page returned a browser
verification challenge during this pass. The platform and sample identity
do not establish the acquisition cycles or the exact historical primer
members. The final-route publication requirement remains open. No raw
reads were sampled.
[GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE211303) · [BioSample](https://www.ncbi.nlm.nih.gov/biosample/SAMN30324098)

The study's detailed GEO sample record and corresponding SRA experiment
were readable on follow-up. SRX17085463 links the selected replicate to
the paired NovaSeq 6000 runs SRR21070405 and SRR21070406. The sample's
construction metadata corroborates the named RT primer, blocked cDNA
adapter, Zymo cleanup, Q5 master mix, E6440S primer family and AMPure
finish. GEO records trimming, extraction of the six Read 2 identifier
bases, and the length filter applied to Read 2. The paired layout is
specific to the checked replicate. Deposited aggregate counts do not
establish cycle counts, index reads, or the selected index pair. The
final Methods and original delegated-protocol review still govern
publication. No reads were sampled.

[Detailed GEO sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6463599) · [SRA experiment](https://www.ncbi.nlm.nih.gov/sra/SRX17085463)

🟢 The associated manuscript reports typically 10–11 library PCR cycles and AMPure XP A63882 cleanup. Computational use of Read 2 does not identify the complete acquisition layout of the unmatched comparison controls.

### Checkpoint 3940 source follow-up

The source-named M0544 master mix supplies the polymerase, dNTPs and magnesium-containing proprietary buffer to PCR as one stock. The exact kit lot, primer contacts, selected E6440 index pair and native run mask remain open. [Source](https://www.neb.com/-/media/nebus/files/catalogs/neb_usacatalog_rgb_150dpi.pdf?hash=90EFB789194DA59620F7283B1EF5C9B4&rev=93878d6ebf5a45e3aab85109dec8452c#page=171)

### Deposited mate lengths and conditional PCR contacts

The NEB E6440S-family manual v11.0 (June 2026) describes a later
plate-format transition. The manual establishes the catalogue family.
The historical edition and actual well used for the HeLa library
remain open.
[Manufacturer E6440S-family manual, v11.0](https://www.neb.com/en-us/-/media/nebus/files/manuals/manuale6440_e6442_e6444_e6446_e6448.pdf?hash=97633F1AA8DDCA5D97954A3D0F8A9B23&rev=7d50c085040f468fb40edc49c240cb87&sc_lang=en-us#page=1)

The SRA experiment XML lists 60-base first mates and 160-base second mates for
both runs of the selected HeLa FTO-minus replicate. Each mate has zero
reported length variation. These are deposited read lengths. The instrument
cycle mask and acquired index roles remain open. No reads were sampled.
[SRA experiment](https://www.ncbi.nlm.nih.gov/sra/SRX17085463)

A conditional first copy pairs the standard TruSeq Read 2 region with the
fixed cDNA adapter body. The next copy pairs the standard TruSeq Read 1 region
with the reciprocal RT-primer interval. The checked contacts use the
study's printed adapter and RT orders. The exact historical E6440S primer
strands and sample well remain open.

The private preview now carries the post-AMPure library through the
sequencing submission stated in the associated manuscript Methods
(PMC10625715 JATS line 211). The visible RNA adapter and RT-primer
sequence passes the presentation gate. Full published library Methods
and the native historical order and occupancy remain unresolved.

## Molecular state follow-up

The accepted-manuscript library Methods give the cDNA adapter and RT-primer
bodies and name E6440S. The private PCR output now carries the copied interval
derived from the existing conditional standard-arm contacts, including the
six-base molecular identifier. This leaves the historical ordered index
primers, occupied study contacts and final Methods unresolved. The publisher
article URL identifies the version of record but its detailed Methods were
inaccessible in this pass.

The associated manuscript's library Methods give the annealing hold
and a separate overnight incubation for cDNA adapter ligation. The
preview records those conditions on their own steps without assigning
a historical stock revision. The final publisher Methods were
inaccessible in this pass. [Associated manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC10625715/)

The canonical TruSeq Read 2 primer matches the conditional submitted duplex interval. Its calculated cycle span places the adapter UMI in bases 1–6, where the associated manuscript’s processing extracts it. This supports local compatibility. The actual primer used, programmed cycles, and historical E6440S well remain open. See PMC10625715, library preparation and data pre-processing.

### Adapter-ligation mixture and selected column eluate

The associated Methods place a Zymo column cleanup between cDNA adapter
ligation and the E6440S/Q5 PCR. The ligation view shows the selected
C3-blocked junction with possible unligated companions. The cleanup view
tracks the adapter-ligated DNA supplied to PCR. Exact companion recovery,
historical E6440S primer orders and study well assignments remain open.
[Associated manuscript, library preparation](https://pmc.ncbi.nlm.nih.gov/articles/PMC10625715/)

### The alternate RT primer in the deposited HeLa sample

🟡 The GSM6463599 construction record gives an alternate RT primer
order. Its last 13 bases pair with the first 13 bases of the printed
RNA-linked DNA adapter. The local view shows that contact and the
unpaired 5′ primer tail. The manuscript primer still defines the main
workflow. The source disagreement, actual primer in the matched sample,
and final published library methods remain open.

[HeLa sample GSM6463599](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6463599)

## Read 2 and the retained HeLa library

The accepted-manuscript analysis trims adapters, extracts a six-base
identifier at the start of Read 2, then uses inserts longer than 39 bases.
An inosine in RNA yields C in the complementary first cDNA and G in
the RNA-oriented report. The deposited 60/160-base mates for the selected
HeLa FTO-minus sample do not assign the run program. The private library
view follows the primed RNA through the recovered first strand, the
adapter-bearing strand and the regional sequenced product. The
version-of-record production Methods, historical E6440S sequences and
sample well, and actual index acquisition remain open.
[Accepted manuscript, Data analysis section](https://pmc.ncbi.nlm.nih.gov/articles/PMC10625715/)


## Earlier E6440S component record

The manufacturer’s certificate issued in June 2018 identifies
E6441AVIAL as the unique dual-index primer pair component of E6440S
lot 10014398. This dated lot documents the packaging nomenclature.
The individual primer bodies and selected study well remain unresolved.
[NEB lot certificate](https://www.neb.com/en-us/-/media/catalog/certificates-of-analysis/e/6/e6440s_v1_10014398.pdf?hash=FAFCFB40D9F3E861AC823A37CDC59F9A&rev=04bfb2d40cb14bbb911b256d06675f60)

## Version-of-record review (2026-12-20)

The user supplied the published article and its supplements
(`user_etam_s41587-022-01587-6.pdf`, `user_etam_41587_2022_1587_MOESM1/3/4_ESM`).
`tools/scrape_primers.py` was run on the source directory.

- 🟢 The published Methods, "Library preparation for eTAM-seq", match the accepted
  manuscript step by step: oligo-dT/RNase H poly(A) removal, zinc fragmentation, T4 PNK,
  ligation of `/5rApp/AGATCGGAAGAGCGTCGTG/3Bio/`, deadenylase and RecJf cleanup,
  C1 bead capture, FTO (FTO+ arm), three TadA8.20 rounds (53, 44 and 44 °C, 1 h each),
  RT, SDS release, Zymo cleanup, ligation of `/5Phos/NNNNNNAGATCGGAAGAGCACACGTCTG/3SpC3/`,
  Zymo cleanup, NEBNext Ultra II Q5 (M0544X) with E6440S primers for typically
  10–11 cycles and AMPure XP purification.
- 🟢 "Data preprocessing of eTAM-seq": Cutadapt, then the 6-nt random barcode at the 5′ end
  of R2 is extracted with UMI-tools; R2 reads longer than 39 nt are mapped with HISAT-3N
  (`--rna-strandness F`).
- 🔴/🟡 **Published discrepancy.** The published Methods print the RT primer as
  `AGACGTGTGCTCTTCCGATCT`, the same order as the GSM6463599 deposit, whereas the
  accepted manuscript (PMC10625715, Methods line 211) prints `ACACGACGCTCTTCCGATCT`.
  The published order is the 3′ end of TruSeq Read 2, the same arm family as the printed
  cDNA adapter; with it both library ends would carry Read 2 sequence and the E6440S i5
  (Read 1) primer would have no site. The accepted-manuscript order is the 3′ end of
  TruSeq Read 1 and pairs over 19 bases with the RNA adapter. The model uses the
  accepted-manuscript order and declares the conflict as `SourceDiscrepancy('rt_primer')`.
- 🟡 E6440S primers are drawn as the standard NEBNext dual-index architecture
  (P5–i5–TruSeq Read 1, P7–i7–TruSeq Read 2) with an unassigned 8-base index, under the
  2026-12-20 standard-vendor-chemistry rule. The study's index pair is not reported.
- Supplementary Table 10 lists primers for the separate amplicon assay; Supplementary
  Table 2 gives read statistics. Neither gives a run mask or index-read settings for the
  transcriptome libraries. The page shows the deposited 60/160 base mates and leaves
  the index reads unassigned.

The three held source items (published library methods, historical index primer orders,
native acquisition mask) are discharged on these grounds. No further paper is needed for
the drawn route; the upstream poly(A) depletion, fragmentation and RNA-adapter ligation
remain summarised in the starting-state label rather than drawn as separate reactions.
