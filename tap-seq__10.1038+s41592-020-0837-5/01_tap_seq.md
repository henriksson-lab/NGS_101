# Targeted Perturb-seq enables genome-scale genetic screens in single cells

Defining publication: https://doi.org/10.1038/s41592-020-0837-5.

## Molecular distinction and scope

🟢 TAP-seq enriches selected genes and CROP-seq guide-encoding transcripts from already cell-barcoded cDNA. It does not modify capture beads like DART-seq. This model follows the10x3′ reagentkitv2/CROP-seq route; the separately described Drop-seq and mouse bone-marrow/no-CROP variants remain distinct and deferred.

## Sources inspected

- Published study's accepted-manuscript PMC7610614, Methods: Cell barcoding and reverse transcription; PCR1/PCR2; PCR3; Illumina sequencing (text189–207).
- Published SupplementaryInformation MOESM1, TAP-seq step-by-step PCR1–PCR3 section. Its compatibility discussion mentionsv2/v3/NextGEM; that is not permission to substitute a newer kit into the main study'sv2 route.
- Published TableS6 (publisherMOESM8), universal primers and chemical modification comments. Manifest confirms exact MD5 identity with the PMC `Table_S6.xlsx` cache. TableS3 is enhancer-screen results, not the oligo table; it is not used for chemistry.

## Workflow and identities

🟢 Upstream10x3′v2 omits the template-switch oligo from its master mix. The graph begins with35µl cleaned GEM-RT cDNA rather than importing a contemporary Chromium recipe. A separate large-screen modified loading/SuperscriptIV route is outside this standard branch.

🟢 **Associated-AM comparator:** PCR1 uses gene-specific outer primers, CROPouter and PartialRead1 with KAPAHiFi,11cycles (12for a separate large-screen condition). These comparator settings do not silently override the publisher-SI protocol selected below. Products receive1.5×AMPureXP cleanup, two80%ethanol washes and30µl elution.10ng enters PCR2 with nested inner gene/CROP primers and the same PartialRead1 reverse primer,8cycles; repeat cleanup.10ng then enters PCR3 with Targeted10X and an N7XX reverse index primer,8cycles, followed by the same cleanup.

🟢 The associated-AM text describes CROPouter/CROPinner as eightfold over each individual gene primer. This is an AM source statement; the selected SI recipe is retained as printed without inferring a gene-relative molar ratio from an unassigned panel cardinality. They amplify the vector-derived PolII transcript in the same targeted library, not a fictitious separate guide-library branch. Existing cell barcode/UMI identity is preserved; no new UMI is introduced during targetedPCR. Untransferred aliquot remainders are explicitly unresolved, not discarded without separation.

## Source oligos and modifications

- PartialRead1: `CTACACGACGCTCTTCCGATCT`
- CROPouter: `AATGGACTATCATATGCTTACCGT`
- CROPinner: `GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAGTGTGGAAAGGACGAAACACC`
- Targeted10X: `AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTC*C*G`
- N7XX: `CAAGCAGAAGACGGCATACGAGAT[X]8GTCTCGTGGGCTCGG`

🟢 Asterisks specify phosphorothioate linkages between the final three Targeted10X bases. They are retained in the reagent label/source test and notes; full bond-level chemistry is not simulated. N7's8base window is structurally tagged as sample index; no arbitrary index choice is supplied. Canonical P5/P7 and Nextera components are imported when assembled.

🟢 Main Methods assigns Read1 cell barcode+UMI26cycles, Read2 cDNA approximately58cycles, and i7 sample-index8cycles using standard Illumina read primers.58 is a representative approximate schedule, not a requirement for every implementation.

## Deferrals and lineage

Full historical10xv2 input architecture, target panels inTableS1, exact outer/inner landing and final read-primer coordinates remain unassembled. Relevant documents are available; no missing-information claim is made. Documented component ancestry candidates are10x3′v2 capture/barcoding (with explicit omission), Drop-seq in a separate implementation, and CROP-seq guide-transcript capture. None licenses wholesale shared-recipe inheritance.

## Completion and verification

Private incomplete source-local graph. Required source inventory explicitly retains unassembled full-strand chemistry; a valid local reaction contract does not establish source-review completion. Mandatory primer scraper was run against fetched sources and relevant hits checked in originals. No two-reader missing-information pass has been completed.

## Bounded assembly follow-up, 30 October 2026 — model-scope hold

The private model now uses the **published SI protocol** setting: representative 12-cycle PCR1 (the guide recommends titration over 11–14), 10 µl of 12 µM CROPouter/CROPinner, and once 300 µl plus twice 200 µl 80% ethanol washes. Associated-AM Methods 197–203 instead gives 11-cycle standard PCR1, 2 µl CROP primers and two ethanol washes. Those are source-version/protocol differences, not automatically errors within the final publication. No complete final-main/AM equivalence is asserted.

A **separate intrinsic source-table notice** is required: published SI actual PDF page 17, step 16 table lists 35 + 4 + 2.5 + 10 + 50 = **101.5 µl before water**, while the water row says **ad. 100 µl**. The original rendered table confirms the 10 µl CROPouter value. No negative water, silent volume correction or assumed molarity convention is applied. The nearby optional 5 µl GEM-RT side-reserve does not silently change the printed 35 µl table row.

Actual source CROP primers now enter as separate exact polymers alongside the still-unassembled gene pools. Each source 50 µl KAPA reagent is decomposed into copresent functional components, not fresh independent doses. Source Qubit aliquots, BioAnalyzer aliquot and loading/remainder are explicit. Existing cell identity/UMI and sample-index roles remain structured with unresolved coordinates; no 16+10 partition is inferred from the 26-cycle readout. The artificial 30-X target placeholder has been replaced by a length-unassigned molecular role.

The required `unassembled_source` item is unchanged and uncovered. Full gene-panel, intermediate and final-strand assemblies remain available-but-unimplemented, so this is a **blocked model scope**, not a source-absence claim or a newly unavailable document. No complete marker is emitted.

## Upstream-input follow-up, 2 November 2026

🟢 Re-read published MOESM1 Chromium-run step8 (text1226–1246), including
replacement of the template-switch oligo by low-TE/water, and associated
PMC7610614 Methods191/197 for the purified GEM-RT input boundary. The latter
remains an accepted manuscript, not verified final-VOR equivalence. The mandatory
bundle scraper returned426 sequences across five files. No new primer or native
reaction recipe was inferred.

The private preview now links to the standard Chromium3′v2 preparation as a
qualified upstream reference, explicitly stating the local TSO omission. Standard
template-switched or amplified cDNA is not an equivalent input and is not imported.
The full-assembly publication hold is unchanged. The separate Drop-seq route is
not selected by this declaration.


## Publication readiness

The private preview now shows the two primer-derived ends of an intended PCR3 product. The forward segment uses the published Targeted10X primer sequence. The opposing segment uses the computed reverse complement of the published N7XX order, preserving an unspecified eight-base sample index. The displayed ends are an inferred product of the reaction. The original phosphorothioate linkages remain an ordering annotation on the forward primer reagent. The intervening cDNA length and sequence, target-panel pairing, and occupied bead-derived geometry remain open.

The checked 10x CG00052 Rev D guide describes the standard v2 bead-derived identity and UMI architecture. TAP-seq Supplementary Information step 8 explicitly omits the standard template-switch oligo. Rev D establishes the vendor reference for comparison. The article does not specify the revision used, and the guide's template-switched cDNA and standard downstream workflow remain outside the selected input. [10x Chromium v2 user guide, Rev D](https://assets.ctfassets.net/an68im79xiti/UhAMGmlaEMmYMaA4A4Uwa/274a813b81e42cba81345d49380432d7/CG00052_SingleCell3_ReagentKitv2UserGuide_RevD.pdf)

Published Table S1 (MOESM3, identical to the cached PMC workbook per manifest), worksheet
“Panel 1 (chr 11),” provides the ARFIP2 outer and inner primer orders. Each pool
shows its ARFIP2 member alongside the other unassembled members. PCR1 and PCR2
show inferred primer-derived boundaries for one ARFIP2 product class. The graph
carries each class into the next PCR through cleanup and allocation. This view
leaves the occupied primer registers, intervening target sequence and exact
bead-derived regions open. The complete intermediate and finished physical
library assemblies remain required before promotion.

## Local contacts across the ARFIP2 PCR example

The published protocol’s PCR2 and PCR3 steps and the primer orders in Tables
S1 and S6 support local contact checks on the already selected ARFIP2 example.
PCR2 reuses PartialRead1 at its copied site on the shown PCR1 product. The
inner gene primer’s target register remains unassigned. On the shown PCR2
product, the 3′ end of Targeted10X pairs over 18 bases of the copied
PartialRead1 region, while the 3′ N7XX tail pairs over 15 bases of the
ARFIP2 inner primer’s adapter-derived region on the opposite strand.

The PCR3 product now retains the intervening known primer-derived bases
and the unspecified eight-base index. The displayed contact lengths are
sequence comparisons for this selected model, without a claim about actual
template populations. Historical starting bead geometry, target interiors,
and whole-panel and read-primer assemblies remain open. No public reads
were sampled.

## Identifier geometry on the selected library

Published Supplementary Protocol step 8 specifies the original 10x v2
bead handle and replaces the separate template-switch reagent with low
TE or water. CG00052 Rev D's “Stepwise Objectives,” Step 1, specifies
the gel-bead oligo order as Read 1 handle, 16-base cell barcode, 10-base UMI
and poly-dT. Step 41 of the TAP-seq supplement assigns 26 Read 1 cycles to
cell barcode and UMI. Together these sources support representing the v2
identifiers on the selected strand without assigning actual barcode bases
or carrying over the standard v2 amplification. [Published TAP-seq Methods and supplement](https://doi.org/10.1038/s41592-020-0837-5) · [10x Chromium v2 user guide, Rev D](https://assets.ctfassets.net/an68im79xiti/UhAMGmlaEMmYMaA4A4Uwa/274a813b81e42cba81345d49380432d7/CG00052_SingleCell3_ReagentKitv2UserGuide_RevD.pdf)

The private graph carries the two identifier features from the GEM-RT
input through the conditional ARFIP2 PCR products. Placing the standard
Read 1 primer on the illustrated PCR3 strand gives cell barcode at
cycles 1–16 and UMI at cycles 17–26. The archived human target reference,
actual target-primer registers and complete opposing sequencing geometry
remain open. No public sequencing reads were sampled.

## Read 2 and i7 contacts on the selected PCR3 strand

The associated manuscript reports standard Read 2 sequencing and an
eight-cycle i7 read. Using the ARFIP2 inner primer from Table S1 and the
N7XX order from Table S6, the calculated PCR3 reference supports a full
Nextera Read 2 contact in one orientation and a full Index 1 contact in
the other. Read 2 enters the remaining ARFIP2 primer-derived interval
before the unknown target region. Index 1 starts at the eight-base sample
index. Actual instrument primer stocks, the assigned index and the
target-primer transcript register remain open.
[Study Online Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC7610614/)

## Final library quality checks

Published Supplementary Protocol step 40 takes 1 µL of the cleaned
PCR3 eluate for Qubit dsDNA HS and 1 ng of eluate for Bioanalyzer QC.
The private graph separates both analytical portions from the
retained library and uses the Qubit concentration to represent the
mass-based Bioanalyzer allocation. The source does not assign that
allocation a fixed volume. The native primer-pool and full library
assembly remain open.
## Unperturbed mouse bone-marrow readout

Figure 4 uses total and c-Kit-positive mouse bone marrow to compare
targeted expression profiles with a separately prepared
whole-transcriptome reference. Supplementary Table S5 identifies the
targeted sample group. The selected total bone-marrow sample 2 is
GSM4012685. Its NextSeq 500 run SRR9916610 has fixed deposited lengths
of 26 and 58 bases. Read 1 supplies the cell barcode and UMI. Read 2
supplies the transcript sequence. The article reports eight cycles for
the i7 sample index in its general method. Index acquisition for this
run, the native adapter termini and the selected mouse library
preparation remain open. No reads were sampled.
[Figure 4 and Table S5](https://doi.org/10.1038/s41592-020-0837-5) · [Selected archive](https://www.ncbi.nlm.nih.gov/sra/SRR9916610) · [Independent whole-transcriptome reference](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE122465)
